#!/bin/bash
#
# Profile a HORSES3D GPU run and collect everything in one folder.
# See README.md in this folder ("All measurements in one go").
#
# Usage: ./profile_case.sh [options] <control file>
#
#   -n, --np N             MPI ranks (default 1: no mpirun). One GPU per rank.
#   -s, --solver EXE       solver executable (default ./horses3d.ns)
#   -m, --modes LIST       comma-separated list (default all), run in this order,
#                          the most useful first:
#                            info        versions, GPUs, commit, control file
#                            efficiency  plain runs (Solver efficiency), then one run with
#                                        nvidia-smi sampling GPU memory and load (its own
#                                        timing is kept apart: sampling slows the solver)
#                            timeline    Nsight Systems on the time loop: kernels, transfers,
#                                        idle time, CUDA API, MPI; CSV tables and analysis rules
#                            acctime     NVCOMPILER_ACC_TIME summary per OpenACC region
#                            kernels     Nsight Compute on the most expensive kernels (needs timeline)
#                            memory      Nsight Systems on the whole run with the GPU memory graph
#                            gpumetrics  Nsight Systems with GPU hardware metrics (SM, DRAM) over the
#                                        time loop
#   -o, --out DIR          output folder (default profile_<date>_<commit>)
#   -r, --repeats N        plain runs for 'efficiency' (default 2)
#   -k, --top-kernels N    kernels studied with Nsight Compute (default 5)
#       --launch-skip N    launches of each kernel skipped by Nsight Compute (default 3)
#       --step-timeout T   time limit of each run: seconds, or a number with s, m, h
#                          (default 60m). Two minutes before it, the stack of every
#                          solver process is written to logs/<run>_stacks.txt.
#       --mpirun-args STR  extra mpirun options (default "--bind-to none")
#       --dry-run          print the commands instead of running them
#
# Each run is recorded in <out>/steps.tsv with its exit status, so a failing
# mode (for example Nsight Compute without counter permission) does not stop
# the others. Logs of every rank are in <out>/logs. At the end,
# summarize_profile.py (next to this script) writes <out>/REPORT.md with the
# main results of every mode.
#
# 'timeline', 'kernels' and 'gpumetrics' record only the time loop (main.f90
# calls cudaProfilerStart/Stop around it); 'memory' records the whole run,
# set-up included.
#
# Nsight Compute ('kernels') and GPU metrics ('gpumetrics') read the GPU
# performance counters: run as root, or on a node where the driver lets all
# users read them (RmProfilingAdminOnly: 0 in /proc/driver/nvidia/params).
# As root, mpirun gets --allow-run-as-root.

set -u

NP=1
SOLVER=./horses3d.ns
MODES=all
OUT=
REPEATS=2
TOP_KERNELS=5
LAUNCH_SKIP=3
STEP_TIMEOUT=60m
MPIRUN_ARGS="--bind-to none"
DRY_RUN=0
CONTROL=

usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit "${1:-0}"; }

while (( $# )); do
   case "$1" in
      -n|--np)          NP=$2; shift 2 ;;
      -s|--solver)      SOLVER=$2; shift 2 ;;
      -m|--modes)       MODES=$2; shift 2 ;;
      -o|--out)         OUT=$2; shift 2 ;;
      -r|--repeats)     REPEATS=$2; shift 2 ;;
      -k|--top-kernels) TOP_KERNELS=$2; shift 2 ;;
      --launch-skip)    LAUNCH_SKIP=$2; shift 2 ;;
      --step-timeout)   STEP_TIMEOUT=$2; shift 2 ;;
      --mpirun-args)    MPIRUN_ARGS=$2; shift 2 ;;
      --dry-run)        DRY_RUN=1; shift ;;
      -h|--help)        usage 0 ;;
      -*)               echo "Unknown option: $1" >&2; usage 1 ;;
      *)                CONTROL=$1; shift ;;
   esac
done

[[ -n "$CONTROL" ]] || { echo "Missing control file" >&2; usage 1; }
[[ -f "$CONTROL" ]] || { echo "Control file not found: $CONTROL" >&2; exit 1; }
[[ -x "$SOLVER" ]] || (( DRY_RUN )) || { echo "Solver not found: $SOLVER" >&2; exit 1; }
[[ "$MODES" == all ]] && MODES=info,efficiency,timeline,acctime,kernels,memory,gpumetrics
[[ "$STEP_TIMEOUT" =~ ^[0-9]+[smh]?$ ]] || { echo "Bad --step-timeout: $STEP_TIMEOUT" >&2; exit 1; }
case "$STEP_TIMEOUT" in
   *h) STEP_S=$(( ${STEP_TIMEOUT%h} * 3600 )) ;;
   *m) STEP_S=$(( ${STEP_TIMEOUT%m} * 60 )) ;;
   *s) STEP_S=${STEP_TIMEOUT%s} ;;
   *)  STEP_S=$STEP_TIMEOUT ;;
esac
SOLVER_NAME=$(basename "$SOLVER")
SCRIPT_DIR=$(dirname "$(readlink -f "$0")")

# Open MPI refuses to start as root unless told to
if (( EUID == 0 )); then
   [[ " $MPIRUN_ARGS " == *" --allow-run-as-root "* ]] || MPIRUN_ARGS+=" --allow-run-as-root"
   export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
fi

SOLVER_DIR=$(dirname "$(dirname "$(readlink -f "$SOLVER")")")
COMMIT=$(git -C "$SOLVER_DIR" rev-parse --short HEAD 2>/dev/null || echo unknown)
OUT=${OUT:-profile_$(date +%Y%m%d_%H%M%S)_$COMMIT}
OUT=$(mkdir -p "$OUT" && cd "$OUT" && pwd)
mkdir -p "$OUT/logs"
STEPS="$OUT/steps.tsv"
[[ -f "$STEPS" ]] || printf 'step\tstatus\tstart\tseconds\tcommand\n' > "$STEPS"

has_mode() { [[ ",$MODES," == *",$1,"* ]]; }
note() { echo "[$(date +%T)] $*" | tee -a "$OUT/profile_case.log"; }

# Find the profilers: on PATH, or in the HPC SDK folders
find_tool() {
   local name=$1; shift
   local dir
   if command -v "$name" > /dev/null 2>&1; then command -v "$name"; return; fi
   for dir in "$@"; do
      [[ -x "$dir/$name" ]] && { echo "$dir/$name"; return; }
   done
   # Last resort: anywhere under the SDK's profilers folder
   [[ -d "${NVHPC_ROOT:-}/profilers" ]] && \
      find -L "$NVHPC_ROOT/profilers" -maxdepth 4 -type f -name "$name" -perm -u+x 2> /dev/null | sort | head -n 1
}
NSYS=$(find_tool nsys "${NVHPC_ROOT:-/nonexistent}/profilers/Nsight_Systems/bin" \
                      "${NVHPC_ROOT:-/nonexistent}/profilers/Nsight_Systems/target-linux-x64")
NCU=$(find_tool ncu "${NVHPC_ROOT:-/nonexistent}/profilers/Nsight_Compute")

# Folder of libcupti.so, needed by NVCOMPILER_ACC_TIME. Prefer the default CUDA
# of the SDK, then its newest CUDA version.
CUPTI_DIR=
for d in "${NVHPC_CUDA_HOME:-/nonexistent}/extras/CUPTI/lib64" "${CUDA_HOME:-/nonexistent}/extras/CUPTI/lib64" \
         $(ls -d "${NVHPC_ROOT:-/nonexistent}"/cuda/*/extras/CUPTI/lib64 2> /dev/null | sort -rV); do
   [[ -e "$d/libcupti.so" ]] && { CUPTI_DIR=$d; break; }
done

# ---------------------------------------------------------------------------
# Per-rank launcher. mpirun starts it once per rank:
#   rank_exec.sh <log prefix> <all|0> [profiler args...] :: <solver args...>
# The profiler runs on the ranks given by the second argument; the other ranks
# run the solver alone. "%r" in the profiler arguments becomes the rank.
# ---------------------------------------------------------------------------
RANK_EXEC="$OUT/rank_exec.sh"
cat > "$RANK_EXEC" << 'EOF'
#!/bin/bash
rank=${OMPI_COMM_WORLD_RANK:-${PMIX_RANK:-${PMI_RANK:-${SLURM_PROCID:-0}}}}
log=$1; which=$2; shift 2
prof=(); while [[ $# -gt 0 && "$1" != "::" ]]; do prof+=("${1//%r/$rank}"); shift; done
shift
if [[ "$which" != all && "$which" != "$rank" ]]; then prof=(); fi
exec "${prof[@]}" "$@" > "${log}_rank${rank}.log" 2>&1
EOF
chmod +x "$RANK_EXEC"

# run_step <name> <command...>: run, time and record one command
run_step() {
   local name=$1; shift
   local start t0 status
   start=$(date +%FT%T)
   note "START $name: $*"
   if (( DRY_RUN )); then
      printf '%q ' "$@"; echo
      printf '%s\tdry-run\t%s\t0\t%s\n' "$name" "$start" "$*" >> "$STEPS"
      return 0
   fi
   t0=$(date +%s)
   "$@"
   status=$?
   printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$status" "$start" "$(( $(date +%s) - t0 ))" "$*" >> "$STEPS"
   note "END   $name: exit $status"
   return $status
}

# dump_stacks <file>: what every solver process of this user is doing, for a
# run that is about to reach its time limit (a hang, or simply too slow)
dump_stacks() {
   local file=$1 pid gdb
   gdb=$(command -v gdb || true)
   {
      echo "== $(date -Is) on $(hostname): solver processes shortly before the time limit"
      ps -u "$(id -u)" -o pid,stat,etime,time,pcpu,rss,wchan:32,args 2> /dev/null | awk -v s="$SOLVER_NAME" 'NR == 1 || index($0, s)'
      echo; command -v nvidia-smi > /dev/null && nvidia-smi 2>&1
      for pid in $(pgrep -u "$(id -u)" -x "$SOLVER_NAME"); do
         echo; echo "== process $pid"
         grep -E '^(State|Threads|VmRSS)' "/proc/$pid/status" 2> /dev/null
         if [[ -n "$gdb" ]]; then
            timeout 120 "$gdb" -p "$pid" -batch -nx -ex 'set pagination off' -ex 'thread apply all bt' 2>&1 | \
               grep -v -E '^\[(New LWP|Thread debugging|Inferior)'
         else
            echo "(gdb not found: no stack trace)"
         fi
      done
   } > "$file" 2>&1
}

# run_limited <name> <command...>: run_step with the --step-timeout limit. A
# watchdog writes the stacks shortly before the limit; mpirun is killed 2 min
# after the limit if it ignores TERM, and left-over solver processes after it.
run_limited() {
   local name=$1; shift
   local wd= status
   if (( ! DRY_RUN && STEP_S > 300 )); then
      ( trap 'kill $sp 2> /dev/null; exit 0' TERM
        sleep $(( STEP_S - 120 )) & sp=$!; wait $sp
        note "$name is close to its time limit: stacks in logs/${name}_stacks.txt"
        dump_stacks "$OUT/logs/${name}_stacks.txt" ) &
      wd=$!
   fi
   run_step "$name" timeout -k 120 "$STEP_TIMEOUT" "$@"
   status=$?
   [[ -n "$wd" ]] && { kill "$wd" 2> /dev/null; wait "$wd" 2> /dev/null; }
   if (( ! DRY_RUN )) && pgrep -u "$(id -u)" -x "$SOLVER_NAME" > /dev/null; then
      note "killing solver processes left over by $name"
      pkill -KILL -u "$(id -u)" -x "$SOLVER_NAME"; sleep 5
   fi
   return $status
}

# run_solver <name> <all|0> [VAR=value ...] [-- profiler args...]
# Runs the solver on NP ranks with the per-rank launcher.
run_solver() {
   local name=$1 which=$2; shift 2
   local envs=() prof=()
   while (( $# )) && [[ "$1" != "--" ]]; do envs+=("$1"); shift; done
   (( $# )) && shift
   prof=("$@")
   local cmd=("$RANK_EXEC" "$OUT/logs/$name" "$which" "${prof[@]}" :: "$SOLVER" "$CONTROL")
   (( ${#envs[@]} )) && cmd=(env "${envs[@]}" "${cmd[@]}")
   if (( NP > 1 )); then
      # shellcheck disable=SC2206
      cmd=(mpirun -np "$NP" $MPIRUN_ARGS "${cmd[@]}")
   fi
   run_limited "$name" "${cmd[@]}"
}

# The solver statistics of rank 0, as "key<TAB>value" lines
solver_stats() {
   local log=$1
   sed -n -e 's/.*elements with polynomial order *\([0-9.]*\) *(NDOF = *\([0-9]*\)).*/order\t\1\nNDOF\t\2/p' \
          -e 's/.*Preprocessing time: *\([0-9.E+-]*\).*/preprocessing_s\t\1/p' \
          -e 's/.*Simulation elapsed time: *\([0-9.E+-]*\).*/simulation_s\t\1/p' \
          -e 's/.*Solver efficiency: *\([0-9.E+-]*\).*/efficiency_s_per_MDOF_iter\t\1/p' "$log"
}

# nsys_tables <report.nsys-rep>: SQLite export, CSV and text tables, analysis rules
nsys_tables() {
   local rep=$1 base=${1%.nsys-rep}
   local reports="cuda_gpu_kern_sum cuda_gpu_mem_time_sum cuda_gpu_mem_size_sum cuda_api_sum openacc_sum \
                  cuda_kern_exec_sum cuda_gpu_trace osrt_sum mpi_event_sum nvtx_sum"
   local r
   [[ -f "$rep" ]] || (( DRY_RUN )) || { note "missing $rep"; return 1; }
   run_step "export_$(basename "$base")" "$NSYS" export --type sqlite --force-overwrite true -o "$base.sqlite" "$rep"
   for r in $reports; do
      run_step "stats_$(basename "$base")_$r" "$NSYS" stats --format csv --output "$base" -r "$r" "$base.sqlite"
   done
   (( DRY_RUN )) || "$NSYS" stats --format column -r cuda_gpu_kern_sum,cuda_gpu_mem_time_sum,cuda_gpu_mem_size_sum,cuda_api_sum,openacc_sum \
                    "$base.sqlite" > "${base}_stats.txt" 2>&1
   run_step "analyze_$(basename "$base")" "$NSYS" analyze --format csv --output "$base" "$base.sqlite"
   run_step "analyze_gaps1ms_$(basename "$base")" "$NSYS" analyze --format csv --output "${base}_gaps1ms" \
            -r gpu_gaps:gap=1 "$base.sqlite"
   (( DRY_RUN )) || "$NSYS" analyze -r gpu_gaps:gap=1,gpu_time_util "$base.sqlite" > "${base}_analyze.txt" 2>&1
   (( DRY_RUN )) || kernel_table "${base}_cuda_gpu_trace.csv" "$OUT/build_ptxas_kernels.tsv" > "${base}_kernels.tsv"
}

# ptxas_table <build log> <arch or empty>: registers, stack and spills of every
# GPU kernel for one architecture (sm_90...), from the -gpu=ptxinfo messages
ptxas_table() {
   echo -e "kernel\tarch\tregisters\tstack_B\tspill_stores_B\tspill_loads_B"
   awk -F"'" -v want="$2" '
      /Compiling entry function/ { k = ""; if (want == "" || $4 == want) { k = $2; a = $4; props = 0; st = sp = ld = "" }; next }
      k != "" && /Function properties for / { p = $0; sub(/.*Function properties for /, "", p); props = (p == k); next }
      k != "" && props && /bytes stack frame/ { split($0, w, /[^0-9]+/); st = w[2]; sp = w[3]; ld = w[4]; props = 0; next }
      k != "" && /Used [0-9]+ registers/ { r = $0; sub(/.*Used /, "", r); sub(/ registers.*/, "", r)
                                           print k "\t" a "\t" r "\t" st "\t" sp "\t" ld; k = "" }' "$1" | \
      sort -t$'\t' -k5,5nr -k3,3nr
}

# kernel_table <cuda_gpu_trace.csv> <ptxas table>: one line per kernel of the
# time loop, by total time: launches, times, share of the GPU time, launch
# configuration of the first launch (grid, block, registers per thread,
# shared memory) and, from the build, spills and stack
kernel_table() {
   local trace=$1 ptx=$2
   [[ -f "$trace" ]] || { echo "no kernel trace ($trace)"; return 0; }
   [[ -f "$ptx" ]] || ptx=
   echo -e "kernel\tlaunches\ttotal_ms\tshare_%\tavg_us\tmin_us\tmax_us\tgrid\tblock\tregisters\tstatic_smem_MB\tdynamic_smem_MB\tspill_stores_B\tspill_loads_B\tstack_B"
   awk -F, -v ptx="$ptx" '
      BEGIN { if (ptx != "") while ((getline line < ptx) > 0) { split(line, f, "\t"); build[f[1]] = f[5] "\t" f[6] "\t" f[4] } }
      FNR == 1 { for (i = 1; i <= NF; i++) { h = $i; gsub(/"/, "", h); sub(/ \(.*/, "", h); col[h] = i }; next }
      { gsub(/"/, "") }
      ("GrdX" in col) && $col["GrdX"] != "" {
         name = ("Name" in col) ? $col["Name"] : $NF; d = $col["Duration"]
         if (!(name in n)) { order[++m] = name; mn[name] = d
            cfg[name] = $col["GrdX"] "x" $col["GrdY"] "x" $col["GrdZ"] "\t" $col["BlkX"] "x" $col["BlkY"] "x" $col["BlkZ"] "\t" \
                        $col["Reg/Trd"] "\t" $col["StcSMem"] "\t" $col["DymSMem"] }
         n[name]++; t[name] += d; all += d; if (d < mn[name]) mn[name] = d; if (d > mx[name]) mx[name] = d }
      END { for (i = 1; i <= m; i++) { k = order[i]
               b = (k in build) ? build[k] : "\t\t"
               printf "%s\t%d\t%.3f\t%.1f\t%.1f\t%.1f\t%.1f\t%s\t%s\n", k, n[k], t[k] / 1e6, 100 * t[k] / all,
                      t[k] / n[k] / 1e3, mn[k] / 1e3, mx[k] / 1e3, cfg[k], b } }' "$trace" | sort -t$'\t' -k3,3gr
}

note "HORSES3D profiling: control=$CONTROL np=$NP modes=$MODES out=$OUT"
note "nsys=${NSYS:-not found}  ncu=${NCU:-not found}  cupti=${CUPTI_DIR:-not found}"
cp "$CONTROL" "$OUT/"

# ---------------------------------------------------------------------------
if has_mode info; then
   {
      echo "date:     $(date -Is)"
      echo "host:     $(hostname)"
      echo "control:  $CONTROL"
      echo "solver:   $(readlink -f "$SOLVER")"
      echo "ranks:    $NP"
      echo "commit:   $(git -C "$SOLVER_DIR" rev-parse HEAD 2>/dev/null)"
      echo "branch:   $(git -C "$SOLVER_DIR" rev-parse --abbrev-ref HEAD 2>/dev/null)"
      echo "modified: $(git -C "$SOLVER_DIR" status --porcelain --untracked-files=no 2>/dev/null | wc -l) tracked files"
      echo "slurm:    job=${SLURM_JOB_ID:-} nodes=${SLURM_JOB_NODELIST:-} gpus=${SLURM_JOB_GPUS:-${CUDA_VISIBLE_DEVICES:-}}"
      echo "runs as:  $(id -un) (uid $(id -u))"
      echo; echo "== uname";      uname -a
      echo; echo "== nvfortran";  nvfortran --version 2>&1 | sed '/^$/d'
      echo; echo "== mpirun";     mpirun --version 2>&1 | head -2
      echo; echo "== profilers in the SDK"; ls -d "${NVHPC_ROOT:-/nonexistent}"/profilers/*/ 2>&1
      echo "nsys=$NSYS ncu=$NCU cupti=$CUPTI_DIR"
      echo; echo "== nsys";       [[ -n "$NSYS" ]] && "$NSYS" --version 2>&1
      echo; echo "== ncu";        [[ -n "$NCU" ]] && "$NCU" --version 2>&1 | tail -1
      echo; echo "== nvidia-smi"; nvidia-smi --query-gpu=index,name,memory.total,driver_version,clocks.max.sm,clocks.max.mem \
                                     --format=csv 2>&1
      echo; echo "== OpenACC";    command -v nvaccelinfo > /dev/null && nvaccelinfo 2>&1 | head -40
      echo; echo "== GPU performance counters (ncu and gpumetrics need them; RmProfilingAdminOnly: 1 = administrators only)"
      grep RmProfilingAdminOnly /proc/driver/nvidia/params 2>&1
   } > "$OUT/info.txt" 2>&1
   nvidia-smi -q > "$OUT/nvidia-smi_q.txt" 2>&1
   nvidia-smi topo -m > "$OUT/nvidia-smi_topo.txt" 2>&1
   note "GPUs: $(nvidia-smi --query-gpu=name,compute_cap --format=csv,noheader 2>/dev/null | sort | uniq -c | tr -s ' \n' ' ')"
   note "GPU performance counters: $(grep RmProfilingAdminOnly /proc/driver/nvidia/params 2>/dev/null || echo unknown)" \
        "(1: administrators only, then Nsight Compute and gpumetrics fail)"
   if [[ -f "$SOLVER_DIR/build_profile.log" ]]; then
      cp "$SOLVER_DIR/build_profile.log" "$OUT/"
      # Registers and spills of every kernel for the GPUs of this node
      cc=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n 1 | tr -d ' .')
      ptxas_table "$OUT/build_profile.log" "${cc:+sm_$cc}" > "$OUT/build_ptxas_kernels.tsv"
   fi
   note "info written"
fi

# ---------------------------------------------------------------------------
if has_mode efficiency; then
   mkdir -p "$OUT/efficiency"
   printf 'run\tkey\tvalue\n' > "$OUT/efficiency/solver_stats.tsv"
   # Plain runs for the timings, with nothing else running: sampling the GPUs
   # with nvidia-smi slowed the time loop 2.2 times (run 50649634861)
   for (( i = 1; i <= REPEATS; i++ )); do
      run_solver "efficiency_run$i" all
      status=$?
      if (( i == 1 && status != 0 )); then
         note "the first plain run failed (exit $status): stopping, there is nothing to profile"
         exit 1
      fi
      (( DRY_RUN )) || solver_stats "$OUT/logs/efficiency_run${i}_rank0.log" | sed "s/^/$i\t/" >> "$OUT/efficiency/solver_stats.tsv"
   done
   # One more run with nvidia-smi sampling GPU memory and load every 0.5 s.
   # Its timing is recorded as run "sampled", apart from the others.
   smi_pid=
   if command -v nvidia-smi > /dev/null && (( ! DRY_RUN )); then
      nvidia-smi --query-gpu=timestamp,index,memory.used,memory.total,utilization.gpu,utilization.memory,power.draw,clocks.sm \
                 --format=csv,nounits -lms 500 > "$OUT/efficiency/nvidia-smi_sampled.csv" 2>&1 &
      smi_pid=$!
   fi
   run_solver efficiency_sampled all
   [[ -n "$smi_pid" ]] && kill "$smi_pid" 2> /dev/null
   (( DRY_RUN )) || solver_stats "$OUT/logs/efficiency_sampled_rank0.log" | sed "s/^/sampled\t/" >> "$OUT/efficiency/solver_stats.tsv"
   # Peak GPU memory of each GPU, in MiB
   if ls "$OUT"/efficiency/nvidia-smi_*.csv > /dev/null 2>&1; then
      awk -F', *' 'FNR > 1 && $3 ~ /^[0-9]+$/ { if ($3 > peak[$2]) peak[$2] = $3; total[$2] = $4 }
                   END { print "gpu\tpeak_memory_used_MiB\tmemory_total_MiB"; for (g in peak) print g "\t" peak[g] "\t" total[g] }' \
          "$OUT"/efficiency/nvidia-smi_*.csv > "$OUT/efficiency/gpu_memory_peak.tsv"
   fi
fi

# ---------------------------------------------------------------------------
if has_mode timeline; then
   if [[ -z "$NSYS" ]]; then
      note "timeline skipped: nsys not found"
   else
      mkdir -p "$OUT/timeline"
      trace=cuda,openacc,osrt,nvtx   # nvtx: phase ranges of PROFILE=YES builds that have them
      (( NP > 1 )) && trace+=,mpi
      run_solver timeline all -- "$NSYS" profile -o "$OUT/timeline/tgv_rank%r" --trace="$trace" \
                 --capture-range=cudaProfilerApi --capture-range-end=stop --force-overwrite=true
      for (( r = 0; r < NP; r++ )); do nsys_tables "$OUT/timeline/tgv_rank$r.nsys-rep"; done
   fi
fi

# ---------------------------------------------------------------------------
if has_mode acctime; then
   # CUPTI goes on the library path of mpirun itself: set inside the mpirun
   # command, the path replaced the one mpirun gives the ranks and MPI_Init
   # failed (run 50649634861)
   ( [[ -n "$CUPTI_DIR" ]] && export LD_LIBRARY_PATH="$CUPTI_DIR:${LD_LIBRARY_PATH:-}"
     run_solver acctime all NVCOMPILER_ACC_TIME=1 )
fi

# ---------------------------------------------------------------------------
if has_mode kernels; then
   kern_csv=$(ls "$OUT"/timeline/tgv_rank0*cuda_gpu_kern_sum*.csv 2> /dev/null | head -n 1)
   if [[ -z "$NCU" ]]; then
      note "kernels skipped: ncu not found"
   elif [[ ! -f "$kern_csv" ]] && (( ! DRY_RUN )); then
      note "kernels skipped: no kernel summary from the timeline ($kern_csv)"
   else
      mkdir -p "$OUT/kernels"
      if (( DRY_RUN )) && [[ ! -f "$kern_csv" ]]; then
         kernels=("<kernel name>")
         instances=(15)
      else
         # The summary is sorted by total time. Columns: Time (%), Total Time,
         # Instances, ..., Name (last). nvfortran kernel names have no commas.
         mapfile -t kernels   < <(awk -F, 'NR > 1 { gsub(/"/, ""); print $NF }' "$kern_csv" | head -n "$TOP_KERNELS")
         mapfile -t instances < <(awk -F, 'NR > 1 { gsub(/"/, ""); print $3 }' "$kern_csv" | head -n "$TOP_KERNELS")
      fi
      printf 'index\tkernel\tinstances_in_loop\tlaunch_skip\n' > "$OUT/kernels/kernels.tsv"
      for i in "${!kernels[@]}"; do
         k=${kernels[$i]}
         skip=$LAUNCH_SKIP
         n=${instances[$i]:-0}
         (( n > 0 && skip >= n )) && skip=$(( n - 1 ))
         printf '%s\t%s\t%s\t%s\n' "$((i + 1))" "$k" "$n" "$skip" >> "$OUT/kernels/kernels.tsv"
         rep="$OUT/kernels/k$((i + 1))"
         # Nsight Compute on rank 0 only; the other ranks run normally. Nsight
         # Systems names the kernels with a _gpu suffix that Nsight Compute
         # leaves out: match both (run 50649634861 profiled nothing).
         run_solver "kernel$((i + 1))" 0 -- "$NCU" --profile-from-start off -k "regex:^${k%_gpu}(_gpu)?\$" \
                    --launch-skip "$skip" --launch-count 1 --set full --import-source yes -o "$rep" -f
         klog="$OUT/logs/kernel$((i + 1))_rank0.log"
         if grep -qs ERR_NVGPUCTRPERM "$klog"; then
            note "kernels stopped: no permission for the GPU performance counters (ERR_NVGPUCTRPERM)"
            break
         fi
         grep -qs "No kernels were profiled" "$klog" && note "kernel$((i + 1)): Nsight Compute found no launch of $k"

         if [[ -f "$rep.ncu-rep" ]]; then
            "$NCU" --import "$rep.ncu-rep" --page details > "$rep"_details.txt 2>&1
            "$NCU" --import "$rep.ncu-rep" --page details --csv > "$rep"_details.csv 2>&1
            "$NCU" --import "$rep.ncu-rep" --page raw --csv > "$rep"_raw.csv 2>&1
         fi
      done
   fi
fi

# ---------------------------------------------------------------------------
if has_mode memory; then
   if [[ -z "$NSYS" ]]; then
      note "memory skipped: nsys not found"
   else
      mkdir -p "$OUT/memory"
      # Whole run, so the allocations of the set-up are included. Without the
      # OpenACC memory manager every allocation shows up as a CUDA allocation.
      run_solver memory all NVCOMPILER_ACC_MEM_MANAGE=0 -- "$NSYS" profile -o "$OUT/memory/tgv_mem_rank%r" \
                 --trace=cuda,openacc --cuda-memory-usage=true --force-overwrite=true
      for (( r = 0; r < NP; r++ )); do
         rep="$OUT/memory/tgv_mem_rank$r.nsys-rep"
         [[ -f "$rep" ]] || (( DRY_RUN )) || continue
         run_step "export_tgv_mem_rank$r" "$NSYS" export --type sqlite --force-overwrite true -o "${rep%.nsys-rep}.sqlite" "$rep"
         for t in cuda_gpu_mem_size_sum cuda_gpu_mem_time_sum cuda_api_sum; do
            run_step "stats_tgv_mem_rank${r}_$t" "$NSYS" stats --format csv --output "${rep%.nsys-rep}" -r "$t" "${rep%.nsys-rep}.sqlite"
         done
      done
   fi
fi

# ---------------------------------------------------------------------------
if has_mode gpumetrics; then
   if [[ -z "$NSYS" ]]; then
      note "gpumetrics skipped: nsys not found"
   else
      mkdir -p "$OUT/gpumetrics"
      # The option was renamed in Nsight Systems 2024; use the name this version knows
      if "$NSYS" profile --help 2>&1 | grep -q -- '--gpu-metrics-devices'; then
         gm=--gpu-metrics-devices=all
      else
         gm=--gpu-metrics-device=all
      fi
      # One session around mpirun: one process per GPU may sample its metrics.
      cmd=("$RANK_EXEC" "$OUT/logs/gpumetrics" all :: "$SOLVER" "$CONTROL")
      # shellcheck disable=SC2206
      (( NP > 1 )) && cmd=(mpirun -np "$NP" $MPIRUN_ARGS "${cmd[@]}")
      # The time loop only (cudaProfilerStart/Stop), like the timeline. The
      # output of nsys itself goes to logs/gpumetrics_nsys.log.
      rep="$OUT/gpumetrics/tgv_gpumetrics"
      run_limited gpumetrics bash -c 'log=$1; shift; exec "$@" > "$log" 2>&1' _ "$OUT/logs/gpumetrics_nsys.log" \
               "$NSYS" profile -o "$rep" --trace=cuda,openacc "$gm" \
               --capture-range=cudaProfilerApi --capture-range-end=stop --force-overwrite=true "${cmd[@]}"
      if grep -qs -E 'ERR_NVGPUCTRPERM|Insufficient privilege' "$OUT/logs/gpumetrics_nsys.log"; then
         note "gpumetrics: no permission for the GPU performance counters (ERR_NVGPUCTRPERM)"
      elif [[ ! -f "$rep.nsys-rep" ]] && (( ! DRY_RUN )); then
         # If the capture range did not start through mpirun, record the whole run
         note "gpumetrics: no report with the capture range; recording the whole run"
         run_limited gpumetrics_wholerun bash -c 'log=$1; shift; exec "$@" > "$log" 2>&1' _ "$OUT/logs/gpumetrics_wholerun_nsys.log" \
                  "$NSYS" profile -o "$rep" --trace=cuda,openacc "$gm" --force-overwrite=true "${cmd[@]}"
      fi
      if [[ -f "$rep.nsys-rep" ]] || (( DRY_RUN )); then
         run_step export_gpumetrics "$NSYS" export --type sqlite --force-overwrite true -o "$rep.sqlite" "$rep.nsys-rep"
      fi
   fi
fi

# REPORT.md: the main results of every mode in one file
if (( ! DRY_RUN )); then
   if command -v python3 > /dev/null; then
      python3 "$SCRIPT_DIR/summarize_profile.py" "$OUT" > "$OUT/logs/summarize.log" 2>&1 \
         && note "report: $OUT/REPORT.md" || note "summarize_profile.py failed: see logs/summarize.log"
   else
      note "python3 not found: no REPORT.md (run summarize_profile.py later)"
   fi
fi

note "done; results in $OUT"
column -t -s $'\t' "$STEPS" 2> /dev/null | cut -c1-160 || cat "$STEPS"
