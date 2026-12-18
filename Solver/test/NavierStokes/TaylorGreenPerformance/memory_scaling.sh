#!/bin/bash
#SBATCH --job-name=horses_mem
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --exclusive
#SBATCH --time=02:00:00
#SBATCH --output=memory_scaling-%j.out
########################################################################
#
#  memory_scaling.sh
#  -----------------
#  Measures the GPU (device) and host memory of horses3d.ns for several
#  polynomial orders on the TaylorGreenPerformance case (32^3 elements)
#  and checks them against the table of the paper
#  (response_to_reviewers.tex, tab:letter_r1_3h_memory).
#
#  Launch it from this directory (horses3d and SETUP already compiled):
#
#     sbatch memory_scaling.sh                       # p = 3 5 7, 1 GPU
#     sbatch memory_scaling.sh -p "2 3 4 5 6 7"
#     sbatch memory_scaling.sh -F                    # develop, FluxF/G/H still there (before PR #186)
#     sbatch --ntasks=2 --gres=gpu:2 memory_scaling.sh -n 2      # MPI, 2 GPUs
#
#  and look at memory_scaling-<jobid>.out. Every run is kept in
#  memory_runs_<jobid>/P<p>/; the report can be rebuilt with
#     ./memory_scaling.sh -r memory_runs_<jobid> [-F | -t CSV]
#
#  The script is self-contained: the paper table is embedded below.
#
#  What is measured, for every order (one after the other, same node):
#   - GPU: nvidia-smi memory.used sampled every 200 ms; peak minus the
#     idle value before the run, summed over the GPUs.
#   - GPU per process: memory nvidia-smi attributes to horses3d.ns.
#   - Host: maximum RSS of every rank (/usr/bin/time -v).
#  A first calibration run (8^3 mesh, p=2, a few MiB of mesh data) gives
#  the fixed cost of the CUDA context + OpenACC runtime; it is subtracted
#  before comparing with the paper, whose estimate does not include it.
#
#  Options:
#     -p "3 5 7"   polynomial orders                        (default "3 5 7")
#     -n NP        MPI ranks = GPUs (needs a PARALLEL build;
#                  match --ntasks/--gres of sbatch)        (default 1, serial)
#     -m MESH      mesh                    (default ../../TestMeshes/TaylorGreen32.mesh)
#     -s STEPS     time steps per run                       (default 20)
#     -F           compare with the table WITH FluxF/G/H (current develop)
#                  instead of the paper table (FluxF/G/H removed, PR #186)
#     -t CSV       external reference table (order,gpu_mem_GiB,host_mem_GiB)
#     -T TOL       tolerance of the check, in %             (default 10)
#     -o DIR       output directory          (default memory_runs_<jobid>)
#     -C           skip the calibration run
#     -r DIR       only rebuild the report of DIR (no GPU needed)
#     -h           this help
#
########################################################################
set -u

# Under sbatch the script runs from a spool copy: use the submit dir.
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then HERE=$SLURM_SUBMIT_DIR; else HERE=$(cd "$(dirname "$0")" && pwd); fi
cd "$HERE" || exit 1

ORDERS="3 5 7"
NP=1
MESH="$HERE/../../TestMeshes/TaylorGreen32.mesh"
CTX_MESH="$HERE/../../TestMeshes/TaylorGreen8.mesh"
STEPS=20
REFCSV=""
REFNAME="paper"
TOL_PCT=10
OUTDIR=""
CALIB=1
REPORT_ONLY=""

usage() { sed -n '/^#  memory_scaling.sh/,/^#####/p' "$0" | sed 's/^#//'; exit "${1:-0}"; }

while getopts "p:n:m:s:t:T:o:r:CFh" opt; do
   case $opt in
      p) ORDERS="$OPTARG" ;;
      n) NP="$OPTARG" ;;
      m) MESH=$(readlink -f "$OPTARG") ;;
      s) STEPS="$OPTARG" ;;
      t) REFCSV=$(readlink -f "$OPTARG") ;;
      T) TOL_PCT="$OPTARG" ;;
      o) OUTDIR="$OPTARG" ;;
      r) REPORT_ONLY=$(readlink -f "$OPTARG") ;;
      C) CALIB=0 ;;
      F) REFNAME="with_FluxFGH" ;;
      h) usage 0 ;;
      *) usage 1 ;;
   esac
done

########################################################################
#  Reference tables (GiB, TGV 32^3 mesh, 1 GPU, without CUDA context)
#  paper:        response_to_reviewers.tex, tab:letter_r1_3h_memory
#                (assumes FluxF/G/H removed, PR #186)
#  with_FluxFGH: same + 3*5*(p+1)^4 doubles/element (current develop;
#                the paper note gives 4.4 GiB at p=3, 30.7 GiB at p=7)
########################################################################
reference_table() {
   echo "order,gpu_mem_GiB,host_mem_GiB"
   case $1 in
      paper)        printf '%s\n' 2,2.23, 3,3.49, 4,5.36, 5,7.94, 6,11.35, 7,15.70, ;;
      with_FluxFGH) printf '%s\n' 2,2.52, 3,4.43, 4,7.65, 5,12.69, 6,20.15, 7,30.70, ;;
   esac
}

########################################################################
#  Measurements of one run directory -> one CSV line
########################################################################
measure() {
   local rd=$1 P=$2 n log nel ndof status gpu_tot gpu_max gpu_proc h_tot h_max
   n=$(cat "$rd/n_ranks" 2>/dev/null || echo 1)
   log="$rd/horses.log"
   status="ok"
   [ -f "$log" ] || status="no_log"
   [ -f "$rd/exit_code" ] && [ "$(cat "$rd/exit_code")" != "0" ] && status="failed(exit=$(cat "$rd/exit_code"))"
   grep -qiE 'out of memory|CUDA_ERROR_OUT_OF_MEMORY' "$log" 2>/dev/null && status="OOM"

   nel=$(grep -m1 -F ' elements with polynomial order ' "$log" 2>/dev/null | grep -oE '[0-9]+' | head -1)
   ndof=$(grep -m1 -F 'NDOF = ' "$log" 2>/dev/null | awk -F'NDOF = ' '{print $2}' | grep -oE '[0-9]+' | head -1)
   [ -z "$ndof" ] && [ -n "$nel" ] && ndof=$(( nel * (P+1)*(P+1)*(P+1) ))

   read -r gpu_tot gpu_max < <(awk -F', *' '
      FNR==NR { base[$1]=$2; next }
      { d=$3-base[$2]; if (d>peak[$2]) peak[$2]=d }
      END { t=0; m=0; for (g in peak) { t+=peak[g]; if (peak[g]>m) m=peak[g] }; printf "%d %d\n", t, m }' \
      "$rd/gpu_baseline.csv" "$rd/gpu_samples.csv" 2>/dev/null || echo "0 0")
   gpu_proc=$(awk -F', *' '$2 ~ /^[0-9]+$/ { s[$1]+=$2 } END { m=0; for (t in s) if (s[t]>m) m=s[t]; printf "%d\n", m }' \
              "$rd/gpu_procs.csv" 2>/dev/null || echo 0)
   read -r h_tot h_max < <(cat "$rd"/host_rss.*.txt 2>/dev/null | awk -F': ' '/Maximum resident set size/ { k=$2/1024; t+=k; if (k>m) m=k } END { printf "%d %d\n", t, m }')

   echo "$P,$n,${nel:-},${ndof:-},${gpu_tot:-0},${gpu_max:-0},${gpu_proc:-0},${h_tot:-0},${h_max:-0},$status"
}

########################################################################
#  Report
########################################################################
report() {
   local dir=$1 csv="$1/memory_results.csv" ctx=0
   echo "order,n_ranks,n_elements,ndof,gpu_peak_total_MiB,gpu_peak_max_gpu_MiB,gpu_proc_peak_MiB,host_rss_total_MiB,host_rss_max_rank_MiB,status" > "$csv"
   for rd in "$dir"/P*/; do
      [ -d "$rd" ] || continue
      P=$(basename "$rd"); P=${P#P}
      measure "$rd" "$P"
   done | sort -t, -k1,1n >> "$csv"

   if [ -d "$dir/CTX" ]; then
      measure "$dir/CTX" 2 > "$dir/CTX/ctx.csv"
      ctx=$(awk -F, '$10=="ok" { print $5 }' "$dir/CTX/ctx.csv"); ctx=${ctx:-0}
   fi

   echo
   echo "===================================================================================================="
   echo " HORSES3D GPU memory footprint  -  $dir"
   [ -f "$dir/info.txt" ] && sed 's/^/ /' "$dir/info.txt"
   echo "===================================================================================================="
   printf " Fixed cost (CUDA context + OpenACC runtime, 8^3 mesh p=2): %s MiB\n\n" "$ctx"
   awk -F, -v ctx="$ctx" 'NR==1 { next }
      { net=$5-ctx; bpd=($4>0)? net*1048576/$4 : 0
        printf " p=%-2s NDOF=%-10s GPU peak %7.2f GiB | minus ctx %7.2f GiB | %6.0f B/DOF | proc %7.2f GiB | host %6.2f GiB  [%s]\n",
               $1,$4,$5/1024,net/1024,bpd,$7/1024,$8/1024,$10 }' "$csv"

   if [ -z "$REFCSV" ]; then REFCSV="$dir/reference_${REFNAME}.csv"; reference_table "$REFNAME" > "$REFCSV"; fi
   if [ -f "$REFCSV" ]; then
      echo
      echo " Check against $(basename "$REFCSV")  (GPU peak minus fixed cost, tolerance ${TOL_PCT}%)"
      echo " ----------------------------------------------------------------------------"
      awk -F, -v tol="$TOL_PCT" -v ctx="$ctx" '
         FNR==NR { if ($0 ~ /^#/ || $1=="order") next; refg[$1]=$2; refh[$1]=$3; next }
         FNR==1 { next }
         { P=$1
           if (!(P in refg) || refg[P]=="") { printf " p=%-2s  not in the table\n", P; next }
           g=($5-ctx)/1024; e=100*(g-refg[P])/refg[P]; ok=(e<=tol && e>=-tol)?"OK":"MISMATCH"; if (ok!="OK") bad++
           line=sprintf(" p=%-2s  measured %7.2f GiB  paper %7.2f GiB  (%+6.1f%%)  %s", P, g, refg[P], e, ok)
           if (refh[P]!="") { h=$8/1024; e=100*(h-refh[P])/refh[P]; okh=(e<=tol && e>=-tol)?"OK":"MISMATCH"; if (okh!="OK") bad++
                              line=line sprintf("   host %6.2f vs %6.2f GiB (%+6.1f%%) %s", h, refh[P], e, okh) }
           print line }
         END { print (bad ? "\n RESULT: " bad " value(s) out of tolerance" : "\n RESULT: all values within tolerance") }
      ' "$REFCSV" "$csv"
   fi
   echo
   echo " CSV: $csv"
}

if [ -n "$REPORT_ONLY" ]; then report "$REPORT_ONLY"; exit 0; fi

########################################################################
#  From here on we need a GPU node: submit ourselves if not in SLURM
########################################################################
if [ -z "${SLURM_JOB_ID:-}" ]; then
   echo "Not inside a SLURM job: submitting it."
   exec sbatch --ntasks="$NP" --gres=gpu:"$NP" "$(readlink -f "$0")" "$@"
fi

module purge
module load hpc_sdk
module load nvhpc/24.11
export NVHPC_CUDA_HOME=$NVHPC_ROOT/cuda
export CUDA_HOME=$NVHPC_CUDA_HOME
export CUDA_PATH=$NVHPC_CUDA_HOME
export LD_LIBRARY_PATH=$NVHPC_ROOT/math_libs/12.6/targets/x86_64-linux/lib:$NVHPC_CUDA_HOME/lib64:$LD_LIBRARY_PATH
export LIBRARY_PATH=$NVHPC_ROOT/math_libs/12.6/targets/x86_64-linux/lib:$NVHPC_CUDA_HOME/lib64:$LIBRARY_PATH
export NVCOMPILER_COMM_LIBS_HOME=$NVHPC_ROOT/comm_libs/12.6
export OPAL_PREFIX=$NVHPC_ROOT/comm_libs/mpi

[ -x "$HERE/horses3d.ns" ] || { echo "ERROR: $HERE/horses3d.ns not found (./configure + make ns)"; exit 1; }
ls "$HERE"/SETUP/*.so >/dev/null 2>&1 || { echo "ERROR: compile the ProblemFile first: cd SETUP && make ns ..."; exit 1; }
[ -f "$MESH" ] || { echo "ERROR: mesh not found: $MESH"; exit 1; }

OUTDIR=${OUTDIR:-$HERE/memory_runs_$SLURM_JOB_ID}
mkdir -p "$OUTDIR"; OUTDIR=$(readlink -f "$OUTDIR")
{
   echo "job $SLURM_JOB_ID on $(hostname), $(date)"
   echo "commit $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null) ($(git -C "$HERE" rev-parse --abbrev-ref HEAD 2>/dev/null))"
   echo "GPU: $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader | head -1)"
   echo "orders: $ORDERS | ranks: $NP | steps: $STEPS | mesh: $(basename "$MESH")"
} > "$OUTDIR/info.txt"
cat "$OUTDIR/info.txt"
nvidia-smi

if [ "$NP" -gt 1 ]; then LAUNCH="mpirun -np $NP --bind-to none"; else LAUNCH=""; fi

# run_case <dir> <mesh> <order>
run_case() {
   local rd=$1 mesh=$2 P=$3 S1 S2 rc
   mkdir -p "$rd/RESULTS"
   ln -sfn "$HERE/SETUP" "$rd/SETUP"
   ln -sf "$(readlink -f "$HERE/horses3d.ns")" "$rd/horses3d.ns"
   echo "$NP" > "$rd/n_ranks"
   sed -e "s#^\(mesh file name *=\).*#\1 \"$mesh\"#I" \
       -e "s#^\(Polynomial order *=\).*#\1 $P#I" \
       -e "s#^\(Number of time steps *=\).*#\1 $STEPS#I" \
       -e "s#^\(Output Interval *=\).*#\1 $STEPS#I" \
       "$HERE/TaylorGreen.control" > "$rd/TaylorGreen.control"
   cat > "$rd/rank_wrapper.sh" << 'EOW'
#!/bin/bash
r=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-0}}
if [ -x /usr/bin/time ]; then exec /usr/bin/time -v -o host_rss.$r.txt ./horses3d.ns TaylorGreen.control
else exec ./horses3d.ns TaylorGreen.control; fi
EOW
   chmod +x "$rd/rank_wrapper.sh"

   ( cd "$rd"
     sleep 2
     nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits > gpu_baseline.csv
     nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 200 > gpu_samples.csv &
     S1=$!
     ( while true; do
          ts=$(date +%s.%N)
          nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader,nounits 2>/dev/null | sed "s/^/$ts, /" | cut -d, -f1,3
          sleep 0.5
       done ) > gpu_procs.csv &
     S2=$!
     $LAUNCH ./rank_wrapper.sh > horses.log 2>&1
     rc=$?
     sleep 1
     kill $S1 $S2 2>/dev/null; wait $S1 $S2 2>/dev/null
     echo $rc > exit_code )
   printf "   %-4s p=%s exit=%s  GPU peak %s MiB\n" "$(basename "$rd")" "$P" "$(cat "$rd/exit_code")" \
          "$(measure "$rd" "$P" | cut -d, -f5)"
}

if [ "$CALIB" -eq 1 ] && [ -f "$CTX_MESH" ]; then
   echo "== Calibration run (fixed GPU cost)"
   run_case "$OUTDIR/CTX" "$CTX_MESH" 2
fi
for P in $ORDERS; do
   echo "== p = $P"
   run_case "$OUTDIR/P$P" "$MESH" "$P"
done

report "$OUTDIR"
