#!/bin/bash -l
#
# Build HORSES3D for profiling and profile the Taylor-Green case on a whole GPU
# node of nibbler, in one SLURM job, the same way as the GitHub workflow
# .github/workflows/Profiling_parallel_GPU.yml. The job ends by writing
# REPORT.md and copying the results to the --dest folder.
#
# No special rights are needed, except for Nsight Compute and the GPU metrics.
# Those read the GPU performance counters: run this script as root (sudo), or as
# a user on a node where the driver lets all users read them
# (RmProfilingAdminOnly: 0 in /proc/driver/nvidia/params). Without that, they
# fail and everything else is still measured.
# See ADMIN.md in this folder.
#
# Usage, from anywhere in a clone of the branch profiling/tgv-p7-5steps:
#   Solver/test/NavierStokes/TaylorGreenProfiling/nibbler_profile.sh [options]
#
#   --owner USER      account that gets the results (default: who runs this script,
#                     also through sudo)
#   --dest DIR        folder for the results (default ~/horses3d_profiling of the owner)
#   --order N         polynomial order (default 7)
#   --steps N         time steps (default 5; the first one is warm-up)
#   --np N            MPI ranks = GPUs (default 2)
#   --modes LIST      profile_case.sh modes (default all)
#   --top-kernels N   kernels studied with Nsight Compute (default 5)
#   --reg-caps LIST   also build and time the solver with these limits of registers
#                     per thread (GPU_MAXREGCOUNT, 128 in the normal build), for
#                     example 64,255. REPORT.md compares every kernel. Each one
#                     adds a build and four short runs.
#   --partition P     SLURM partition (default gpu)
#   --time T          SLURM time limit (default 12:00:00)
#   --reservation R   SLURM reservation to run in (for example one on n001)
#   --skip-build      use the build already in this clone
#   --wait            stay until the job ends, then print where the report is
#   -h, --help        this text
#
# Without --wait the script returns once the job is submitted; the job can
# wait days for a whole node. Follow it with: squeue -j <job id>

set -o pipefail

OWNER=${SUDO_USER:-$(id -un)}
DEST=
ORDER=7
STEPS=5
NP=2
MODES=all
TOP_KERNELS=5
REG_CAPS=
REG_MAIN=128
PARTITION=gpu
TIME_LIMIT=12:00:00
RESERVATION=
SKIP_BUILD=0
WAIT=0

usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit "${1:-0}"; }

while (( $# )); do
   case "$1" in
      --owner)       OWNER=$2; shift 2 ;;
      --dest)        DEST=$2; shift 2 ;;
      --order)       ORDER=$2; shift 2 ;;
      --steps)       STEPS=$2; shift 2 ;;
      --np)          NP=$2; shift 2 ;;
      --modes)       MODES=$2; shift 2 ;;
      --top-kernels) TOP_KERNELS=$2; shift 2 ;;
      --reg-caps)    REG_CAPS=$2; shift 2 ;;
      --partition)   PARTITION=$2; shift 2 ;;
      --time)        TIME_LIMIT=$2; shift 2 ;;
      --reservation) RESERVATION=$2; shift 2 ;;
      --skip-build)  SKIP_BUILD=1; shift ;;
      --wait)        WAIT=1; shift ;;
      -h|--help)     usage 0 ;;
      *)             echo "Unknown option: $1" >&2; usage 1 ;;
   esac
done
for v in "$ORDER" "$STEPS" "$NP" "$TOP_KERNELS"; do
   [[ "$v" =~ ^[0-9]+$ ]] || { echo "Not a number: $v" >&2; exit 1; }
done
[[ -z "$REG_CAPS" || "$REG_CAPS" =~ ^[0-9]+(,[0-9]+)*$ ]] || { echo "Bad --reg-caps: $REG_CAPS" >&2; exit 1; }
REG_CAPS=${REG_CAPS//,/ }
[[ "$MODES" =~ ^[a-z,]+$ ]] || { echo "Bad --modes: $MODES" >&2; exit 1; }
[[ "$TIME_LIMIT" =~ ^[0-9:-]+$ ]] || { echo "Bad --time: $TIME_LIMIT" >&2; exit 1; }
[[ -z "$RESERVATION$PARTITION" || "$RESERVATION$PARTITION" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "Bad --partition or --reservation" >&2; exit 1; }
[[ "$OWNER" =~ ^[A-Za-z0-9._-]+$ ]] && id "$OWNER" > /dev/null 2>&1 || { echo "Unknown --owner: $OWNER" >&2; exit 1; }
OWNER_HOME=$(getent passwd "$OWNER" | cut -d: -f6)
DEST=${DEST:-${OWNER_HOME:-/home/$OWNER}/horses3d_profiling}

CASE_DIR=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
SOLVER_DIR=$(cd "$CASE_DIR/../../.." && pwd)
REPO=$(cd "$SOLVER_DIR/.." && pwd)
[[ -f "$SOLVER_DIR/configure" && -f "$CASE_DIR/profile_case.sh" ]] || { echo "Run this script from a clone of horses3d-gpu" >&2; exit 1; }
SHA=$(git -C "$REPO" rev-parse --short=8 HEAD 2>/dev/null || echo unknown)
OUT=profile_P${ORDER}_${STEPS}steps_np${NP}_${SHA}_$(id -un)_$(date +%Y%m%d_%H%M)
CONTROL=TGV_P${ORDER}_${STEPS}steps.control

say() { echo "[$(date +%T)] $*"; }
say "clone: $REPO (commit $SHA), running as $(id -un)"
if (( EUID != 0 )); then
   say "not root: Nsight Compute and the GPU metrics need RmProfilingAdminOnly: 0 on the GPU node"
fi

# ---------------------------------------------------------------------------
# Environment: the same as the nibbler workflows
# ---------------------------------------------------------------------------
cat > "$CASE_DIR/nibbler_env.sh" << 'ENV_EOF'
if ! type module > /dev/null 2>&1; then
   for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh; do [[ -f $f ]] && source "$f" && break; done
fi
module purge
module load hpc_sdk
module load nvhpc/24.11
export NVHPC_CUDA_HOME=$NVHPC_ROOT/cuda
export CUDA_HOME=$NVHPC_CUDA_HOME
export CUDA_PATH=$NVHPC_CUDA_HOME
export LD_LIBRARY_PATH=$NVHPC_ROOT/math_libs/12.6/targets/x86_64-linux/lib:$NVHPC_CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}
export LIBRARY_PATH=$NVHPC_ROOT/math_libs/12.6/targets/x86_64-linux/lib:$NVHPC_CUDA_HOME/lib64:${LIBRARY_PATH:-}
export NVCOMPILER_COMM_LIBS_HOME=$NVHPC_ROOT/comm_libs/12.6
export OPAL_PREFIX=$NVHPC_ROOT/comm_libs/mpi
ENV_EOF
echo "export METIS_HOME=$REPO/metis-5.1.0/build/Linux-x86_64" >> "$CASE_DIR/nibbler_env.sh"
# The job runs as root in a clone of another account: without this, git refuses
# to read it and the report has no commit
echo "export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=safe.directory GIT_CONFIG_VALUE_0=\"$REPO\"" >> "$CASE_DIR/nibbler_env.sh"
# shellcheck disable=SC1091
source "$CASE_DIR/nibbler_env.sh" || { echo "Could not load the nvhpc/24.11 environment" >&2; exit 1; }
command -v nvfortran > /dev/null || { echo "nvfortran not found after module load nvhpc/24.11" >&2; exit 1; }

# ---------------------------------------------------------------------------
# Build: METIS, horses3d with PROFILE=YES, the test case
# ---------------------------------------------------------------------------
if (( ! SKIP_BUILD )); then
   if [[ ! -d "$METIS_HOME/lib" ]]; then
      say "building METIS 5.1.0"
      ( cd "$REPO" && module load cmake &&
        { [[ -f metis-5.1.0.tar.gz ]] || wget -q "https://src.fedoraproject.org/lookaside/pkgs/metis/metis-5.1.0.tar.gz/5465e67079419a69e0116de24fce58fe/metis-5.1.0.tar.gz"; } &&
        tar -xf metis-5.1.0.tar.gz && cd metis-5.1.0 &&
        sed -i 's/cmake_minimum_required(VERSION [0-9.]\+)/cmake_minimum_required(VERSION 3.5)/' CMakeLists.txt &&
        make config cc=gcc > metis_build.log 2>&1 && make >> metis_build.log 2>&1 &&
        mkdir -p build/Linux-x86_64/lib build/Linux-x86_64/bin &&
        { cp -r build/Linux-x86_64/libmetis/* build/Linux-x86_64/lib/ 2>/dev/null || true; } &&
        { cp -r build/Linux-x86_64/programs/* build/Linux-x86_64/bin/ 2>/dev/null || true; } ) \
         || { echo "METIS build failed: see $REPO/metis-5.1.0/metis_build.log" >&2; exit 1; }
   fi
   ( cd "$SOLVER_DIR" && ./configure > configure.log 2>&1 ) || { echo "configure failed: see $SOLVER_DIR/configure.log" >&2; exit 1; }
   # build_solver <register limit>: Solver/bin/horses3d.ns and Solver/build_profile.log
   build_solver() {
      say "building horses3d with PROFILE=YES, at most $1 registers per thread (about 15 minutes; log: Solver/build_profile.log)"
      ( cd "$SOLVER_DIR" &&
        make allclean COMPILER=nvfortran COMM=PARALLEL ENABLE_THREADS=NO WITH_METIS=YES > /dev/null 2>&1 &&
        make ns COMPILER=nvfortran COMM=PARALLEL ENABLE_THREADS=NO WITH_METIS=YES PROFILE=YES GPU_MAXREGCOUNT="$1" > build_profile.log 2>&1 ) \
         || { echo "Build failed: see $SOLVER_DIR/build_profile.log (last lines below)" >&2; tail -n 30 "$SOLVER_DIR/build_profile.log" >&2; exit 1; }
   }
   # The other register limits first, each kept in Solver/regcap/r<limit>; the
   # normal build last, so that it is the one left in Solver/bin
   rm -rf "$SOLVER_DIR/regcap"
   for cap in $REG_CAPS; do
      [[ "$cap" == "$REG_MAIN" ]] && continue
      build_solver "$cap"
      mkdir -p "$SOLVER_DIR/regcap/r$cap/bin" &&
      cp "$SOLVER_DIR/bin/horses3d.ns" "$SOLVER_DIR/regcap/r$cap/bin/" &&
      cp "$SOLVER_DIR/build_profile.log" "$SOLVER_DIR/regcap/r$cap/" || exit 1
   done
   build_solver "$REG_MAIN"
   say "building the test case"
   ( cd "$CASE_DIR/SETUP" && { make clean > /dev/null 2>&1 || true; } &&
     make ns COMPILER=nvfortran COMM=PARALLEL ENABLE_THREADS=NO WITH_METIS=YES > build_case.log 2>&1 ) \
      || { echo "Test case build failed: see $CASE_DIR/SETUP/build_case.log" >&2; exit 1; }
fi
[[ -x "$CASE_DIR/horses3d.ns" ]] || { echo "No $CASE_DIR/horses3d.ns: build first (without --skip-build)" >&2; exit 1; }

for cap in $REG_CAPS; do
   [[ "$cap" == "$REG_MAIN" || -x "$SOLVER_DIR/regcap/r$cap/bin/horses3d.ns" ]] ||
      { echo "No build with $cap registers in Solver/regcap: run without --skip-build" >&2; exit 1; }
done

# Control file: requested order and number of steps, residuals every step
sed -e "s/^Polynomial order .*/Polynomial order      = ${ORDER}/" \
    -e "s/^Number of time steps .*/Number of time steps  = ${STEPS}/" \
    -e "s/^Output Interval .*/Output Interval       = 1/" \
    "$CASE_DIR/TaylorGreenProfiling.control" > "$CASE_DIR/$CONTROL"

# ---------------------------------------------------------------------------
# The SLURM job: profile_case.sh, REPORT.md, copy of the results to --dest
# ---------------------------------------------------------------------------
JOB="$CASE_DIR/nibbler_profile_job.sh"
cat > "$JOB" << JOB_EOF
#!/bin/bash -l
#SBATCH --job-name=TGVProfilingAdmin
#SBATCH --ntasks=${NP}
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --partition=${PARTITION}
#SBATCH --gres=gpu:${NP}
#SBATCH --exclusive
#SBATCH --time=${TIME_LIMIT}
#SBATCH --output=${CASE_DIR}/slurm-%j.out
${RESERVATION:+#SBATCH --reservation=${RESERVATION}}

source "${CASE_DIR}/nibbler_env.sh"
cd "${CASE_DIR}"
mkdir -p "${OUT}"
{
  echo "node: \$SLURM_JOB_NODELIST, job \$SLURM_JOB_ID, GPUs \$CUDA_VISIBLE_DEVICES, started \$(date -Is), as \$(id -un)"
  grep RmProfilingAdminOnly /proc/driver/nvidia/params 2>&1
  echo "jobs on the node:"
  squeue -w "\$SLURM_JOB_NODELIST" -o '%i %u %j %b %C %T %M' 2>/dev/null
  scontrol show job "\$SLURM_JOB_ID" 2>/dev/null
} > "${OUT}/slurm_node.txt"

# Results to ${DEST}, owned by ${OWNER}: the whole folder, a .tar.gz of it, and
# a small one to send (REPORT.md, tables, logs, Nsight Compute reports).
save() {
  [[ -f "${OUT}/REPORT.md" ]] || python3 "${CASE_DIR}/summarize_profile.py" "${OUT}" > /dev/null 2>&1
  cp "slurm-\$SLURM_JOB_ID.out" "${OUT}/" 2>/dev/null
  mkdir -p "${DEST}" &&
  cp -a "${OUT}" "${DEST}/" &&
  tar -czf "${DEST}/${OUT}.tar.gz" "${OUT}" &&
  tar -czf "${DEST}/${OUT}_send.tar.gz" --exclude='*.nsys-rep' --exclude='*.sqlite' \\
      --exclude='*.qdstrm' --exclude='*_raw.csv' --exclude='*cuda_gpu_trace.csv' "${OUT}" ||
    echo "could not copy the results to ${DEST}: they are in ${CASE_DIR}/${OUT}"
  if [[ \$EUID -eq 0 ]]; then
    chown -R "${OWNER}:" "${DEST}/${OUT}" "${DEST}/${OUT}.tar.gz" "${DEST}/${OUT}_send.tar.gz" 2>/dev/null
    chown "${OWNER}:" "${DEST}" 2>/dev/null
  fi
  echo "results: ${DEST}/${OUT} (report: ${DEST}/${OUT}/REPORT.md)"
  echo "file to send: ${DEST}/${OUT}_send.tar.gz"
}
trap 'save; exit 143' TERM

./profile_case.sh --np ${NP} --modes ${MODES} --top-kernels ${TOP_KERNELS} \\
                  --step-timeout 90m --mpirun-args "--bind-to none" --out ${OUT} ${CONTROL}

# The same case with other limits of registers per thread: timings and timeline
for cap in ${REG_CAPS}; do
  [[ \$cap == ${REG_MAIN} ]] && continue
  ./profile_case.sh --np ${NP} --modes info,efficiency,timeline --solver "${SOLVER_DIR}/regcap/r\$cap/bin/horses3d.ns" \\
                    --step-timeout 90m --mpirun-args "--bind-to none" --out "${OUT}/regs_\$cap" ${CONTROL}
done
if [[ -n "${REG_CAPS}" ]]; then
  echo ${REG_MAIN} > "${OUT}/regcap.txt"
  python3 "${CASE_DIR}/summarize_profile.py" "${OUT}"
fi
save
JOB_EOF
chmod +x "$JOB"

job_id=$(sbatch --parsable "$JOB") || { echo "sbatch failed" >&2; exit 1; }
say "submitted SLURM job $job_id (whole node of partition $PARTITION, time limit $TIME_LIMIT)"
say "results will be in $DEST/$OUT (report: REPORT.md), owned by $OWNER"
say "file to send when it ends: $DEST/${OUT}_send.tar.gz"
say "follow it with:  squeue -j $job_id    and    tail -f $CASE_DIR/slurm-$job_id.out"
say "cancel it with:  scancel $job_id"
squeue -j "$job_id" -o '%i %j %T %R' 2>/dev/null

if (( WAIT )); then
   while squeue -j "$job_id" -h 2>/dev/null | grep -q .; do sleep 60; done
   sacct -j "$job_id" --format=JobID,State,ExitCode,Elapsed,NodeList 2>/dev/null
   if [[ -f "$DEST/$OUT/REPORT.md" ]]; then
      say "done: $DEST/$OUT/REPORT.md"
      say "file to send: $DEST/${OUT}_send.tar.gz"
   else
      say "the job ended without a report: see $CASE_DIR/slurm-$job_id.out"
      exit 1
   fi
fi
