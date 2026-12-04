#!/bin/bash
##------------------------ Start job description -----------------------
#
# Launches one of the horsesConverter tools through SLURM. The tool is selected by the
# "Task" keyword of the control file:
#     Task = meshInterpolation   (.hsol -> another mesh)
#     Task = horsesMesh2OF       (.hmesh -> OpenFOAM polyMesh, written to ./foamFiles)
#     Task = OF2Horses           (OpenFOAM VTK result -> .hsol)
#
# Usage (from the case directory; the LOG directory must exist before submitting):
#     mkdir -p LOG
#     sbatch run_horsesConverter.sh [control file] [horses3d version]
#
#   control file       default: horsesConverter.convert  (a template is generated if it does not exist)
#   horses3d version   default: miguel_test_case_step_cpu  -> ~/apps/horses3d-gpu-<version>
#
# Alternatively, set EXEC to the full path of horsesConverter:
#     EXEC=/path/to/Solver/bin/horsesConverter sbatch run_horsesConverter.sh my.convert
#
# horsesConverter is a serial program with OpenMP loops: it runs on ONE task and uses
# --cpus-per-task threads. Increase --cpus-per-task, not --ntasks.
##----------------------------------------------------------------------

#SBATCH --qos=gp_debug
#SBATCH --account=ehpc592
#SBATCH --chdir=.
##SBATCH --job-name=converter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
##SBATCH --constraint=highmem
#SBATCH --time=6:00:00 # Max Wallclock 72h
#SBATCH -e LOG/err-%j.log
#SBATCH -o LOG/out-%j.log

export OMP_SCHEDULE="guided"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export SRUN_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-1}

module purge

module load openmpi/4.1.5-gcc hdf5/1.14.1-2-gcc-openmpi ucx/1.16.0-gcc metis/5.1.0-gcc  binutils/2.37 zlib/1.3.1-gcc

export METIS_DIR=$METIS_ROOT

CONTROL_FILE=${1:-horsesConverter.convert}
HORSES_VERSION=${2:-miguel_test_case_step_cpu}
EXEC=${EXEC:-~/apps/horses3d-gpu-$HORSES_VERSION/Solver/bin/horsesConverter}

# ---- Checks ------------------------------------------------------------
if [ ! -x "$EXEC" ]; then
    echo "ERROR: horsesConverter not found or not executable: $EXEC"
    exit 1
fi

if [ -f "$CONTROL_FILE" ]; then
    TASK=$(grep -E '^[[:space:]]*Task[[:space:]]*=' "$CONTROL_FILE" | head -n1 | cut -d= -f2 | tr -d '[:space:]')
    case "$TASK" in
        meshInterpolation|horsesMesh2OF|OF2Horses) ;;
        *) echo "ERROR: unknown or missing 'Task' in $CONTROL_FILE (found: '$TASK')."
           echo "       Valid tasks: meshInterpolation, horsesMesh2OF, OF2Horses"
           exit 1 ;;
    esac
else
    # horsesConverter writes a template control file and exits when it does not exist
    TASK="(control file not found: a template will be generated)"
fi

echo "##########################################################################"
echo "#"
echo "# horsesConverter task : $TASK"
echo "# Control file         : $CONTROL_FILE"
echo "# Executable           : $EXEC"
echo "# Running with $SLURM_NTASKS task and $OMP_NUM_THREADS OpenMP threads"
echo "# On nodes $SLURM_JOB_NODELIST"
echo "#"
echo "##########################################################################"

srun -n 1 -c "$OMP_NUM_THREADS" "$EXEC" "$CONTROL_FILE"
