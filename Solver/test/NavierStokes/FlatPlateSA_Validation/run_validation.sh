#!/usr/bin/env bash
#
# Spalart-Allmaras flat plate: wall-resolved vs. wall-modeled validation.
#
# Each case (resolved, modeled) runs <case>.control: full multigrid (FMG) from N = 1 to
# N = 4, followed by FAS iterations at N = 4. See README.md.
#
# usage:  ./run_validation.sh [NP]
#
#   NP                   number of MPI ranks (default: 4)
#   HORSES3D_MESHES_DIR  clone of https://github.com/horses-framework/horses3d-meshes (required)
#   MAKE_OPTS            options to build the problem file, as for the solver, e.g.
#                        "MODE=RELEASE COMPILER=gfortran COMM=PARALLEL WITH_METIS=YES"
#   MPIRUN               MPI launcher (default: "mpiexec -n NP")
#   CASES                cases to run (default: "resolved modeled")
#   PYTHON               Python interpreter for the mesh and plot scripts (default: python3)
#
set -euo pipefail

NP=${1:-4}
cd "$(dirname "$0")"
: "${HORSES3D_MESHES_DIR:?set HORSES3D_MESHES_DIR to a clone of horses3d-meshes}"
PYTHON=${PYTHON:-python3}
MPIRUN=${MPIRUN:-"mpiexec -n $NP"}
CASES=${CASES:-"resolved modeled"}
GEN="$HORSES3D_MESHES_DIR/flat-plate/generate_flat_plate_mesh.py"

mkdir -p MESH RESULTS

# Meshes: y+ ~ 1 at the first LGL node for N = 4 (resolved); wall-model matching point
# (top of the first cell) at y+ ~ 100 around x = 1 (modeled)
"$PYTHON" "$GEN" -o MESH/FlatPlateResolved.mesh --n-normal 24 --yplus-lgl 1 --order 4
"$PYTHON" "$GEN" -o MESH/FlatPlateModeled.mesh --n-normal 14 --yplus-cell 100 --x-ref 0.97008

# Problem file (writes cf(x) and the profiles at x ~ 0.97)
(cd SETUP && make nssa ${MAKE_OPTS:-})

for case in $CASES; do
   echo "=== ${case}"
   $MPIRUN ./horses3d.nssa "${case}.control" 2>&1 | tee "RESULTS/${case}.log"
   mkdir -p "RESULTS/${case}"
   mv RESULTS/cf_*.dat RESULTS/prof_*.dat "RESULTS/${case}/"
done

"$PYTHON" postprocess.py
