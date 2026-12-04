#!/bin/bash
########################################################################
# horsesMesh2OF: .hmesh -> OpenFOAM polyMesh (foamFiles/constant/polyMesh/*)
# The polyMesh must be identical with 1 and 4 OpenMP threads.
########################################################################
set -e
cd "$(dirname "$0")/HorsesMesh2OF"

rm -rf foamFiles foamFiles_1thread
OMP_NUM_THREADS=1 ./horsesConverter
for f in points faces owner neighbour boundary; do
    [ -s foamFiles/constant/polyMesh/$f ] || { echo "Missing or empty polyMesh/$f"; exit 1; }
done
[ -f foamFiles/paraView.foam ] || { echo "Missing paraView.foam"; exit 1; }
mv foamFiles foamFiles_1thread

OMP_NUM_THREADS=4 ./horsesConverter
diff -r foamFiles foamFiles_1thread || { echo "polyMesh depends on the number of threads"; exit 1; }
