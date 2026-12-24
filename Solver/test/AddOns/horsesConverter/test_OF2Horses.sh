#!/bin/bash
########################################################################
# OF2Horses: OpenFOAM VTK result -> .hsol (Result_OF.hsol)
# The solution must be identical with 1 and 4 OpenMP threads.
########################################################################
set -e
cd "$(dirname "$0")/OF2Horses"

rm -f Result_OF.hsol Result_OF_1thread.hsol
OMP_NUM_THREADS=1 ./horsesConverter
[ -s Result_OF.hsol ] || { echo "Missing or empty Result_OF.hsol"; exit 1; }
mv Result_OF.hsol Result_OF_1thread.hsol

OMP_NUM_THREADS=4 ./horsesConverter
cmp Result_OF.hsol Result_OF_1thread.hsol || { echo "Result depends on the number of threads"; exit 1; }
