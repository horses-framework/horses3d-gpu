#!/bin/bash
########################################################################
# meshInterpolation: .hsol interpolated to another mesh (Result_interpolation.hsol)
# The result must be identical when run twice with the same number of threads.
# (Points on an interface between source elements may legitimately be interpolated
#  from either neighbour, so different thread counts are not compared.)
########################################################################
set -e
cd "$(dirname "$0")/MappingResult"

rm -f Result_interpolation.hsol Result_interpolation_run1.hsol
OMP_NUM_THREADS=1 ./horsesConverter
[ -s Result_interpolation.hsol ] || { echo "Missing or empty Result_interpolation.hsol"; exit 1; }

rm -f Result_interpolation.hsol
OMP_NUM_THREADS=4 ./horsesConverter
[ -s Result_interpolation.hsol ] || { echo "Missing or empty Result_interpolation.hsol (4 threads)"; exit 1; }
mv Result_interpolation.hsol Result_interpolation_run1.hsol

OMP_NUM_THREADS=4 ./horsesConverter
cmp Result_interpolation.hsol Result_interpolation_run1.hsol || { echo "Result changes between identical runs"; exit 1; }
