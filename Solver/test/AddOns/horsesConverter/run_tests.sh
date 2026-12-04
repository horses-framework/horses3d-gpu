#!/bin/bash
########################################################################
# Tests the horsesConverter addon (run from any directory).
#
#   * HorsesMesh2OF : .hmesh -> OpenFOAM polyMesh        (foamFiles/constant/polyMesh/*)
#   * OF2Horses     : OpenFOAM VTK result -> .hsol       (Result_OF.hsol)
#   * MappingResult : .hsol interpolated to another mesh (Result_interpolation.hsol)
#
# Besides checking that every task finishes and writes its output, it checks
# REPRODUCIBILITY, which is what OpenMP data races break:
#   * HorsesMesh2OF and OF2Horses must give identical files with 1 and 4 threads.
#   * MappingResult must give identical files when run twice with the same number of threads.
#     (Points on an interface between source elements may legitimately be interpolated
#      from either neighbour, so different thread counts are not compared.)
#
# All tests are run even if one fails; the exit code is the number of failed tests.
########################################################################
cd "$(dirname "$0")" || exit 1
FAILED=0

run_test() {   # run_test <name> <function>
    echo "::group::$1"
    if ( set -e; "$2" ); then echo "PASS: $1"; else echo "FAIL: $1"; FAILED=$((FAILED+1)); fi
    echo "::endgroup::"
}

nonempty() { [ -s "$1" ] || { echo "Missing or empty $1"; return 1; }; }

test_mesh2OF() {
    cd HorsesMesh2OF
    rm -rf foamFiles foamFiles_1thread
    OMP_NUM_THREADS=1 ./horsesConverter
    for f in points faces owner neighbour boundary; do nonempty foamFiles/constant/polyMesh/$f; done
    [ -f foamFiles/paraView.foam ] || { echo "Missing paraView.foam"; return 1; }
    mv foamFiles foamFiles_1thread
    OMP_NUM_THREADS=4 ./horsesConverter
    diff -r foamFiles foamFiles_1thread || { echo "polyMesh depends on the number of threads"; return 1; }
}

test_OF2Horses() {
    cd OF2Horses
    rm -f Result_OF.hsol Result_OF_1thread.hsol
    OMP_NUM_THREADS=1 ./horsesConverter
    nonempty Result_OF.hsol
    mv Result_OF.hsol Result_OF_1thread.hsol
    OMP_NUM_THREADS=4 ./horsesConverter
    cmp Result_OF.hsol Result_OF_1thread.hsol || { echo "Result depends on the number of threads"; return 1; }
}

test_interpolation() {
    cd MappingResult
    rm -f Result_interpolation.hsol Result_interpolation_run1.hsol
    OMP_NUM_THREADS=1 ./horsesConverter
    nonempty Result_interpolation.hsol
    rm -f Result_interpolation.hsol
    OMP_NUM_THREADS=4 ./horsesConverter
    nonempty Result_interpolation.hsol
    mv Result_interpolation.hsol Result_interpolation_run1.hsol
    OMP_NUM_THREADS=4 ./horsesConverter
    cmp Result_interpolation.hsol Result_interpolation_run1.hsol || { echo "Result changes between identical runs"; return 1; }
}

run_test "horsesMesh2OF"      test_mesh2OF
run_test "OF2Horses"          test_OF2Horses
run_test "meshInterpolation"  test_interpolation

echo "Failed tests: $FAILED"
exit $FAILED
