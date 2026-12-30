#!/bin/bash
#
# Runs all the control files of the current directory, one after another, also when one of
# them fails (but not after a time-out). The exit code is 0 only if all of them passed.
#
# Usage, from the directory of the test:
#    ../../run_all_controls.sh <command>     (e.g. mpiexec -n 4 ./horses3d.ns)
#
TIME_LIMIT=${TIME_LIMIT:-300}   # seconds for each control file

shopt -s nullglob
controls=(*.control)
failed=()

if [ ${#controls[@]} -eq 0 ]; then
   echo "There are no control files in $PWD"
   exit 1
fi

for control in "${controls[@]}"; do
   echo "=== $control"
   timeout --foreground "$TIME_LIMIT" "$@" "$control"
   code=$?
   [ $code -eq 0 ] || failed+=("$control (exit code $code)")
   if [ $code -eq 124 ]; then
      failed+=("time limit of $TIME_LIMIT s reached, the next ones would probably hang too: not run")
      break
   fi
done

echo
if [ ${#failed[@]} -ne 0 ]; then
   printf 'FAILED: %s\n' "${failed[@]}"
   exit 1
fi
echo "All the control files passed (${#controls[@]})"
