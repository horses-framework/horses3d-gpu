#!/bin/bash
# run.sh <case dir> <control> [timeout seconds]  -> <case dir>/run.log with elapsed-time prefix
S=/tmp/claude-0/s/907195851781/scratchpad
cd "$1" || exit 1
mkdir -p RESULTS; ln -sfn $S/fpv/MESH MESH; ln -sfn $S/fpv/SETUP SETUP
export GFORTRAN_UNBUFFERED_PRECONNECTED=y
timeout --signal=INT ${3:-100000} ${BIN:-$S/bin2/horses3d.nssa} "$2" 2>&1 | python3 -u $S/tools/ts.py > run.log
