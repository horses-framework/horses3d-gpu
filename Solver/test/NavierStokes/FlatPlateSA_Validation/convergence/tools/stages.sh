#!/bin/bash
# Chain of restarted runs of the flat plate.
#
# stages.sh <dir> <kind[:MeshName]> <binary> <total timeout s> "<stage> <stage> ..." [extra gen.py key=value ...]
#
#   stage = type:param:nsteps[:N]     (N = polynomial order in x and y, default 4; 1 in z)
#     rk   : single-level FAS = explicit RKOpt + local time stepping, param = CFL
#     fas  : 4-level FAS, RKOpt + LTS smoother, param = CFL
#     jfnk : BDF1, 1 Newton it, matrix-free GMRES + Block-Jacobi, fixed dt = param
#     ser  : as jfnk, with "implicit ser" (param = initial dt)
#     jf   : FAS p-multigrid N -> 0 ($JF_LEVELS levels, default N+1) with the JFNK smoother (one BDF1 Newton
#            step per sweep, Block-Jacobi; coarsest level preconditioner $JF_COARSE_PC, default PETSc);
#            param = initial pseudo dt, adapted per V-cycle as in SER
#   The first stage restarts from RESULTS/start.hsol, whose order is $START_N (default 1); set
#   NORESTART=1 to start the first stage from the uniform flow instead.
#   Extra keywords: $SERARGS_STR (";"-separated key=value, added to every stage) and the trailing
#   arguments (added to every stage as well).
#   Environment: CASE_SETUP (problem-file directory, default fpv/SETUP), CASE_MESH (mesh directory).
S=/tmp/claude-0/s/907195851781/scratchpad
T=$(cd $(dirname $0) && pwd)
dir=$1; mesh=$2; bin=$3; tmax=$4; stages=$5; shift 5; extra=("$@")
cd $dir || exit 1; mkdir -p RESULTS
ln -sfn ${CASE_MESH:-$S/fpv/MESH} MESH; ln -sfn ${CASE_SETUP:-$S/fpv/SETUP} SETUP
export GFORTRAN_UNBUFFERED_PRECONNECTED=y
# private copy of the problem-file library (the solver tree may be rebuilt while runs are going)
[ -d $S/bin2/lib ] && export LD_LIBRARY_PATH=$S/bin2/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
SERARGS=(); [ -n "$SERARGS_STR" ] && IFS=";" read -ra SERARGS <<< "$SERARGS_STR"
t0=$(date +%s); prev=start; prevN=${START_N:-1}; k=0
{
for st in $stages; do
  IFS=: read kind par n N <<< "$st"; N=${N:-4}; k=$((k+1))
  common=("polynomial order i=$N" "polynomial order j=$N" "Output Interval=1")
  case $kind in
    ser|jfnk)
      args=("time integration=implicit" "bdf order=1" 'linear solver="matrix-free gmres"' 'preconditioner="Block-Jacobi"'
            "compute jacobian every=1" "newton max iter=1" "linsolver max iter=300" "print newton info=.TRUE."
            "cfl=DEL" "dcfl=DEL" "dt=$par")
      [ $kind == ser ] && args+=("implicit ser=.TRUE.") ;;
    fas)
      args=("time integration=fas" "multigrid levels=4" "mg sweeps exact=[2,1,1,1]" "mg smoother=RKOpt"
            "mg preconditioner=LTS" "cfl=$par" "dcfl=$par") ;;
    jf)
      L=${JF_LEVELS:-$((N+1))}
      args=("time integration=fas" "multigrid levels=$L" "mg smoother=JFNK" "mg minimum order=0"
            "mg jfnk coarse preconditioner=${JF_COARSE_PC:-PETSc}" "br1 off-diagonal blocks=.true."
            "linsolver max iter=300" "cfl=DEL" "dcfl=DEL" "dt=$par") ;;
    rk)
      args=("time integration=fas" "multigrid levels=1" "mg sweeps exact=[1]" "mg smoother=RKOpt"
            "mg preconditioner=LTS" "cfl=$par" "dcfl=$par" "Output Interval=50") ;;
    *) echo "unknown stage type $kind"; exit 1 ;;
  esac
  rst=()
  if [ $prev == start ] && [ -n "$NORESTART" ]; then
    rst=("restart=.false.")
  else
    rst=("restart=.true." "restart file name=\"RESULTS/$prev.hsol\"")
    [ $prevN != $N ] && rst+=("restart polorder=$prevN" "restart polorder k=1")
  fi
  python3 $T/gen.py s$k.control $mesh "${common[@]}" "${args[@]}" "${rst[@]}" \
          "solution file name=\"RESULTS/s$k.hsol\"" "Number of time steps=$n" "${SERARGS[@]}" "${extra[@]}"
  left=$(( tmax - ($(date +%s) - t0) )); [ $left -le 5 ] && break
  echo "### STAGE $k $kind $par $n N=$N"
  timeout --signal=INT $left $bin s$k.control 2>&1
  [ -f RESULTS/s$k.hsol ] || { echo "### NO SOLUTION FOR STAGE $k"; break; }
  prev=s$k; prevN=$N
done
echo "### ALL STAGES DONE"
} | python3 -u $T/ts.py > run.log
