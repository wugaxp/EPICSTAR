#!/usr/bin/env bash
set -uo pipefail
dir="$1"
gpu="$2"
cd "$dir"
echo "START $(date -Is) dir=$dir gpu=$gpu"
export CUDA_VISIBLE_DEVICES="$gpu"
export OMP_NUM_THREADS=24
export OMP_PROC_BIND=false
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/wug/libxc-nvhpc/lib:/opt/intel/oneapi/mkl/latest/lib:${LD_LIBRARY_PATH:-}
mkdir -p rank0
/usr/bin/time -f 'WALL=%e' mpirun --oversubscribe -np 1 --bind-to none \
  /home/wug/QE-dm/bin/pw.x -in pw.in > pw.out 2> pw.err
rc=$?
if [ $rc -eq 0 ] && grep -q 'JOB DONE' pw.out; then
  echo "DONE $(date -Is) dir=$dir rc=$rc"
  touch RELAX_DONE
else
  echo "FAILED $(date -Is) dir=$dir rc=$rc"
  touch RELAX_FAILED
fi
exit $rc
