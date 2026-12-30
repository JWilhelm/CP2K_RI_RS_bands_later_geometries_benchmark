#!/bin/bash -l
#SBATCH -N 1 --exclusive -t 06:00:00 -p normal --no-requeue -A <project> -o real_%x_%j.out
# LIST=<file with lines crystal/mesh>: PBE, then two geometries with the current CP2K master and with the fix; 2 at a time, 8 ranks x 8 threads
P=<path> cd $P; source environment.sh
export P L=$LD_LIBRARY_PATH OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M OMPI_MCA_coll=^han CP2K_DATA_DIR=$P/runtime_master/data
run() { grep -aq "PROGRAM ENDED AT" $2.out 2>/dev/null && return; LD_LIBRARY_PATH=$P/runtime_$1:$L srun --exact -N 1 -n 8 -c 8 --mem-per-cpu=1800M $P/runtime_$1/cp2k.psmp -i $2.inp -o $2.out > $2.log 2>&1 < /dev/null
  grep -aq "PROGRAM ENDED AT" $2.out && echo "$(date +%T) ENDED $PWD/$2 $(grep -aE '^ CP2K  ' $2.out | awk '{print $NF}')" || echo "$(date +%T) FAILED $PWD/$2"; }
one() { x=${1%:*}; v=${1#*:}; mkdir -p $P/real/$x/$v; cd $P/real/$x/$v; cp $P/inputs_real/$x/* .; run $v pbe; run $v two; }
export -f run one; xargs -P 2 -L 1 bash -c 'one $0' < $LIST; echo ALL_DONE
