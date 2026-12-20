#!/bin/bash
set -eu
umask 077
export NUMBA_NUM_THREADS=2 NUMEXPR_NUM_THREADS=1
run(){
 local tag=$1 dep=$2 cpu=$3 mem=$4 cmd=$5
 shift 5
 local id
 id=$(sbatch --parsable -J "$tag" -c "$cpu" --mem="${mem}G" -t 08:00:00 -o "$tag-%j.log" --dependency="afterok:$dep" --kill-on-invalid-dep=yes "$@" --wrap="$cmd")
 echo "$tag $id" >> jobs.txt
 echo "$id"
}
for b in "$@"; do
 f=$(run "fit$b" "$DEP" 3 18 "$P -Bu fit.py $b")
 m=$(run "mnn$b" "$f" 2 12 "$A/integration_env_r_v2/Rscript $L/mnn.R $PWD/$b")
 v=$(run "vi$b" "$f" 4 20 "$A/integration_env_py_v2/run deep -u deep.py $b" --gres=gpu:1)
 run "grid$b" "$m:$v" 3 16 "$P -Bu grid.py $b"
done
