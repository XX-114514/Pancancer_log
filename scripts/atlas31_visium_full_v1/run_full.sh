#!/bin/bash
# usage: run_full.sh RUN ROOT A3_RUN A2_RUN SLOTS -- waits for A3, applies the gate, then fits references P5-P7 and 57 sections; 6 h limit, no automatic retry
O=$1; R=$2; A3=$3; A2=$4; N=$5; PY=$R/miniconda3/envs/scvi/bin/python; L=$O/logs/queue.log
export O R PY L OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
grep -q '"PASS"' $O/inputs/complete.json || { echo "$(date -Is) STOP inputs" >> $L; exit 1; }
until grep -qE 'QUEUE_FINISHED|STOP' $A3/logs/queue.log; do sleep 60; done
$R/miniconda3/envs/scanpy/bin/python $O/scripts/gate.py $A3 $A2 $O/logs/gate.json > $O/logs/gate.log 2>&1 || { echo "$(date -Is) STOP gate" >> $L; exit 1; }
echo "$(date -Is) GATE_PASS" >> $L
one(){ n=$(echo "$*" | tr ' ' '_'); echo "$(date -Is) START $n" >> $L; timeout 21600 $PY $O/scripts/fit.py $O "$@" > $O/logs/$n.log 2>&1; r=$?; echo "$(date -Is) END $n rc=$r" >> $L
 [ $1 = section ] && [ $r -eq 0 ] && bash $O/scripts/score.sh $O/sections/$2_$3 $O/scores; exit 0; }
export -f one
for p in 1 2 3 4; do [ -e $O/reference/P${p}_fine ] || ln -s $A3/reference/P${p}_fine $O/reference/P${p}_fine; done
printf 'reference P5 fine\nreference P6 fine\nreference P7 fineU\n' | xargs -P $N -L 1 bash -c 'one "$@"' _
[ $(ls $O/reference/{P5_fine,P6_fine,P7_fineU}/complete.json | wc -l) -eq 3 ] || { echo "$(date -Is) STOP references" >> $L; exit 1; }
xargs -P $N -L 1 bash -c 'one "$@"' _ < $O/inputs/queue.txt
echo "$(date -Is) QUEUE_FINISHED" >> $L
