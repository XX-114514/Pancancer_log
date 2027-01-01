#!/bin/bash
# usage: run.sh RUN ROOT -- 4 fine references, 8 sections, author scores; 2 GPU slots, 6 h limit per fit, no automatic retry
O=$1; R=$2; PY=$R/miniconda3/envs/scvi/bin/python; export O R PY OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
L=$O/logs/queue.log; export L
one(){ n=$(echo "$*" | tr ' ' '_'); echo "$(date -Is) START $n" >> $L; timeout 21600 $PY $O/scripts/fit.py $O "$@" > $O/logs/$n.log 2>&1; r=$?; echo "$(date -Is) END $n rc=$r" >> $L
 [ $1 = section ] && [ $r -eq 0 ] && bash $O/scripts/score.sh $O/sections/$2_$3 $O/scores; exit 0; }
export -f one
for p in 1 2 3 4; do echo reference P$p fine; done | xargs -P 2 -L 1 bash -c 'one "$@"' _
[ $(ls $O/reference/P?_fine/complete.json | wc -l) -eq 4 ] || { echo "$(date -Is) STOP references" >> $L; exit 1; }
for g in GSM6177599 GSM6177614 GSM6177618 GSM6177612 GSM5924030 GSM9622953 GSM9087747 GSM8440295; do echo section $g fine; done | xargs -P 2 -L 1 bash -c 'one "$@"' _
echo "$(date -Is) QUEUE_FINISHED" >> $L
