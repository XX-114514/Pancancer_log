#!/bin/bash
# usage: run.sh RUN PY  -- A2 section 10 order: references, null simulations, then positive simulations and sections; 2 GPU slots, 6 h limit, no automatic retry
O=$1; PY=$2; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
one(){ n=$(echo "$*" | tr ' ' '_'); case $1 in reference) d=reference/$2_$3;; sim) d=sim/$2;; section) d=sections/$2_$3;; esac
 [ -f $O/$d/complete.json ] && exit 0; [ -f $O/logs/$n.status ] && exit 0
 echo "$(date -Is) START $n" >> $O/logs/queue.log; timeout 21600 $PY $O/scripts/fit.py $O "$@" > $O/logs/$n.log 2>&1; r=$?; echo $r > $O/logs/$n.status; echo "$(date -Is) END $n rc=$r" >> $O/logs/queue.log; exit 0; }
export -f one; export O PY
stage(){ xargs -P 2 -L 1 bash -c 'one "$@"' _; }
for p in 1 2 3 4; do echo reference P$p fine; echo reference P$p mid; done | stage
n=$(ls $O/reference/P?_{fine,mid}/complete.json 2>/dev/null | wc -l); [ $n -eq 8 ] || { echo "$(date -Is) STOP references $n/8" >> $O/logs/queue.log; exit 1; }
for p in 1 2 3 4; do echo sim P${p}_fine_null; echo sim P${p}_mid_null; done | stage
{ for g in GSM6177599 GSM6177614 GSM6177618 GSM6177612 GSM5924030 GSM9622953 GSM9087747 GSM8440295; do echo section $g fine; echo section $g mid; done; for c in $(seq -w 1 13); do echo sim P1_fine_CM$c; done; } | stage
echo "$(date -Is) QUEUE_FINISHED" >> $O/logs/queue.log
