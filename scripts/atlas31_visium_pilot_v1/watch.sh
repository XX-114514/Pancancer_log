#!/bin/bash
# usage: watch.sh RUN ROOT -- score each successful fit once; at most 3 scorers
O=$1; R=$2; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
s(){ d=$1; n=$(basename $d); $R/miniconda3/envs/scrna_r/bin/Rscript $O/scripts/weights.R $O/$d > $O/logs/score_$n.log 2>&1 && $R/miniconda3/envs/scanpy/bin/python $O/scripts/score.py $R $O $d >> $O/logs/score_$n.log 2>&1; echo $? > $O/logs/score_$n.status; }
while :; do fin=$(grep -cE "QUEUE_FINISHED|STOP" $O/logs/queue.log 2>/dev/null)
 for f in $O/logs/sim_*.status $O/logs/section_*.status; do [ -f "$f" ] && [ "$(cat $f)" = 0 ] || continue; b=$(basename $f .status); case $b in sim_*) d=sim/${b#sim_};; *) d=sections/${b#section_};; esac; n=$(basename $d); [ -f $O/logs/score_$n.status ] || [ -f $O/logs/score_$n.log ] && continue
  while [ $(jobs -rp | wc -l) -ge 3 ]; do sleep 5; done; : > $O/logs/score_$n.log; s $d & done
 [ "${fin:-0}" -gt 0 ] && { wait; echo "$(date -Is) SCORING_FINISHED" >> $O/logs/queue.log; exit; }; sleep 30; done
