#!/usr/bin/env bash
# CoVarNet pilot chain on whole-tissue ICI samples: R4 node calls -> frequencies -> nsNMF K2-20 (author rule) -> export -> paired test
# usage: run_pilot.sh RUN ENVROOT R4_DIR
set -uo pipefail
run=$1; env=$2; r4=$3; P=$run/covarnet_pilot
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_CACHE_DIR=$run/logs/numba MPLCONFIGDIR=$run/logs/mpl
cd "$run"
until grep -qE 'model saved|Traceback' logs/10_train.log; do sleep 60; done
grep -q 'model saved' logs/10_train.log || { echo TRAIN_FAILED > $P/STATUS; exit 1; }
[[ -s $P/r4_transfer/node_calls_private.tsv.gz ]] || "$env/scanpy/bin/python" scripts/10_r4_transfer.py predict $P/r4_transfer v2_candidate v2_candidate/cell_scope_private.tsv.gz v2_candidate/scanvi_map/cell_predictions_private.tsv.gz > logs/10_predict.log 2>&1 || { echo PREDICT_FAILED > $P/STATUS; exit 1; }
"$env/scanpy/bin/python" scripts/11_recall_nodes_pool.py $P/r4_transfer/node_calls_private.tsv.gz $P/r4_transfer/node_calls_pool_private.tsv.gz > logs/11_recall.log 2>&1 || { echo RECALL_FAILED > $P/STATUS; exit 1; }
"$env/scanpy/bin/python" scripts/12_pilot_frequency.py v2_candidate/cell_scope_private.tsv.gz $P/r4_transfer/node_calls_pool_private.tsv.gz $r4/covarnet/node_mapping.tsv $P/frequency > logs/12_frequency.log 2>&1 || { echo FREQ_FAILED > $P/STATUS; exit 1; }
echo FREQ_DONE > $P/STATUS
for design in author_zero clr_shift; do
  d=$P/fit_$design; rm -rf $d/rank $d/rank_logs $d/export $d/paired; mkdir -p $d; cp $P/frequency/frequency_$design.tsv $d/frequency.tsv
  bash scripts/covarnet_copied/run_ranks.sh $d > logs/pilot_ranks_$design.log 2>&1
  "$env/scrna_r/bin/Rscript" --vanilla scripts/covarnet_copied/export.R $d/rank $d/frequency.tsv scripts/covarnet_copied/frozen_author_CoVarNet_v1.R $d/export > logs/pilot_export_$design.log 2>&1
  "$env/scanpy/bin/python" scripts/13_pilot_paired_test.py $d/export/H.tsv $P/frequency/unit_metadata.tsv $d/paired > logs/pilot_paired_$design.log 2>&1
done
echo "DONE $(ls $P/fit_*/export/H.tsv 2>/dev/null | wc -l) exports" > $P/STATUS
