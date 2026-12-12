#!/bin/bash
# Relabel rerun (pre-registered 2026-12-12): consensus-label node gating (strict) -> CoVarNet author_zero -> paired/response tests
# -> DIALOGUE centered (prepare, fit k=5, export, tests) -> comparisons with the old-label pilot.
# usage: run_relabel.sh RUN ENVROOT R4_DIR CLINICAL_MANIFEST
set -u; cd "$1"; env=$2; r4=$3; L=$4; P=covarnet_relabel; D=dialogue_relabel; py=$env/scanpy/bin/python; mkdir -p $P $D logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_CACHE_DIR=$1/logs/numba MPLCONFIGDIR=$1/logs/mpl
st() { echo "$1" >> $P/STATUS; }; echo START > $P/STATUS
calls=$P/r4_transfer/node_calls_strict_private.tsv.gz
[[ -s $calls ]] || { st NO_CALLS; exit 1; }
$py scripts/12_pilot_frequency.py v2_candidate/cell_scope_private.tsv.gz $calls $r4/covarnet/node_mapping.tsv $P/frequency > logs/relabel_12_frequency.log 2>&1 || { st FREQ_FAILED; exit 1; }
d=$P/fit_author_zero; mkdir -p $d; cp $P/frequency/frequency_author_zero.tsv $d/frequency.tsv
bash scripts/covarnet_copied/run_ranks.sh $d > logs/relabel_ranks.log 2>&1 || { st RANKS_FAILED; exit 1; }
R=$env/scrna_r/bin/Rscript; F=scripts/covarnet_copied
$R --vanilla $F/export.R $d/rank $d/frequency.tsv $F/frozen_author_CoVarNet_v1.R $d/export > logs/relabel_export.log 2>&1 || { st EXPORT_FAILED; exit 1; }
for k in 4 8; do $R --vanilla $F/export.R $d/rank $d/frequency.tsv $F/frozen_author_CoVarNet_v1.R $d/export_K0$k $k > logs/relabel_export_K0$k.log 2>&1 || st EXPORT_K0${k}_FAILED; done
for e in export export_K04 export_K08; do
  [[ -s $d/$e/H.tsv ]] || continue
  $py scripts/13_pilot_paired_test.py $d/$e/H.tsv $P/frequency/unit_metadata.tsv $d/paired_$e > logs/relabel_paired_$e.log 2>&1 || st PAIRED_${e}_FAILED
  $py scripts/15_pilot_response.py $d/$e/H.tsv $P/frequency/unit_metadata.tsv $L $d/response_$e > logs/relabel_response_$e.log 2>&1 || st RESPONSE_${e}_FAILED
done
for k in 04 08; do $py scripts/18_relabel_compare.py covarnet_pilot/fit_author_zero/export$([[ $k = 08 ]] && echo _K08) $d/export_K$k $d/compare_old_K$k.tsv > logs/relabel_compare_K$k.log 2>&1 || st COMPARE_K${k}_FAILED; done
st COVARNET_DONE
# DIALOGUE (centered only); units = columns of the new CoVarNet H
$py scripts/20_dialogue_prepare.py v2_candidate/cell_scope_private.tsv.gz $calls $d/export/H.tsv v2_candidate $D/input > logs/relabel_20_prepare.log 2>&1 || { st DLG_PREPARE_FAILED; exit 1; }
$py scripts/21_dialogue_readback.py v2_candidate/cell_scope_private.tsv.gz v2_candidate $D/input > logs/relabel_21_readback.log 2>&1
grep -q "READBACK PASS" logs/relabel_21_readback.log || { st DLG_READBACK_FAILED; exit 1; }
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
$env/mofacell_dialogue_r/bin/Rscript --vanilla scripts/22_dialogue_fit.R $D/input centered $D/fit_centered 5 > logs/relabel_22_fit.log 2>&1 || { st DLG_FIT_FAILED; exit 1; }
$env/mofacell_dialogue_r/bin/Rscript --vanilla scripts/23_dialogue_export.R $D/fit_centered/result.rds $D/fit_centered/mcp_genes.tsv >> logs/relabel_22_fit.log 2>&1 || { st DLG_EXPORT_FAILED; exit 1; }
$py scripts/24_dialogue_tests.py $D/input centered $D/fit_centered/mcp_genes.tsv $P/frequency/unit_metadata.tsv $L covarnet_pilot/fit_author_zero/export_K08/H.tsv $D/fit_centered/tests > logs/relabel_24_tests.log 2>&1 || { st DLG_TESTS_FAILED; exit 1; }
mkdir -p $D/vs_old; ln -sfn ../fit_centered $D/vs_old/minus_relabel
$py scripts/25_dialogue_loo_compare.py dialogue_pilot/fit_centered $D/vs_old $D/vs_old/compare > logs/relabel_25_compare.log 2>&1 || st DLG_COMPARE_FAILED
st ALL_DONE
