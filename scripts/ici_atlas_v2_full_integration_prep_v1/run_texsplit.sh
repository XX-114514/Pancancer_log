#!/bin/bash
# Tex split rerun (pre-registered 2026-12-13): CD8T_Tex_LAG3 split into CD8T_Tex_term / CD8T_Tex_GZMK by the fine T/NK labels.
# Primary: paired change of the two nodes' within-CD8T frequency. Secondary: CoVarNet refit (author_zero) and module tests.
# usage: run_texsplit.sh RUN ENVROOT CLINICAL_MANIFEST
set -u; cd "$1"; env=$2; L=$3; P=covarnet_texsplit; py=$env/scanpy/bin/python; R=$env/scrna_r/bin/Rscript; F=scripts/covarnet_copied
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_CACHE_DIR=$1/logs/numba MPLCONFIGDIR=$1/logs/mpl
st() { echo "$1" >> $P/STATUS; }; echo START > $P/STATUS
$py scripts/12_pilot_frequency.py v2_candidate/cell_scope_private.tsv.gz $P/r4_transfer/node_calls_private.tsv.gz $P/node_mapping_split.tsv $P/frequency > logs/texsplit_12_frequency.log 2>&1 || { st FREQ_FAILED; exit 1; }
# primary: the two Tex nodes' own within-parent frequency, same paired test as the modules
mkdir -p $P/node_tests
$py - "$P" <<'PY' > logs/texsplit_node_rows.log 2>&1 || { st NODE_ROWS_FAILED; exit 1; }
import sys, pandas as pd
P = sys.argv[1]; X = pd.read_csv(f"{P}/frequency/frequency_author_zero.tsv", sep="\t", index_col=0)
X = X.drop(columns=["majorCluster"]).loc[[i for i in ("CD8T_Tex_term", "CD8T_Tex_GZMK") if i in X.index]]
X.to_csv(f"{P}/node_tests/node_rows.tsv", sep="\t"); print(X.shape, list(X.index))
PY
$py scripts/13_pilot_paired_test.py $P/node_tests/node_rows.tsv $P/frequency/unit_metadata.tsv $P/node_tests/paired --raw-rows > logs/texsplit_node_paired.log 2>&1 || st NODE_PAIRED_FAILED
$py scripts/15_pilot_response.py $P/node_tests/node_rows.tsv $P/frequency/unit_metadata.tsv $L $P/node_tests/response --primary CD8T_Tex_term --raw-rows > logs/texsplit_node_response.log 2>&1 || st NODE_RESPONSE_FAILED
st NODE_TESTS_DONE
# secondary: CoVarNet refit on the split node set
d=$P/fit_author_zero; mkdir -p $d; cp $P/frequency/frequency_author_zero.tsv $d/frequency.tsv
bash $F/run_ranks.sh $d > logs/texsplit_ranks.log 2>&1 || { st RANKS_FAILED; exit 1; }
$R --vanilla $F/export.R $d/rank $d/frequency.tsv $F/frozen_author_CoVarNet_v1.R $d/export > logs/texsplit_export.log 2>&1 || { st EXPORT_FAILED; exit 1; }
for k in 4 8; do $R --vanilla $F/export.R $d/rank $d/frequency.tsv $F/frozen_author_CoVarNet_v1.R $d/export_K0$k $k > logs/texsplit_export_K0$k.log 2>&1 || st EXPORT_K0${k}_FAILED; done
for e in export export_K04 export_K08; do
  [[ -s $d/$e/H.tsv ]] || continue
  $py scripts/13_pilot_paired_test.py $d/$e/H.tsv $P/frequency/unit_metadata.tsv $d/paired_$e > logs/texsplit_paired_$e.log 2>&1 || st PAIRED_${e}_FAILED
  $py scripts/15_pilot_response.py $d/$e/H.tsv $P/frequency/unit_metadata.tsv $L $d/response_$e > logs/texsplit_response_$e.log 2>&1 || st RESPONSE_${e}_FAILED
done
for k in 04 08; do $py scripts/18_relabel_compare.py covarnet_relabel/fit_author_zero/export_K$k $d/export_K$k $d/compare_relabel_K$k.tsv > logs/texsplit_compare_K$k.log 2>&1 || st COMPARE_K${k}_FAILED; done
st ALL_DONE
