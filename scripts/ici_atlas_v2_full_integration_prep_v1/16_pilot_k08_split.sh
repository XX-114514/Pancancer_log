#!/bin/bash
# K=8 split of pilot CM04 (pre-registered 2026-12-11). usage: 16_pilot_k08_split.sh RUN ENVROOT CLINICAL_MANIFEST
set -u; cd "$1"; env=$2; L=$3; d=covarnet_pilot/fit_author_zero; P=$env/scanpy/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
$P scripts/13_pilot_paired_test.py $d/export_K08/H.tsv covarnet_pilot/frequency/unit_metadata.tsv $d/paired_K08 > logs/pilot_paired_author_zero_K08.log 2>&1
$P scripts/15_pilot_response.py $d/export_K08/H.tsv covarnet_pilot/frequency/unit_metadata.tsv $L $d/response_K08 --primary CM08 > logs/pilot_response_author_zero_K08.log 2>&1
$P - > $d/k08_summary.txt 2>&1 <<'PY'
import pandas as pd
from statsmodels.stats.multitest import multipletests
pd.set_option('display.width', 250)
d = 'covarnet_pilot/fit_author_zero'; ch = open(d + '/export_K08/cm04_children.txt').read().split()
R = pd.read_csv(d + '/paired_K08/paired_module_change.tsv', sep='\t'); m = R[R.contrast.eq('main')]
print(m.pivot(index='module', columns='source', values='mean_delta').round(3).join(m.pivot(index='module', columns='source', values='perm_p').round(4), rsuffix='_p').to_string())
j = m[m.source.eq('ALL_equal_weight') & m.module.isin(ch)].copy(); j['q_children'] = multipletests(j.perm_p, method='fdr_bh')[1]
print(j[['module', 'patients', 'mean_delta', 'perm_p', 'q_children']].to_string())
s = R[R.contrast.eq('sens')]; print(s.pivot(index='module', columns='source', values='mean_delta').round(3).join(s.pivot(index='module', columns='source', values='perm_p').round(4), rsuffix='_p').loc[ch].to_string())
print(pd.read_csv(d + '/paired_K08/direction_consistency_main.tsv', sep='\t').to_string())
Q = pd.read_csv(d + '/response_K08/response_tests.tsv', sep='\t')
x = Q[Q.module.isin(ch) & Q.label.eq('resp')]; print(x[['module', 'value', 'source', 'nR', 'nNR', 'diff', 'p']].round(4).to_string())
y = Q[Q.value.eq('delta') & Q.label.eq('resp') & Q.source.eq('ALL_equal_weight')].copy()
y['q_children'] = None; y.loc[y.module.isin(ch), 'q_children'] = multipletests(y[y.module.isin(ch)].p, method='fdr_bh')[1]
print(y[['module', 'diff', 'p', 'bh_q_across_modules', 'q_children']].round(4).to_string())
PY
echo DONE > $d/k08_STATUS
