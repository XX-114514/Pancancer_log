#!/usr/bin/env python
"""Robustness of malignant x TME pair correlations: leave-one-source-out, leave-one-cancer-out, malignant-cell floor."""
import sys, os
import numpy as np, pandas as pd
freq_path, meta_path, pairs_path, out = sys.argv[1:5]
F = pd.read_csv(freq_path, sep='\t', index_col=0); F.pop('majorCluster')
meta = pd.read_csv(meta_path, sep='\t', dtype=str, index_col=0); meta.index = 'unit:' + meta.index; meta = meta.loc[F.columns]
nmal = meta.malignant_cells.astype(int).to_numpy()
P = pd.read_csv(pairs_path, sep='\t'); P = P[P.BH_two_sided < 0.05].copy()
def r(a, b, m): return np.corrcoef(a[m], b[m])[0, 1] if m.sum() > 2 and a[m].std() > 0 and b[m].std() > 0 else np.nan
rows = []
for _, p in P.iterrows():
    a, b = F.loc[p.malignant_state].to_numpy(float), F.loc[p.tme_node].to_numpy(float)
    d = dict(malignant_state=p.malignant_state, tme_node=p.tme_node, pearson_r=p.pearson_r, p_perm=p.p_perm_within_source_two_sided, BH=p.BH_two_sided)
    for key, col in [('source', meta.source.to_numpy()), ('cancer', meta.cancer.to_numpy())]:
        v = np.array([r(a, b, col != g) for g in np.unique(col)])
        d[f'LO_{key}_min'] = np.nanmin(v); d[f'LO_{key}_max'] = np.nanmax(v); d[f'LO_{key}_same_sign'] = bool((np.sign(v) == np.sign(p.pearson_r)).all())
        w = np.array([r(a, b, col == g) for g in np.unique(col) if (col == g).sum() >= 10])
        w = w[np.isfinite(w)]
        d[f'within_{key}_n_ge10'] = len(w); d[f'within_{key}_same_sign_share'] = float((np.sign(w) == np.sign(p.pearson_r)).mean()) if len(w) else np.nan
        d[f'within_{key}_median_r'] = float(np.median(w)) if len(w) else np.nan
    for t in (100, 200, 500): d[f'r_malignant_ge{t}'] = r(a, b, nmal >= t); d[f'n_ge{t}'] = int((nmal >= t).sum())
    rows.append(d)
R = pd.DataFrame(rows).sort_values('pearson_r', ascending=False)
R.to_csv(os.path.join(out, 'malignant_TME_pairs_robustness.tsv'), sep='\t', index=False)
ok = R.LO_source_same_sign & R.LO_cancer_same_sign & (np.sign(R.r_malignant_ge200) == np.sign(R.pearson_r))
print('pairs BH<0.05:', len(R), '| sign stable under all LOSO/LOCO and >=200 floor:', int(ok.sum()))
print(R.loc[R.pearson_r > 0, ['malignant_state', 'tme_node', 'pearson_r', 'p_perm', 'LO_source_min', 'LO_cancer_min', 'within_source_same_sign_share', 'within_source_median_r', 'r_malignant_ge200']].round(3).to_string(index=False))
