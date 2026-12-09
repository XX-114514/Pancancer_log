#!/usr/bin/env python
"""Family-wise (max-statistic) within-source permutation test for malignant-state x TME-node correlations.
The malignant block is permuted jointly across units within source (same null as summarize.py of the 2026-12-07 run).
args: frequency.tsv unit_metadata.tsv out_dir [B]"""
import sys, os, json
import numpy as np, pandas as pd
F = pd.read_csv(sys.argv[1], sep='\t', index_col=0); major = F.pop('majorCluster')
meta = pd.read_csv(sys.argv[2], sep='\t', dtype=str, index_col=0); meta.index = 'unit:' + meta.index; meta = meta.loc[F.columns]
OUT = sys.argv[3]; B = int(sys.argv[4]) if len(sys.argv) > 4 else 5000; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261209)
mal = major.index[major == 'Malignant']; tme = major.index[major != 'Malignant']
X = F.loc[tme].to_numpy(float); M = F.loc[mal].to_numpy(float)
def z(a): a = a - a.mean(1, keepdims=True); return a / np.sqrt((a ** 2).sum(1, keepdims=True))
Xz = z(X); obs = z(M) @ Xz.T
src = meta.source.to_numpy(); groups = [np.flatnonzero(src == s) for s in np.unique(src)]
mx_abs, mx_pos, n02 = np.zeros(B), np.zeros(B), np.zeros(B, int); ge = np.ones_like(obs)
for b in range(B):
    perm = np.arange(M.shape[1])
    for g in groups: perm[g] = rng.permutation(g)
    r = z(M[:, perm]) @ Xz.T
    mx_abs[b] = np.abs(r).max(); mx_pos[b] = r.max(); n02[b] = (r > 0.2).sum(); ge += np.abs(r) >= np.abs(obs)
P = pd.DataFrame(obs, index=mal, columns=tme).stack().rename('pearson_r').reset_index(); P.columns = ['malignant_state', 'tme_node', 'pearson_r']
P['p_perm_two_sided'] = (ge / (B + 1)).ravel()
P['p_maxT_two_sided'] = [(1 + (mx_abs >= abs(v)).sum()) / (B + 1) for v in P.pearson_r]
P.sort_values('pearson_r', ascending=False).round(5).to_csv(os.path.join(OUT, 'malignant_TME_pairs_maxT.tsv'), sep='\t', index=False)
info = dict(pairs=int(len(P)), permutations=B, observed_max_abs_r=float(np.abs(obs).max()), null_max_abs_r_q95=float(np.quantile(mx_abs, .95)), null_max_abs_r_median=float(np.median(mx_abs)),
            pairs_maxT_below_0_05=int((P.p_maxT_two_sided < 0.05).sum()), pairs_maxT_below_0_05_positive=int(((P.p_maxT_two_sided < 0.05) & (P.pearson_r > 0)).sum()),
            observed_pairs_r_gt_0_2=int((obs > 0.2).sum()), null_pairs_r_gt_0_2_mean=float(n02.mean()), null_pairs_r_gt_0_2_q95=float(np.quantile(n02, .95)),
            p_count_r_gt_0_2=float((1 + (n02 >= (obs > 0.2).sum()).sum()) / (B + 1)))
# Westfall-Young min-P (each pair judged on its own permutation distribution, so heavy-tailed rare nodes do not set the bar for all pairs)
B2 = int(sys.argv[5]) if len(sys.argv) > 5 else 50000
R = np.empty((B2, obs.size), dtype=np.float32)
for b in range(B2):
    perm = np.arange(M.shape[1])
    for g in groups: perm[g] = rng.permutation(g)
    R[b] = np.abs(z(M[:, perm]) @ Xz.T).ravel()
o = np.abs(obs).ravel(); c_obs = np.empty(o.size, dtype=np.int64); minc = np.full(B2, B2, dtype=np.int64)
for j in range(o.size):
    col = np.sort(R[:, j]); c_obs[j] = B2 - np.searchsorted(col, o[j], side='left')          # null draws >= observed
    cn = B2 - np.searchsorted(col, R[:, j], side='right')                                     # other draws > this draw (0 for the largest)
    minc = np.minimum(minc, cn)
P['p_perm_two_sided_B%d' % B2] = (1 + c_obs) / (B2 + 1)
P['p_minP_two_sided'] = [(1 + (minc <= c).sum()) / (B2 + 1) for c in c_obs]     # same count scale for observed and null
minp = (1 + minc) / (B2 + 1)
tail_q = np.quantile(R, 0.9999, axis=0); P['null_abs_r_q99_99'] = tail_q
info.update(minP_permutations=B2, pairs_minP_below_0_05=int((P.p_minP_two_sided < 0.05).sum()), pairs_minP_below_0_05_positive=int(((P.p_minP_two_sided < 0.05) & (P.pearson_r > 0)).sum()),
            pairs_minP_below_0_10=int((P.p_minP_two_sided < 0.10).sum()), null_minP_median=float(np.median(minp)))
P.sort_values('pearson_r', ascending=False).round(6).to_csv(os.path.join(OUT, 'malignant_TME_pairs_maxT.tsv'), sep='\t', index=False)
json.dump(info, open(os.path.join(OUT, 'maxT_summary.json'), 'w'), indent=1); print(json.dumps(info, indent=1))
print(P[P.p_minP_two_sided < 0.10].sort_values('p_minP_two_sided').round(5).to_string(index=False))
print(P[P.p_maxT_two_sided < 0.05].sort_values('pearson_r', ascending=False).round(4).to_string(index=False))
