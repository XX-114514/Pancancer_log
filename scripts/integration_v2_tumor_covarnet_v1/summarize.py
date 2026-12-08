#!/usr/bin/env python
"""Summarise a tumour-inclusive CoVarNet export: module content, match to R4/K15, malignant-TME co-variation with
within-source permutation p (the only p interpreted)."""
import sys, os, json
import numpy as np, pandas as pd
exp, freq_path, meta_path, r4_W, out = sys.argv[1:6]
B = 5000; rng = np.random.default_rng(20261207)
W = pd.read_csv(os.path.join(exp, 'W.tsv'), sep='\t', index_col=0)
H = pd.read_csv(os.path.join(exp, 'H.tsv'), sep='\t', index_col=0)
nodes = pd.read_csv(os.path.join(exp, 'module_network_nodes.tsv'), sep='\t')
gedges = pd.read_csv(os.path.join(exp, 'global_edges.tsv'), sep='\t')
medges = pd.read_csv(os.path.join(exp, 'module_edges.tsv'), sep='\t')
F = pd.read_csv(freq_path, sep='\t', index_col=0); major = F.pop('majorCluster'); F = F[H.columns]
meta = pd.read_csv(meta_path, sep='\t', dtype=str, index_col=0)
meta.index = 'unit:' + meta.index; meta = meta.loc[H.columns]
R4 = pd.read_csv(r4_W, sep='\t', index_col=0)
mal = major.index[major == 'Malignant']; tme = major.index[major != 'Malignant']
shared = [n for n in R4.index if n in W.index]
def unit(x): return x / np.sqrt((x ** 2).sum(0)).replace(0, np.nan)
cos = unit(W.loc[shared]).T.dot(unit(R4.loc[shared])).fillna(0)
cmt = H.idxmax(0)
rows = []
for cm in W.columns:
    w = W[cm].sort_values(ascending=False); top15 = w.index[:15]
    net = nodes.subCluster[nodes.cm == cm].tolist()
    u = cmt.index[cmt == cm]; c = meta.cancer[u].value_counts(); s = meta.source[u].value_counts()
    rows.append(dict(cm=cm, top5=';'.join(f'{n}:{w[n]:.3f}' for n in w.index[:5]),
        malignant_weight_share=float(w[mal].sum() / w.sum()), malignant_in_top15=';'.join(n for n in top15 if n in mal),
        network_nodes=len(net), malignant_in_network=';'.join(n for n in net if n in mal),
        module_edges=int((medges.cm == cm).sum()),
        malignant_tme_module_edges=int(((medges.cm == cm) & ((medges.majorCluster1 == 'Malignant') ^ (medges.majorCluster2 == 'Malignant'))).sum()),
        best_R4K15=cos.loc[cm].idxmax(), cosine_R4K15=float(cos.loc[cm].max()),
        units_assigned=int(len(u)), top_cancer=c.index[0] if len(c) else '', top_cancer_share=float(c.iloc[0] / len(u)) if len(u) else np.nan,
        top_source=s.index[0] if len(s) else '', top_source_share=float(s.iloc[0] / len(u)) if len(u) else np.nan))
pd.DataFrame(rows).to_csv(os.path.join(out, 'module_summary.tsv'), sep='\t', index=False)
cos.round(4).to_csv(os.path.join(out, 'cosine_vs_R4K15.tsv'), sep='\t')

# malignant x TME Pearson r with within-source permutation (malignant block permuted jointly across units of a source)
X = F.loc[tme].to_numpy(float); M = F.loc[mal].to_numpy(float)
def z(a): a = a - a.mean(1, keepdims=True); return a / np.sqrt((a ** 2).sum(1, keepdims=True))
Xz = z(X); obs = z(M) @ Xz.T
src = meta.source.to_numpy(); groups = [np.flatnonzero(src == s) for s in np.unique(src)]
ge = np.ones_like(obs); gabs = np.ones_like(obs)
for b in range(B):
    perm = np.arange(M.shape[1])
    for g in groups: perm[g] = rng.permutation(g)
    r = z(M[:, perm]) @ Xz.T
    ge += r >= obs; gabs += np.abs(r) >= np.abs(obs)
P = pd.DataFrame(obs, index=mal, columns=tme).stack().rename('pearson_r').reset_index()
P.columns = ['malignant_state', 'tme_node', 'pearson_r']
P['p_perm_within_source_greater'] = (ge / (B + 1)).ravel(); P['p_perm_within_source_two_sided'] = (gabs / (B + 1)).ravel()
p = P.p_perm_within_source_two_sided.to_numpy(); o = np.argsort(p); q = np.empty_like(p)
q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; P['BH_two_sided'] = np.clip(q, 0, 1)
ek = set(map(frozenset, zip(gedges.subCluster1, gedges.subCluster2)))
P['author_global_edge'] = [frozenset(t) in ek for t in zip(P.malignant_state, P.tme_node)]
mk = set(map(frozenset, zip(medges.subCluster1, medges.subCluster2)))
P['author_module_edge'] = [frozenset(t) in mk for t in zip(P.malignant_state, P.tme_node)]
P.sort_values('pearson_r', ascending=False).to_csv(os.path.join(out, 'malignant_TME_pairs_permutation.tsv'), sep='\t', index=False)
info = dict(units=int(F.shape[1]), nodes=int(F.shape[0]), malignant_nodes=list(mal), rank=int(W.shape[1]), permutations=B,
            sources_singleton=int(sum(len(g) == 1 for g in groups)), sources=len(groups),
            global_edges=int(len(gedges)), global_edges_malignant_tme=int(((gedges.majorCluster1 == 'Malignant') ^ (gedges.majorCluster2 == 'Malignant')).sum()),
            global_edges_malignant_malignant=int(((gedges.majorCluster1 == 'Malignant') & (gedges.majorCluster2 == 'Malignant')).sum()),
            pairs_tested=int(len(P)), pairs_BH05=int((P.BH_two_sided < 0.05).sum()), pairs_BH05_positive=int(((P.BH_two_sided < 0.05) & (P.pearson_r > 0)).sum()))
json.dump(info, open(os.path.join(out, 'summary.json'), 'w'), indent=1); print(json.dumps(info, indent=1))
