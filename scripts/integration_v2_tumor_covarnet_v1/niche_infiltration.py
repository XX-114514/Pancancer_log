#!/usr/bin/env python
"""Test: is the vascular niche (RGS5 pericyte / ESM1 tip EC / FOLR2 Mac) associated
with lower immune infiltration?  Same framework applied to every module of the
Gavish-v2 K13 solution (TME nodes only).  Inference = within-source permutation
p + exhaustive matched node-set null.  Model SE / Wald z are never used."""
import sys, json, itertools
import numpy as np, pandas as pd

r4dir, v2dir, out = sys.argv[1:4]
NPERM = 5000
rng = np.random.default_rng(20261208)

F = pd.read_csv(f'{r4dir}/frequency_author_zero.tsv', sep='\t', index_col=0)
major = F.pop('majorCluster')
F.columns = [c.replace('unit:', '') for c in F.columns]
X = F.T.astype(float); X.index = X.index.astype(str)
A = pd.read_csv(f'{r4dir}/unit_audit.tsv', sep='\t', dtype={'unit_id': str}).set_index('unit_id')
A = A.loc[X.index]
T = pd.read_csv(f'{v2dir}/unit_metadata.tsv', sep='\t', index_col=0)
T.index = T.index.astype(str)
mal = T['malignant_cells'].reindex(X.index).fillna(0)
tumor = X.index.isin(T.index)

classes = sorted(major.unique())
R = A[[f'R4_{c}' for c in classes]].copy(); R.columns = classes
print('classes', classes, 'units', X.shape, 'tumour units', int(tumor.sum()))
lymph = [c for c in classes if c in ('B', 'CD4T', 'CD8T', 'ILC', 'Plasma')]
immune = lymph + ['Myeloid']
tme = R.sum(1)
asr = lambda p: np.arcsin(np.sqrt(p.clip(0, 1)))
M = pd.DataFrame({
    'lymph_in_TME': asr(R[lymph].sum(1) / tme),
    'T_in_TME': asr(R[['CD4T', 'CD8T']].sum(1) / tme),
    'CD8T_in_TME': asr(R['CD8T'] / tme),
    'T_in_immune': asr(R[['CD4T', 'CD8T']].sum(1) / R[immune].sum(1)),
    'lymph_vs_myeloid': asr(R[lymph].sum(1) / R[immune].sum(1)),
    'T_vs_vascular': asr(R[['CD4T', 'CD8T']].sum(1) / (R[['CD4T', 'CD8T', 'Endothelial', 'Stromal']].sum(1))),
    'lymph_in_allcells': asr(R[lymph].sum(1) / (tme + mal)),
})
M.loc[~tumor, 'lymph_in_allcells'] = np.nan

mm = (X - X.min()) / (X.max() - X.min())

# module node sets from v2 W (TME nodes only, weight share >= 0.07)
W = pd.read_csv(f'{v2dir}/export/W.tsv', sep='\t', index_col=0)
Wn = W / W.sum(0)
sets = {}
for i, c in enumerate(W.columns):
    s = Wn[c][[n for n in W.index if not n.startswith('Mal_')]]
    nodes = list(s[s >= 0.07].index)
    if nodes:
        sets[f'CM{i+1:02d}'] = nodes
triad = ['Str_Pericyte_RGS5', 'Endo_tip_ESM1', 'Mye_Mac_FOLR2']
sets = {'VASC_triad': triad, **{f'node:{n}': [n] for n in triad}, **sets}
json.dump(sets, open(f'{out}/score_node_sets.json', 'w'), indent=1)

def score(nodes):
    s = mm[nodes].mean(1)
    ok = np.ones(len(X), bool)
    for p in set(major[nodes]):
        ok &= (R[p] >= 20).values
    return s, ok

src = A['source'].values; can = A['cancer'].values

def pear(a, b):
    a = a - a.mean(); b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else np.nan

def test(s, y, g, c):
    r = pear(s, y)
    # within-source permutation
    idx = np.arange(len(s)); groups = [idx[g == u] for u in np.unique(g)]
    null = np.empty(NPERM)
    for k in range(NPERM):
        p = idx.copy()
        for gi in groups:
            p[gi] = rng.permutation(gi)
        null[k] = pear(s[p], y)
    pperm = (1 + (np.abs(null) >= abs(r)).sum()) / (NPERM + 1)
    d = pd.DataFrame({'s': s, 'y': y, 'g': g})
    dc = d[['s', 'y']] - d.groupby('g')[['s', 'y']].transform('mean')
    rc = pear(dc.s.values, dc.y.values)
    loso = [pear(s[g != u], y[g != u]) for u in np.unique(g)]
    loco = [pear(s[c != u], y[c != u]) for u in np.unique(c)]
    ws = [pear(s[g == u], y[g == u]) for u in np.unique(g) if (g == u).sum() >= 10]
    ws = [w for w in ws if np.isfinite(w)]
    return dict(n=len(s), n_sources=len(groups), r=r, perm_p=pperm, r_source_centred=rc,
                loso_min=min(loso), loso_max=max(loso), loco_min=min(loco), loco_max=max(loco),
                n_sources_ge10=len(ws), same_sign_share=float(np.mean(np.sign(ws) == np.sign(r))) if ws else np.nan,
                median_within_source_r=float(np.median(ws)) if ws else np.nan)

rows = []
for design, base in (('tumor_units', tumor), ('all_R4_units', np.ones(len(X), bool))):
    for name, nodes in sets.items():
        s, ok = score(nodes)
        for flt, keep0 in (('parents_ge20', base & ok), ('all', base)):
            for m in M.columns:
                keep = keep0 & M[m].notna().values & np.isfinite(M[m].values)
                if keep.sum() < 50: continue
                res = test(s.values[keep], M[m].values[keep], src[keep], can[keep])
                rows.append(dict(design=design, score=name, unit_filter=flt, metric=m, **res))
        print(design, name, flush=True)
D = pd.DataFrame(rows)
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return q.clip(0, 1)
D['perm_bh'] = D.groupby(['design', 'unit_filter'])['perm_p'].transform(bh)
D.to_csv(f'{out}/score_vs_infiltration.tsv', sep='\t', index=False)

# matched node-set null: every (stromal, endothelial, myeloid) triad
by = {p: list(major.index[major == p]) for p in classes}
nul = []
for st, en, my in itertools.product(by['Stromal'], by['Endothelial'], by['Myeloid']):
    s, ok = score([st, en, my])
    for design, base in (('tumor_units', tumor), ('all_R4_units', np.ones(len(X), bool))):
        keep = base & ok
        for m in M.columns:
            k = keep & M[m].notna().values
            nul.append(dict(design=design, stromal=st, endo=en, myeloid=my, metric=m, r=pear(s.values[k], M[m].values[k])))
N = pd.DataFrame(nul); N.to_csv(f'{out}/triad_null_all_combinations.tsv', sep='\t', index=False)
obs = N[(N.stromal == triad[0]) & (N.endo == triad[1]) & (N.myeloid == triad[2])].set_index(['design', 'metric']).r
summ = []
for (d, m), g in N.groupby(['design', 'metric']):
    o = obs[(d, m)]
    summ.append(dict(design=d, metric=m, observed_r=o, n_triads=len(g), null_median=g.r.median(),
                     rank_from_most_negative=int((g.r < o).sum()) + 1,
                     null_p_lower=float((g.r <= o).mean()), null_p_two_sided=float((g.r.abs() >= abs(o)).mean())))
pd.DataFrame(summ).to_csv(f'{out}/triad_null_summary.tsv', sep='\t', index=False)

# vascular score vs every non-member TME node (within-parent state shares)
rows = []
s, ok = score(triad)
for design, base in (('tumor_units', tumor), ('all_R4_units', np.ones(len(X), bool))):
    for n in X.columns:
        if n in triad: continue
        keep = base & ok & (R[major[n]] >= 20).values
        if keep.sum() < 50: continue
        rows.append(dict(design=design, node=n, parent=major[n], **test(s.values[keep], mm[n].values[keep], src[keep], can[keep])))
    print('nodes', design, flush=True)
E = pd.DataFrame(rows); E['perm_bh'] = E.groupby('design')['perm_p'].transform(bh)
E.to_csv(f'{out}/vascular_score_vs_nodes.tsv', sep='\t', index=False)

# vascular score vs other module scores
rows = []
for design, base in (('tumor_units', tumor), ('all_R4_units', np.ones(len(X), bool))):
    for name, nodes in sets.items():
        if not name.startswith('CM') or set(nodes) & set(triad): continue
        s2, ok2 = score(nodes); keep = base & ok & ok2
        if keep.sum() < 50: continue
        rows.append(dict(design=design, module=name, nodes=';'.join(nodes), **test(s.values[keep], s2.values[keep], src[keep], can[keep])))
pd.DataFrame(rows).to_csv(f'{out}/vascular_score_vs_module_scores.tsv', sep='\t', index=False)
print('done')
