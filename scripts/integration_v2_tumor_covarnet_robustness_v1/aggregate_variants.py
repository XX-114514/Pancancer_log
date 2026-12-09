#!/usr/bin/env python
"""Compare CoVarNet fits of alternative malignant-node definitions with the selected K=13 model.
args: variants_dir variant_fits_dir old_export_dir old_pairs_permutation.tsv r4k15_W.tsv out_dir"""
import sys, os, glob, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from covlib import *
VAR, FIT, OLD, OLDP, R4W, OUT = sys.argv[1:7]; os.makedirs(OUT, exist_ok=True)
W0 = read_W(OLD); R4 = pd.read_csv(R4W, sep='\t', index_col=0); tme0 = W0[~is_mal(W0.index)]; cms = list(W0.columns)
ms0 = mal_share(W0); cm_mal = ms0.idxmax()
P0 = pd.read_csv(OLDP, sep='\t'); P0['key'] = P0.malignant_state + '|' + P0.tme_node; P0 = P0.set_index('key')
sig = P0.index[P0.BH_two_sided < 0.05]
def pair_r(freq):
    F = pd.read_csv(freq, sep='\t', index_col=0); major = F.pop('majorCluster')
    C = np.corrcoef(F.to_numpy(float)); C = pd.DataFrame(C, index=F.index, columns=F.index)
    s = C.loc[major.index[major == 'Malignant'], major.index[major != 'Malignant']].stack(); s.index = [a + '|' + b for a, b in s.index]; return s
rows, survey = [], []
for d in sorted(glob.glob(os.path.join(VAR, '*', ''))):
    v = os.path.basename(os.path.dirname(d)); f = os.path.join(FIT, v, 'K13')
    if not os.path.exists(os.path.join(f, 'stats.tsv')): continue
    W = read_W(f); st = pd.read_csv(os.path.join(f, 'stats.tsv'), sep='\t').iloc[0]; tme = W[~is_mal(W.index)]
    c_all = cosine(W0, W).max(1); c_tme = cosine(tme0, tme).max(1)
    r = dict(variant=v, nodes=int(st.nodes), malignant_nodes=int(is_mal(W.index).sum()), cophenetic_K13=float(st.cophenetic), max_mal_share=float(mal_share(W).max()),
             n_mal_dominated=int((mal_share(W) >= 0.5).sum()), mixing=mixing(W))
    r['mal_tme_global_edges'], r['mal_mal_global_edges'], r['global_edges'] = cross_edges(os.path.join(f, 'global_edges.tsv'))
    r['mal_tme_module_edges'], _, r['module_edges'] = cross_edges(os.path.join(f, 'module_edges.tsv'))
    r['base_modules_tme_cos_ge0.9'] = int((c_tme >= .9).sum()); r['base_modules_tme_cos_ge0.8'] = int((c_tme >= .8).sum()); r['min_tme_cos'] = float(c_tme.min()); r['worst_base_module'] = c_tme.idxmin()
    r['cos_base_malignant_module_%s' % cm_mal] = float(c_all[cm_mal])
    r['modules_cos_ge0.9_vs_R4K15'] = int((cosine(tme, R4).max(1) >= 0.9).sum())
    s = pair_r(os.path.join(d, 'frequency.tsv')); sh = [k for k in P0.index if k in s.index]
    r['pairs_shared'] = len(sh); r['pair_r_spearman_vs_base'] = float(pd.Series(P0.pearson_r[sh]).corr(s[sh], method='spearman'))
    ss = [k for k in sig if k in s.index]
    r['base_BH_pairs_shared'] = len(ss); r['base_BH_pairs_same_sign'] = int((np.sign(s[ss]) == np.sign(P0.pearson_r[ss])).sum())
    r['max_pair_r'] = float(s.max()); r['max_pair'] = s.idxmax(); r['pairs_r_gt_0_2'] = int((s > 0.2).sum())
    for cm in cms: r['tmecos_' + cm] = float(c_tme[cm])
    rows.append(r)
    ks = sorted(glob.glob(os.path.join(FIT, v, 'K*', 'stats.tsv')))
    if len(ks) == 19:
        cc = pd.concat([pd.read_csv(k, sep='\t') for k in ks]).sort_values('rank'); sel, cand = paper_rule(cc.cophenetic.to_numpy())
        for _, x in cc.iterrows(): survey.append(dict(variant=v, rank=int(x['rank']), cophenetic=float(x.cophenetic), paper_candidate=int(x['rank']) in cand, selected=int(x['rank']) == sel))
D = pd.DataFrame(rows); D.round(4).to_csv(os.path.join(OUT, 'variant_comparison.tsv'), sep='\t', index=False)
if survey: pd.DataFrame(survey).round(5).to_csv(os.path.join(OUT, 'variant_rank_survey.tsv'), sep='\t', index=False)
summ = {}
b = D[D.variant == 'base24_srcz']
if len(b): summ['base24_reproduction'] = dict(min_tme_cos=float(b.min_tme_cos.iloc[0]), cos_malignant_module=float(b.filter(like='cos_base_malignant').iloc[0, 0]), mal_tme_global_edges=int(b.mal_tme_global_edges.iloc[0]))
L = D[D.variant.str.startswith('lomo_')]
if len(L): summ['leave_one_MP_out'] = dict(n=int(len(L)), base_modules_tme_cos_ge09=dict(min=int(L['base_modules_tme_cos_ge0.9'].min()), median=float(L['base_modules_tme_cos_ge0.9'].median()), max=int(L['base_modules_tme_cos_ge0.9'].max())),
        mal_tme_global_edges=L.mal_tme_global_edges.value_counts().sort_index().to_dict(), max_mal_share=dict(min=float(L.max_mal_share.min()), max=float(L.max_mal_share.max())),
        n_mal_dominated=L.n_mal_dominated.value_counts().sort_index().to_dict(), mixing=dict(min=float(L.mixing.min()), max=float(L.mixing.max())),
        base_BH_pairs_sign_flips=int((L.base_BH_pairs_shared - L.base_BH_pairs_same_sign).sum()))
if survey:
    S = pd.DataFrame(survey); summ['rank_selected'] = {v: (int(g['rank'][g.selected].iloc[0]) if g.selected.any() else None) for v, g in S.groupby('variant')}
json.dump(summ, open(os.path.join(OUT, 'variant_summary.json'), 'w'), indent=1); print(json.dumps(summ, indent=1))
cols = ['variant', 'malignant_nodes', 'cophenetic_K13', 'max_mal_share', 'n_mal_dominated', 'mixing', 'mal_tme_global_edges', 'mal_tme_module_edges', 'base_modules_tme_cos_ge0.9', 'base_modules_tme_cos_ge0.8', 'min_tme_cos', 'worst_base_module', 'modules_cos_ge0.9_vs_R4K15', 'pair_r_spearman_vs_base', 'base_BH_pairs_shared', 'base_BH_pairs_same_sign', 'max_pair_r', 'pairs_r_gt_0_2']
print(D[cols].round(3).to_string(index=False))
