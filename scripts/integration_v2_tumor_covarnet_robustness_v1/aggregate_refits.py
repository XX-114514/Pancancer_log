#!/usr/bin/env python
"""Summarise node-permutation and masked refits against the selected K=13 model of the 2026-12-07 run.
args: refits_dir old_export_dir r4k15_W.tsv out_dir"""
import sys, os, glob, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from covlib import *
REF, OLD, R4W, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
W0 = read_W(OLD); R4 = pd.read_csv(R4W, sep='\t', index_col=0); cms = list(W0.columns)
obs = dict(max_mal_share=float(mal_share(W0).max()), n_mal_dominated=int((mal_share(W0) >= 0.5).sum()), mixing=mixing(W0))
obs['mal_tme_global_edges'], obs['mal_mal_global_edges'], obs['global_edges'] = cross_edges(os.path.join(OLD, 'global_edges.tsv'))
obs['mal_tme_module_edges'], obs['mal_mal_module_edges'], obs['module_edges'] = cross_edges(os.path.join(OLD, 'module_edges.tsv'))
obs['cophenetic'] = float(pd.read_csv(os.path.join(OLD, 'rank_survey.tsv'), sep='\t').query('rank == 13').cophenetic.iloc[0])
tme0 = W0[~is_mal(W0.index)]
obs['modules_cos_ge0.9_vs_R4K15'] = int((cosine(tme0, R4).max(1) >= 0.9).sum())
summary = {'observed': obs}

def collect(kind):
    rows = []
    for d in sorted(glob.glob(os.path.join(REF, kind, '*'))):
        if not os.path.exists(os.path.join(d, 'stats.tsv')): continue
        W = read_W(d); st = pd.read_csv(os.path.join(d, 'stats.tsv'), sep='\t').iloc[0]
        c = cosine(W0, W); best = c.max(1); match = c.idxmax(1)
        r = dict(tag=os.path.basename(d), rank=int(st['rank']), cophenetic=float(st.cophenetic), RSS=float(st.RSS), units=int(st.units), nodes=int(st.nodes))
        if is_mal(W.index).any():
            r.update(max_mal_share=float(mal_share(W).max()), n_mal_dominated=int((mal_share(W) >= 0.5).sum()), mixing=mixing(W))
        r['mal_tme_global_edges'], r['mal_mal_global_edges'], r['global_edges'] = cross_edges(os.path.join(d, 'global_edges.tsv'))
        r['mal_tme_module_edges'], r['mal_mal_module_edges'], r['module_edges'] = cross_edges(os.path.join(d, 'module_edges.tsv'))
        ov = top_overlap(W0.loc[[n for n in W0.index if n in W.index]], W, match)
        for cm in cms: r['cos_' + cm] = float(best[cm]); r['top15_' + cm] = int(ov[cm])
        tme = W[~is_mal(W.index)]
        r['modules_cos_ge0.9_vs_R4K15'] = int((cosine(tme, R4).max(1) >= 0.9).sum())
        r['R4_modules_recovered_ge0.9'] = int((cosine(R4, tme).max(1) >= 0.9).sum())
        rows.append(r)
    D = pd.DataFrame(rows)
    if len(D): D.round(5).to_csv(os.path.join(OUT, kind + '_refits.tsv'), sep='\t', index=False)
    return D
def pv(null, o, side):
    null = np.asarray(null, float); null = null[np.isfinite(null)]
    return float((1 + ((null >= o).sum() if side == 'ge' else (null <= o).sum())) / (1 + len(null)))
def q(v): v = np.asarray(v, float); return dict(median=float(np.nanmedian(v)), q05=float(np.nanquantile(v, .05)), q95=float(np.nanquantile(v, .95)), min=float(np.nanmin(v)), max=float(np.nanmax(v)))

P = collect('permblock')
if len(P):
    s = {'n': int(len(P))}
    for k, side in [('mixing', 'ge'), ('max_mal_share', 'le'), ('mal_tme_global_edges', 'ge'), ('mal_tme_module_edges', 'ge'), ('cophenetic', 'ge')]:
        s[k] = dict(observed=obs[k], null=q(P[k]), p_perm=pv(P[k], obs[k], side), side='observed >= null' if side == 'ge' else 'observed <= null')
    s['n_mal_dominated_null_counts'] = P.n_mal_dominated.value_counts().sort_index().to_dict()
    s['cosine_to_observed_module'] = {cm: q(P['cos_' + cm]) for cm in cms}
    summary['permblock'] = s
A = collect('permall')
if len(A):
    summary['permall'] = dict(n=int(len(A)), cophenetic=dict(observed=obs['cophenetic'], null=q(A.cophenetic), p_perm=pv(A.cophenetic, obs['cophenetic'], 'ge')),
                              global_edges=dict(observed=obs['global_edges'], null=q(A.global_edges), p_perm=pv(A.global_edges, obs['global_edges'], 'ge')),
                              module_edges=dict(observed=obs['module_edges'], null=q(A.module_edges), p_perm=pv(A.module_edges, obs['module_edges'], 'ge')),
                              best_cosine_to_observed_module={cm: q(A['cos_' + cm]) for cm in cms})
U = collect('unitmask')
rows = []
if len(U):
    for cm in cms:
        v = U['cos_' + cm]; null95 = float(np.nanquantile(A['cos_' + cm], .95)) if len(A) else np.nan
        rows.append(dict(cm=cm, mal_share=float(mal_share(W0)[cm]), unitmask_cos_median=float(v.median()), unitmask_cos_q05=float(v.quantile(.05)), unitmask_cos_min=float(v.min()),
                         unitmask_share_ge0_8=float((v >= .8).mean()), unitmask_top15_median=float(U['top15_' + cm].median()), permall_null_cos_q95=null95,
                         permblock_cos_median=float(P['cos_' + cm].median()) if len(P) else np.nan))
    summary['unitmask'] = dict(n=int(len(U)), mal_tme_global_edges=q(U.mal_tme_global_edges), mal_tme_module_edges=q(U.mal_tme_module_edges), max_mal_share=q(U.max_mal_share), mixing=q(U.mixing),
                               modules_cos_ge09_vs_R4K15=q(U['modules_cos_ge0.9_vs_R4K15']))
N = collect('dropnode')
if len(N):
    cosc = ['cos_' + c for c in cms]; M = N.set_index('tag')[cosc]; M.columns = cms
    per_cm = pd.DataFrame({'dropnode_cos_min': M.min(0), 'dropnode_worst_node': M.idxmin(0), 'dropnode_cos_median': M.median(0), 'dropnode_n_below0_8': (M < .8).sum(0)})
    R = pd.DataFrame(rows).set_index('cm').join(per_cm) if rows else per_cm
    R.round(4).to_csv(os.path.join(OUT, 'module_stability.tsv'), sep='\t')
    pn = pd.DataFrame({'min_cos_over_modules': M.min(1), 'worst_module': M.idxmin(1), 'modules_below0_8': (M < .8).sum(1), 'mal_tme_global_edges': N.set_index('tag').mal_tme_global_edges})
    pn.round(4).to_csv(os.path.join(OUT, 'dropnode_by_node.tsv'), sep='\t')
    summary['dropnode'] = dict(n=int(len(N)), refits_with_any_module_below0_8=int((M.min(1) < .8).sum()), mal_node_drops_with_any_module_below0_8=int((M.min(1)[is_mal(M.index)] < .8).sum()))
elif rows: pd.DataFrame(rows).round(4).to_csv(os.path.join(OUT, 'module_stability.tsv'), sep='\t', index=False)
D = collect('dropmal')
if len(D):
    cosc = ['cos_' + c for c in cms]; keep = ['tag', 'rank', 'cophenetic', 'modules_cos_ge0.9_vs_R4K15', 'R4_modules_recovered_ge0.9'] + cosc
    D[keep].round(4).to_csv(os.path.join(OUT, 'dropmal_tme_only_same_units.tsv'), sep='\t', index=False)
    summary['dropmal'] = D[['tag', 'rank', 'cophenetic', 'modules_cos_ge0.9_vs_R4K15', 'R4_modules_recovered_ge0.9']].to_dict('records')
    summary['observed']['R4_modules_recovered_ge0.9'] = int((cosine(R4, tme0).max(1) >= 0.9).sum())
# malignant x TME co-membership against the block-permutation null (per pair; no multiplicity control possible at this B)
def stack_co(kind):
    out = []
    for d in sorted(glob.glob(os.path.join(REF, kind, '*'))):
        if os.path.exists(os.path.join(d, 'stats.tsv')): out.append(comember(read_W(d)).reindex(index=C0.index, columns=C0.columns).to_numpy())
    return np.array(out)
C0 = comember(W0); NP_, NU_ = stack_co('permblock'), stack_co('unitmask')
if len(NP_):
    T = C0.stack().rename('comembership').reset_index(); T.columns = ['malignant_state', 'tme_node', 'comembership']
    o = C0.to_numpy()
    T['null_mean'] = NP_.mean(0).ravel(); T['null_q95'] = np.quantile(NP_, .95, axis=0).ravel()
    T['p_perm_block'] = ((1 + (NP_ >= o[None] - 1e-9).sum(0)) / (1 + len(NP_))).ravel()
    if len(NU_): T['unitmask_median'] = np.median(NU_, 0).ravel(); T['unitmask_q05'] = np.quantile(NU_, .05, axis=0).ravel(); T['unitmask_share_above_null_q95'] = (NU_ > np.quantile(NP_, .95, axis=0)[None]).mean(0).ravel()
    pre = {('Mal_MP17_InterferonMHCIII', 'CD8T_Tex_LAG3'), ('Mal_MP17_InterferonMHCIII', 'CD4T_Tfh-like_CXCL13'), ('Mal_MP18_InterferonMHCIIII', 'CD8T_Tex_LAG3'), ('Mal_MP18_InterferonMHCIIII', 'CD4T_Tfh-like_CXCL13')}
    for h in ['Mal_MP06_Hypoxia', 'Mal_MP12_EMTI', 'Mal_MP13_EMTII', 'Mal_MP14_EMTIII', 'Mal_MP15_EMTIV']:
        for t in ['Endo_tip_ESM1', 'Str_Pericyte_RGS5', 'Str_CAF-matrix_COL11A1', 'Str_CAF-inflam_CXCL8']: pre.add((h, t))
    T['prespecified_in_plan'] = [(a, b) in pre for a, b in zip(T.malignant_state, T.tme_node)]
    T.sort_values('p_perm_block').round(5).to_csv(os.path.join(OUT, 'comembership_block_permutation.tsv'), sep='\t', index=False)
    summary['comembership'] = dict(pairs=int(len(T)), permutations=int(len(NP_)), pairs_p_le_0_05=int((T.p_perm_block <= .05).sum()), expected_under_null=float(0.05 * len(T)),
                                   pairs_at_floor=int((T.p_perm_block <= 1 / (1 + len(NP_)) + 1e-12).sum()),
                                   prespecified=T[T.prespecified_in_plan].sort_values('p_perm_block').round(4).to_dict('records'))
p = os.path.join(REF, 'plain_K13_baseline_seed')
if os.path.exists(os.path.join(p, 'W.tsv')):
    W = read_W(p); summary['reproduction_same_seed'] = dict(max_abs_diff_W=float(np.abs(W.loc[W0.index].to_numpy() - W0.to_numpy()).max()), min_diag_cosine=float(np.diag(cosine(W0, W)).min()))
json.dump(summary, open(os.path.join(OUT, 'refit_summary.json'), 'w'), indent=1)
print(json.dumps(summary, indent=1))
