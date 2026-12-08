#!/usr/bin/env python
"""Phase 2 tests under PLAN_v1 (frozen 2026-12-08T07:41:05Z).
usage: p2_test.py <prep_dir> <outdir> gate|synth|real
gate  : eligibility counts only (no effect statistic is computed)
synth : planted / null check on real coordinates with shuffled T-cell states
real  : S1-S3 and the declared exploratory read-outs"""
import sys, os, glob, json, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import norm, rankdata

PREP, OUT, MODE = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
SEED, B, NPAIR, BLOCK, MIN_ANCH, MIN_STATE, MIN_PAT = 20261208, 1000, 200, 200.0, 30, 20, 10
GENES = pd.Index(open(f'{PREP}/genes.txt').read().split())
QC = pd.read_csv(f'{PREP}/prep_qc.tsv', sep='\t')
QC = QC[QC.n_Myeloid.notna()] if 'skipped_missing' not in QC else QC[QC.skipped_missing.isna()]
GATE1 = QC[(QC.det_Myeloid_CD68orCD163 >= 0.30) & (QC.det_T_NK_CD3E >= 0.30)].patient.tolist()


def load(pid):
    z = np.load(f'{PREP}/{pid}_cells.npz', allow_pickle=True); MM = sp.load_npz(f'{PREP}/{pid}_myeloid.npz').tocsc()
    g = {n: z['t_counts'][:, i].astype(int) for i, n in enumerate(z['t_genes'])}
    d = dict(pid=pid, mxy=z['mye_xy'].astype(float), mtot=z['mye_tot'].astype(float), MM=MM, txy=z['t_xy'].astype(float), ttot=z['t_tot'].astype(float),
             typed=z['t_is_typed'], author=z['t_is_author'], g=g, present=z['genes_present'])
    return d


def states(d, tsel, tex_min=2):
    g = d['g']
    cd8 = tsel & ((g['CD8A'] + g['CD8B']) >= 1) & (g['CD4'] == 0)
    cd4 = tsel & (g['CD4'] >= 1) & (g['CD8A'] == 0) & (g['CD8B'] == 0)
    ninh = (g['HAVCR2'] > 0).astype(int) + (g['ENTPD1'] > 0) + (g['LAG3'] > 0) + (g['TOX'] > 0)
    tex = cd8 & (ninh >= tex_min)
    aux = (g['IL2RA'] > 0).astype(int) + (g['CTLA4'] > 0) + (g['TNFRSF4'] > 0) + (g['TNFRSF18'] > 0) + (g['CCR8'] > 0)
    treg = cd4 & (g['FOXP3'] > 0) & (aux >= 1)
    ctrl = cd8 & (g['GZMK'] > 0) & ~(ninh >= 2)
    return cd8, cd4, tex, treg, ctrl


def col(d, name):
    return np.asarray(d['MM'][:, GENES.get_loc(name)].todense()).ravel().astype(int)


def neigh(axy, nxy, state, radius):
    """per anchor: number of neighbours and number of neighbours in the state"""
    if len(nxy) == 0: return np.zeros(len(axy)), np.zeros(len(axy))
    m = cKDTree(axy).sparse_distance_matrix(cKDTree(nxy), radius, output_type='coo_matrix')
    n = np.bincount(m.row, minlength=len(axy)).astype(float)
    k = np.bincount(m.row, weights=state[m.col].astype(float), minlength=len(axy))
    return n, k


def strata_of(xy, tot):
    b = (np.floor(xy[:, 0] / BLOCK).astype(np.int64) * 100003 + np.floor(xy[:, 1] / BLOCK).astype(np.int64))
    _, bi = np.unique(b, return_inverse=True)
    med = pd.Series(tot).groupby(bi).transform('median').values
    return bi * 2 + (tot > med)


def contrast(frac, status, strata, rng=None, nperm=0):
    """observed pos-minus-neg mean, exact expectation under within-stratum shuffling, optional permutations"""
    pos, neg = status == 1, status == 0
    npos, nneg = pos.sum(), neg.sum()
    if npos < MIN_ANCH or nneg < MIN_ANCH: return None
    obs = frac[pos].mean() - frac[neg].mean()
    ns = strata.max() + 1
    sm = np.bincount(strata, weights=frac, minlength=ns) / np.maximum(np.bincount(strata, minlength=ns), 1)
    exp = (np.bincount(strata[pos], minlength=ns) * sm).sum() / npos - (np.bincount(strata[neg], minlength=ns) * sm).sum() / nneg
    perm = None
    if nperm:
        idx0 = np.argsort(strata, kind='stable'); st0 = status[idx0]; perm = np.empty(nperm)
        for b in range(nperm):
            order = np.lexsort((rng.random(len(strata)), strata)); ps = np.empty_like(status); ps[order] = st0
            perm[b] = frac[ps == 1].mean() - frac[ps == 0].mean()
    return obs, exp, perm, int(npos), int(nneg)


def status_from(sumcount, pos_min=2):
    return np.where(sumcount >= pos_min, 1, np.where(sumcount == 0, 0, -1))


def prepare_edge(d, nb, state, radius):
    n, k = neigh(d['mxy'], d['txy'][nb], state[nb], radius)
    has = n >= 1
    frac = k[has] / n[has]
    return has, frac, strata_of(d['mxy'][has], d['mtot'][has])


def run_edge(D, which, radius=30.0, pos_min=2, tex_min=2, tsel_key='typed', state_override=None, tag='', pairs=None, nperm=B, seed=SEED):
    """which: 'tex' (CD8 neighbours, Tex proxy), 'treg' (CD4 neighbours, Treg proxy), 'ctrl' (CD8 neighbours, GZMK control)"""
    rng = np.random.default_rng(seed); rows = []; perms = []; null = []
    for d in D:
        cd8, cd4, tex, treg, ctrl = states(d, d[tsel_key], tex_min)
        nb, state = {'tex': (cd8, tex), 'treg': (cd4, treg), 'ctrl': (cd8, ctrl)}[which]
        if state_override is not None: state = state_override[d['pid']]
        rec = {'patient': d['pid'], 'n_neighbour_cells': int(nb.sum()), 'n_state_cells': int((state & nb).sum())}
        if (state & nb).sum() < MIN_STATE or nb.sum() == 0: rec['status'] = 'too_few_state_cells'; rows.append(rec); continue
        has, frac, strata = prepare_edge(d, nb, state, radius)
        s = status_from(col(d, 'CXCL9') + col(d, 'CXCL10'), pos_min)[has]
        rec.update(n_pos_anchor=int((s == 1).sum()), n_neg_anchor=int((s == 0).sum()))
        if MODE == 'gate':
            rec['status'] = 'eligible' if min(rec['n_pos_anchor'], rec['n_neg_anchor']) >= MIN_ANCH else 'too_few_anchors'; rows.append(rec); continue
        c = contrast(frac, s, strata, rng, nperm)
        if c is None: rec['status'] = 'too_few_anchors'; rows.append(rec); continue
        obs, exp, perm, npos, nneg = c
        rec.update(status='eligible', frac_pos=float(frac[s == 1].mean()), frac_neg=float(frac[s == 0].mean()), observed_diff_pp=100 * obs, expected_diff_pp=100 * exp, effect_pp=100 * (obs - exp))
        rows.append(rec)
        if perm is not None: perms.append(100 * (perm - exp))
        if pairs is not None:
            e = np.full(len(pairs), np.nan)
            for j, (a, b) in enumerate(pairs):
                cj = contrast(frac, status_from((np.asarray(d['MM'][:, a].todense()).ravel() + np.asarray(d['MM'][:, b].todense()).ravel()).astype(int), pos_min)[has], strata)
                if cj is not None: e[j] = 100 * (cj[0] - cj[1])
            null.append(e)
    R = pd.DataFrame(rows); R.insert(0, 'test', tag); el = R[R.status == 'eligible'] if 'status' in R else R.iloc[:0]
    summ = {'test': tag, 'which': which, 'radius_um': radius, 'pos_min': pos_min, 'tex_min': tex_min, 'T_definition': tsel_key, 'n_patients_gate1': len(D), 'n_eligible': len(el)}
    if MODE != 'gate' and len(el):
        eff = el.effect_pp.values
        summ.update(cohort_mean_effect_pp=float(eff.mean()), cohort_median_effect_pp=float(np.median(eff)), n_positive=int((eff > 0).sum()), frac_positive=float((eff > 0).mean()),
                    mean_frac_pos=float(el.frac_pos.mean()), mean_frac_neg=float(el.frac_neg.mean()), mean_observed_diff_pp=float(el.observed_diff_pp.mean()))
        if perms:
            pn = np.mean(perms, 0); summ['p_perm'] = float((1 + (pn >= eff.mean()).sum()) / (1 + len(pn)))
        if null:
            N = np.array(null); okp = np.isfinite(N).sum(0) >= MIN_PAT; gm = np.nanmean(N[:, okp], 0)
            summ.update(n_gene_pairs_valid=int(okp.sum()), gene_null_median_pp=float(np.median(gm)) if okp.any() else np.nan,
                        p_gene=float((1 + (gm >= eff.mean()).sum()) / (1 + okp.sum())) if okp.any() else np.nan)
    return R, summ


def matched_pairs(D, rng, n, key='det'):
    """random gene pairs matched to CXCL9 and CXCL10 within +-20% (myeloid detection rate, or mean CP10K for key='mean')"""
    present = np.all([d['present'] for d in D], 0)
    if key == 'det': v = np.sum([np.asarray((d['MM'] > 0).sum(0)).ravel() for d in D], 0) / sum(d['MM'].shape[0] for d in D)
    else: v = np.sum([np.asarray(d['MM'].sum(0)).ravel() for d in D], 0) / sum(d['mtot'].sum() for d in D) * 1e4
    i9, i10 = GENES.get_loc('CXCL9'), GENES.get_loc('CXCL10'); bad = np.zeros(len(GENES), bool); bad[[i9, i10]] = True
    c9 = np.where(present & ~bad & (v >= 0.8 * v[i9]) & (v <= 1.2 * v[i9]))[0]; c10 = np.where(present & ~bad & (v >= 0.8 * v[i10]) & (v <= 1.2 * v[i10]))[0]
    pairs = set()
    tries = 0
    while len(pairs) < n and tries < 100 * n:
        a, b = int(rng.choice(c9)), int(rng.choice(c10)); tries += 1
        if a != b: pairs.add((a, b))
    info = {'matching': key, 'value_CXCL9': float(v[i9]), 'value_CXCL10': float(v[i10]), 'n_candidates_CXCL9': int(len(c9)), 'n_candidates_CXCL10': int(len(c10)), 'n_pairs': len(pairs)}
    return sorted(pairs), info


def nscore(x):
    return norm.ppf((rankdata(x) - 0.5) / len(x))


def resid(y, c):
    X = np.column_stack([np.ones(len(c)), c]); return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def s3(D, rng):
    rows = []
    for d in D:
        cd8, cd4, tex, treg, ctrl = states(d, d['typed'])
        rows.append({'patient': d['pid'], 'n_CD8': int(cd8.sum()), 'n_Myeloid': d['MM'].shape[0], 'tex_frac': tex.sum() / max(cd8.sum(), 1), 'treg_frac_CD4': treg.sum() / max(cd4.sum(), 1),
                     'median_tx_CD8': float(np.median(d['ttot'][cd8])) if cd8.any() else np.nan, 'mye_total': d['mtot'].sum()})
    P = pd.DataFrame(rows); keep = (P.n_CD8 >= 50) & (P.n_Myeloid >= 20); P = P[keep].reset_index(drop=True); Dk = [d for d, k in zip(D, keep) if k]
    S = np.array([np.asarray(d['MM'].sum(0)).ravel() for d in Dk]); tot = P.mye_total.values
    expr = lambda a, b: np.log1p((S[:, a] + S[:, b]) / tot * 1e4)
    i9, i10 = GENES.get_loc('CXCL9'), GENES.get_loc('CXCL10')
    y = nscore(P.tex_frac.values); c = nscore(P.median_tx_CD8.values); yr = resid(y, c)
    stat = lambda x: np.corrcoef(resid(nscore(x), c), yr)[0, 1]
    x = expr(i9, i10); P['mye_CXCL910_log1pCP10K'] = x
    r_raw = float(np.corrcoef(nscore(x), y)[0, 1]); r_part = float(stat(x)); xr = resid(nscore(x), c)
    perm = np.array([np.corrcoef(xr, rng.permutation(yr))[0, 1] for _ in range(10000)])
    pairs, info = matched_pairs(Dk, rng, 1000, key='mean')
    gn = np.array([stat(expr(a, b)) for a, b in pairs])
    out = {'test': 'S3', 'n_patients': len(P), 'r_raw': r_raw, 'r_partial_depth': r_part, 'p_perm': float((1 + (perm >= r_part).sum()) / 10001),
           'gene_null_median': float(np.median(gn)), 'p_gene': float((1 + (gn >= r_part).sum()) / (1 + len(gn))), 'gene_null': info,
           'r_depth_vs_tex_frac': float(np.corrcoef(c, y)[0, 1]), 'explor_r_partial_CXCL910_vs_Treg_frac_CD4': float(np.corrcoef(xr, resid(nscore(P.treg_frac_CD4.values), c))[0, 1])}
    return P.drop(columns='mye_total'), out


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); m = len(p); prev = 1
    for rank, i in zip(range(m, 0, -1), o[::-1]):
        prev = min(prev, p[i] * m / rank); q[i] = prev
    return q


t0 = time.time(); D = [load(p) for p in GATE1]; print('loaded', len(D), 'patients passing the typing gate', round(time.time() - t0), 's', flush=True)

if MODE == 'gate':
    out = []
    for tag, which in (('S1', 'tex'), ('S2', 'treg')):
        R, s = run_edge(D, which, tag=tag); R.to_csv(f'{OUT}/gate_{tag}_patients.tsv', sep='\t', index=False); out.append(s); print(R.status.value_counts().to_dict(), s, flush=True)
    P = pd.DataFrame([{'patient': d['pid'], 'n_CD8': int(states(d, d['typed'])[0].sum()), 'n_Myeloid': d['MM'].shape[0]} for d in D])
    s3n = int(((P.n_CD8 >= 50) & (P.n_Myeloid >= 20)).sum())
    json.dump({'typing_gate_pass': len(D), 'typing_gate_total': int(len(QC)), 'edges': out, 'S3_eligible': s3n}, open(f'{OUT}/gate_summary.json', 'w'), indent=1)
    print('S3 eligible', s3n, 'GATE_DONE')

elif MODE == 'synth':
    rng0 = np.random.default_rng(SEED); pairs, info = matched_pairs(D, rng0, NPAIR); res = []
    for kind, seed in [('null', 1), ('null', 2), ('null', 3), ('null', 4), ('null', 5), ('planted', 11), ('planted', 12)]:
        rng = np.random.default_rng(seed); ov = {}
        for d in D:
            cd8, cd4, tex, treg, ctrl = states(d, d['typed'])
            st = np.zeros(len(cd8), bool); idx = np.where(cd8)[0]; st[rng.permutation(idx)[:tex.sum()]] = True      # shuffled states: real coordinates, no real signal
            if kind == 'planted':
                pos = (col(d, 'CXCL9') + col(d, 'CXCL10')) >= 2
                if pos.any() and len(idx):
                    near = np.zeros(len(cd8), bool); near[idx[np.asarray(cKDTree(d['mxy'][pos]).query(d['txy'][idx], distance_upper_bound=30.0)[0] < np.inf)]] = True
                    st |= near & (rng.random(len(cd8)) < 0.10)
            ov[d['pid']] = st
        R, s = run_edge(D, 'tex', state_override=ov, tag=f'synth_{kind}_{seed}', pairs=pairs, seed=SEED + seed); s['kind'] = kind; res.append(s); print(s, flush=True)
    T = pd.DataFrame(res); T.to_csv(f'{OUT}/synthetic_summary.tsv', sep='\t', index=False)
    nfp = int(((T.kind == 'null') & (T.p_perm < 0.05) & (T.p_gene < 0.05) & (T.frac_positive >= 2 / 3)).sum()); det = bool(((T.p_perm < 0.05) & (T.p_gene < 0.05) & (T.frac_positive >= 2 / 3))[T.kind == 'planted'].all())
    json.dump({'gene_null': info, 'null_runs_called_supported': nfp, 'planted_all_detected': det, 'pass': bool(nfp <= 1 and det)}, open(f'{OUT}/synthetic_gate.json', 'w'), indent=1)
    print('SYNTH_DONE false_pos', nfp, 'planted_detected', det)

elif MODE == 'replicate':     # direction-only replication of S1 and S2 at 30 um (units may be sections; aggregation to patients is done afterwards)
    rng0 = np.random.default_rng(SEED); pairs, info = matched_pairs(D, rng0, NPAIR); summ = []; pats = []
    for tag, which in (('S1', 'tex'), ('S2', 'treg')):
        R, s = run_edge(D, which, tag=tag, pairs=pairs); pats.append(R); summ.append(s); print(s, flush=True)
    pd.concat(pats).to_csv(f'{OUT}/edge_units.tsv', sep='\t', index=False)
    json.dump({'seed': SEED, 'nperm': B, 'gene_null_edges': info, 'edges': summ, 'units_typing_gate': GATE1, 'units_total': int(len(QC))}, open(f'{OUT}/replicate_receipt.json', 'w'), indent=1)
    print('REPLICATE_DONE')

elif MODE == 'real':
    rng0 = np.random.default_rng(SEED); pairs, info = matched_pairs(D, rng0, NPAIR); summ = []; pats = []
    for tag, which in (('S1', 'tex'), ('S2', 'treg')):
        R, s = run_edge(D, which, tag=tag, pairs=pairs); pats.append(R); summ.append(s); print(s, flush=True)
    P3, s3out = s3(D, np.random.default_rng(SEED + 3)); P3.to_csv(f'{OUT}/S3_patients.tsv', sep='\t', index=False); print(s3out, flush=True)
    prim = pd.DataFrame([{'test': s['test'], 'n': s['n_eligible'], 'stat': s.get('cohort_mean_effect_pp'), 'frac_positive': s.get('frac_positive'), 'gene_null_median': s.get('gene_null_median_pp'), 'p_perm': s.get('p_perm'), 'p_gene': s.get('p_gene')} for s in summ] +
                        [{'test': 'S3', 'n': s3out['n_patients'], 'stat': s3out['r_partial_depth'], 'frac_positive': np.nan, 'gene_null_median': s3out['gene_null_median'], 'p_perm': s3out['p_perm'], 'p_gene': s3out['p_gene']}])
    judged = prim.n >= MIN_PAT
    prim['q_perm'] = np.nan; prim['q_gene'] = np.nan
    prim.loc[judged, 'q_perm'] = bh(prim.p_perm[judged]); prim.loc[judged, 'q_gene'] = bh(prim.p_gene[judged])
    prim['supported'] = judged & (prim.q_perm < 0.05) & (prim.q_gene < 0.05) & (prim.stat > 0) & ((prim.test == 'S3') | (prim.frac_positive >= 2 / 3))
    prim.to_csv(f'{OUT}/primary_results.tsv', sep='\t', index=False); print(prim.to_string(), flush=True)
    ex = []
    for tag, kw in [('ctrl_GZMK', dict(which='ctrl')), ('S1_r15', dict(which='tex', radius=15.0)), ('S1_r60', dict(which='tex', radius=60.0)), ('S2_r15', dict(which='treg', radius=15.0)), ('S2_r60', dict(which='treg', radius=60.0)),
                    ('S1_pos_ge1', dict(which='tex', pos_min=1)), ('S2_pos_ge1', dict(which='treg', pos_min=1)), ('S1_tex_ge3', dict(which='tex', tex_min=3)),
                    ('S1_authorT', dict(which='tex', tsel_key='author')), ('S2_authorT', dict(which='treg', tsel_key='author'))]:
        R, s = run_edge(D, tag=tag, pairs=pairs, **kw); pats.append(R); ex.append(s); print(s, flush=True)
    pd.DataFrame(ex).to_csv(f'{OUT}/exploratory_edges.tsv', sep='\t', index=False)
    pd.concat(pats).to_csv(f'{OUT}/edge_patients.tsv', sep='\t', index=False)
    desc = []
    for d in D:
        cd8, cd4, tex, treg, ctrl = states(d, d['typed']); pos = (col(d, 'CXCL9') + col(d, 'CXCL10')) >= 2; rec = {'patient': d['pid']}
        if cd8.sum() and pos.sum():
            n8, k8 = neigh(d['mxy'], d['txy'][cd8], tex[cd8], 30.0); npos, _ = neigh(d['mxy'], d['mxy'][pos], np.ones(pos.sum(), bool), 30.0); npos = npos - pos   # other CXCL9/10+ myeloid cells nearby
            dose = np.where(pos, 1, 0) + npos
            for lab_, m in (('0', dose == 0), ('1', dose == 1), ('ge2', dose >= 2)):
                mm = m & (n8 >= 1); rec[f'dose{lab_}_tex_frac'] = float((k8[mm] / n8[mm]).mean()) if mm.sum() >= MIN_ANCH else np.nan
            nearpos = np.zeros(len(cd8), bool); idx = np.where(cd8)[0]; nearpos[idx[cKDTree(d['mxy'][pos]).query(d['txy'][idx], distance_upper_bound=50.0)[0] < np.inf]] = True
            if cd4.sum():
                n4, k4 = neigh(d['txy'][cd8], d['txy'][cd4], treg[cd4], 30.0); t8 = tex[cd8]; np8 = nearpos[cd8]
                for sl, sm in (('near', np8), ('far', ~np8)):
                    for tl, tm in (('tex', t8), ('other', ~t8)):
                        mm = sm & tm & (n4 >= 1); rec[f'treg_frac_CD4nb_{tl}_{sl}'] = float((k4[mm] / n4[mm]).mean()) if mm.sum() >= MIN_STATE else np.nan
            ifn = d['typed'] & (d['g']['IFNG'] > 0); rec['n_IFNG_T'] = int(ifn.sum())
            if ifn.sum() >= MIN_STATE:
                nm, km = neigh(d['txy'][d['typed']], d['mxy'], pos, 30.0); a = ifn[d['typed']]
                rec['pos_mye_frac_near_IFNG_T'] = float((km[a & (nm >= 1)] / nm[a & (nm >= 1)]).mean()) if (a & (nm >= 1)).sum() else np.nan
                rec['pos_mye_frac_near_other_T'] = float((km[~a & (nm >= 1)] / nm[~a & (nm >= 1)]).mean())
        desc.append(rec)
    pd.DataFrame(desc).to_csv(f'{OUT}/descriptive_patients.tsv', sep='\t', index=False)
    json.dump({'seed': SEED, 'nperm': B, 'n_gene_pairs': NPAIR, 'block_um': BLOCK, 'min_anchor': MIN_ANCH, 'min_state_cells': MIN_STATE, 'min_patients': MIN_PAT, 'gene_null_edges': info,
               'edges': summ, 'S3': s3out, 'patients_typing_gate': GATE1}, open(f'{OUT}/test_receipt.json', 'w'), indent=1)
    print('REAL_DONE', round(time.time() - t0), 's')
