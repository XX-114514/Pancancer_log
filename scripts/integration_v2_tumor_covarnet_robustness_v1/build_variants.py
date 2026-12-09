#!/usr/bin/env python
"""Build malignant-state node tables for alternative programme sets, scoring methods and assignment rules,
and the corresponding CoVarNet frequency tables (design tumor_units: R4 units with >= 50 malignant cells).
args: scores_dir r4_frequency_author_zero.tsv r4_unit_metadata.tsv old_state_counts_by_unit.tsv out_dir
"""
import sys, os, json, re
import numpy as np, pandas as pd
SC, R4F, R4M, OLDC, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True)
MIN_MAL, Z_MIN, G_MIN, G_FREQ = 50, 1.0, 1.0, 0.05
KEEP = [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 38, 39]
names = json.load(open(os.path.join(SC, 'scoring_summary.json')))['programmes']
num = np.array([int(re.match(r'Mal_MP(\d+)_', x).group(1)) for x in names]); names = np.array(names)
cells = pd.read_csv(os.path.join(SC, 'cells_PRIVATE.tsv.gz'), sep='\t', dtype=str)
RAW = np.load(os.path.join(SC, 'raw_scores_PRIVATE.npy')).astype(np.float64); GAV = np.load(os.path.join(SC, 'gavish_scores_PRIVATE.npy')).astype(np.float64)
unit, src = cells.unit_id.to_numpy(), cells.source.to_numpy()

def src_z(S):
    Z = np.zeros_like(S)
    for s in np.unique(src):
        m = src == s; x = S[m]; sd = np.nanstd(x, 0); sd[sd == 0] = np.nan
        Z[m] = np.nan_to_num((x - np.nanmean(x, 0)) / sd, nan=0.0)
    return Z
ZRAW = src_z(RAW)
gav_ok = ~np.isnan(GAV).all(1)
ZGAV = src_z(GAV)   # NaN (unit not scored / programme not scorable) -> z = 0

def argmax_state(S, cols, thr):
    sub = np.where(np.isnan(S[:, cols]), -np.inf, S[:, cols])
    top = sub.argmax(1); best = sub.max(1)
    return np.where(best >= thr, names[cols][top], 'Mal_unassigned')

def counts(state, cols):
    return pd.crosstab(unit, state).reindex(columns=list(names[cols]) + ['Mal_unassigned'], fill_value=0)

def freq_filter(state):
    """authors' per-sample rule: programmes held by < 5% of the assigned cells of a unit are removed (cells -> unassigned)"""
    s = pd.Series(state); a = s != 'Mal_unassigned'
    n_assigned = a.groupby(unit).transform('sum'); n_state = s.groupby([unit, s.to_numpy()]).transform('size')
    return np.where(a & (n_state / n_assigned.clip(lower=1) < G_FREQ), 'Mal_unassigned', state)

c24 = np.flatnonzero(np.isin(num, KEEP)); c41 = np.arange(41)
V = {}
V['base24_srcz'] = counts(argmax_state(ZRAW, c24, Z_MIN), c24)
V['all41_srcz'] = counts(argmax_state(ZRAW, c41, Z_MIN), c41)
nocc = np.flatnonzero(np.isin(num, [k for k in KEEP if k not in (1, 2, 3)]))
V['nocc21_srcz'] = counts(argmax_state(ZRAW, nocc, Z_MIN), nocc)
for k in KEEP:
    cc = np.flatnonzero(np.isin(num, [x for x in KEEP if x != k]))
    V['lomo_MP%02d' % k] = counts(argmax_state(ZRAW, cc, Z_MIN), cc)
st_g24 = argmax_state(GAV, c24, G_MIN)
V['gavish24'] = counts(st_g24, c24)
V['gavish24_f5'] = counts(freq_filter(st_g24), c24)
V['gavish41'] = counts(argmax_state(GAV, c41, G_MIN), c41)
V['gavscore24_srcz'] = counts(argmax_state(ZGAV, c24, Z_MIN), c24)
# non-exclusive positive fraction (z >= 1 per programme); stored as pseudo-counts table with its own denominator
pos = pd.DataFrame(ZRAW[:, c24] >= Z_MIN, columns=names[c24]); pos['Mal_unassigned'] = ~(ZRAW[:, c24] >= Z_MIN).any(1)
POSF = pos.groupby(unit).mean(); NMAL = pd.Series(unit).value_counts()

# verification against the 2026-12-07 run
old = pd.read_csv(OLDC, sep='\t', index_col=0, dtype={'unit_id': str}); old.index = old.index.astype(str)
b = V['base24_srcz'].reindex(index=old.index, columns=old.columns, fill_value=0)
ver = dict(old_units=int(len(old)), new_units=int(len(V['base24_srcz'])), identical=bool((b.values == old.values).all()),
           cells_differing=int(np.abs(b.values - old.values).sum() // 2), old_total=int(old.values.sum()), new_total=int(V['base24_srcz'].values.sum()))
print('reproduction of 2026-12-07 state counts:', ver, flush=True)

# R4 TME table
F = pd.read_csv(R4F, sep='\t', index_col=0); major = F.pop('majorCluster'); units = F.columns.str.replace('^unit:', '', regex=True)
meta = pd.read_csv(R4M, sep='\t', dtype=str).set_index('sampleID')
nmal = NMAL.reindex(units).fillna(0).astype(int); defined = nmal.values >= MIN_MAL
info = {'verification': ver, 'units_malignant_defined': int(defined.sum()), 'variants': {}}
def write(name, M):   # M: state x unit frequencies aligned to F.columns
    X = pd.concat([F.loc[:, defined], M.loc[:, defined]]); mj = pd.concat([major, pd.Series('Malignant', index=M.index)])
    rng = X.max(1) - X.min(1); dropped = rng.index[rng <= 0].tolist(); X = X.drop(index=dropped); mj = mj.drop(index=dropped)
    assert np.isfinite(X.values).all() and (X.values >= 0).all()
    d = os.path.join(OUT, name); os.makedirs(d, exist_ok=True)
    o = X.copy(); o.insert(0, 'majorCluster', mj); o.to_csv(os.path.join(d, 'frequency.tsv'), sep='\t')
    u = meta.loc[units[defined]].copy(); u['malignant_cells'] = nmal.values[defined]; u['malignant_defined'] = True
    u.to_csv(os.path.join(d, 'unit_metadata.tsv'), sep='\t')
    return dict(units=int(defined.sum()), nodes=int(X.shape[0]), malignant_nodes=int((mj == 'Malignant').sum()), dropped_constant_nodes=dropped)
state_share = {}
for name, C in V.items():
    tot = C.sum(1); M = C.div(tot, axis=0).reindex(units).T; M.columns = F.columns
    info['variants'][name] = write(name, M)
    info['variants'][name]['unassigned_share_cells'] = float(C['Mal_unassigned'].sum() / C.values.sum())
    state_share[name] = (C.sum(0) / C.values.sum())
M = POSF.reindex(units).T; M.columns = F.columns
info['variants']['posfrac24'] = write('posfrac24', M)
pd.DataFrame(state_share).round(5).to_csv(os.path.join(OUT, 'state_share_of_malignant_cells_by_variant.tsv'), sep='\t')

# how much do the node definitions differ? per-programme Spearman across the tumour units, base vs each alternative
base = V['base24_srcz']; bu = base.div(base.sum(1), axis=0).reindex(units[defined])
rows = []
for name in ['all41_srcz', 'nocc21_srcz', 'gavish24', 'gavish24_f5', 'gavish41', 'gavscore24_srcz']:
    C = V[name]; a = C.div(C.sum(1), axis=0).reindex(units[defined])
    for c in bu.columns:
        if c in a.columns:
            rows.append(dict(variant=name, node=c, spearman_unit_frequency=float(bu[c].corr(a[c], method='spearman')), pearson=float(bu[c].corr(a[c])),
                             mean_base=float(bu[c].mean()), mean_variant=float(a[c].mean())))
a = POSF.reindex(units[defined])
for c in bu.columns: rows.append(dict(variant='posfrac24', node=c, spearman_unit_frequency=float(bu[c].corr(a[c], method='spearman')), pearson=float(bu[c].corr(a[c])), mean_base=float(bu[c].mean()), mean_variant=float(a[c].mean())))
pd.DataFrame(rows).round(4).to_csv(os.path.join(OUT, 'node_frequency_agreement_vs_base.tsv'), sep='\t', index=False)
# cell-level agreement of the exclusive label, base vs Gavish rule (cells in units scored by both)
s_base = argmax_state(ZRAW, c24, Z_MIN)
agree = {}
for nm, st in [('gavish24', st_g24), ('gavscore24_srcz', argmax_state(ZGAV, c24, Z_MIN))]:
    m = gav_ok
    both = (s_base[m] != 'Mal_unassigned') & (st[m] != 'Mal_unassigned')
    agree[nm] = dict(cells=int(m.sum()), same_label=float((s_base[m] == st[m]).mean()), both_assigned=float(both.mean()),
                     same_label_given_both_assigned=float((s_base[m][both] == st[m][both]).mean()),
                     unassigned_base=float((s_base[m] == 'Mal_unassigned').mean()), unassigned_variant=float((st[m] == 'Mal_unassigned').mean()))
info['cell_label_agreement_vs_base'] = agree
g = pd.DataFrame(GAV[gav_ok][:, c24], columns=names[c24])
info['gavish_score_quantiles_24'] = {q: float(np.nanquantile(g.values, q)) for q in (0.5, 0.9, 0.99)}
info['gavish_max_score_ge1_share'] = float((np.nanmax(g.values, 1) >= 1).mean())
json.dump(info, open(os.path.join(OUT, 'variants_summary.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in info.items() if k != 'variants'}, indent=1)); print(pd.DataFrame(info['variants']).T.to_string())
