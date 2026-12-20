"""v2c (= v2b plus two plan-driven fixes, notes c-d at the end). v2b (revision after the DC pilot, see v2b notes at the end of this docstring). v2 hierarchical adjudication on the first-pass discovery samples, grids, stability runs and kNN transfers.
Changes vs the first pass (adjudicate.py), all fixed before looking at v2 outputs:
1. Cluster naming contrasts each cluster's panel means against the other clusters (equal weight per cluster) instead
   of the branch cell mean, so clusters sharing the branch identity are not rejected as non-specific. A cluster whose
   top panel is dominant (mean >= 0.5, >= 0.25 above the second panel, >= 30% cells detecting >= 2 genes) keeps it.
2. Scale: among eligible grid candidates (median J >= .75, >= 80% clusters J >= .6, dominance <= .1) take the one
   reproducing most stable identities, then fewest clusters (no preference for maximal resolution).
3. Tiers: high = stable cluster (J >= .75, >= 3 sources, >= 1 other method reproduces it at Jaccard >= .5) plus
   cell-level panel support; medium = cluster J >= .6 and >= 3 sources but not high; otherwise the parent with a reason.
4. TNK -> CD4/CD8/NK cascade uses the v2 TNK result (high or medium).
5. Plasma isotype from raw IGHA/IGHG counts; refused when unmeasured, < 10 counts or mixed (0.2 < IgA share < 0.8).
6. DC: migration program is a co-existing state; monocyte (FCN1/CD14 panel) and macrophage (C1Q) evidence flagged;
   a DC-branch cluster named Mono_like is capped at medium (DC3 vs monocyte not separable with these panels).
v2b changes (post hoc, driven by the DC pilot; v2a outputs kept for comparison):
a. Among panels passing the contrast gate (z >= .5, mean >= .35, >= 30% cells detecting >= 2 genes) the cluster takes
   the one with the highest mean, not the highest z; v2a named the largest cDC2 cluster Mono_like because only that
   cluster expressed FCN1/CD14 (high z) although its cDC2 mean was twice as high. A second passing panel is recorded.
b. Fallback is the branch (e.g. Myeloid.Mac) rather than the compartment when a cell belongs to one branch.
c. TNK first split by TCR/CD3 evidence (plan): clusters with >= 50% of cells detecting >= 1 TCR/CD3 gene are named only
   among T panels (CD4_T, CD8_T, gdT_like, MAIT_like), the others only among NK and ILC_like. v2b had named an NK
   cluster CD8_T because the CD8_T panel (CCL5, CST7, GZMK) is also high in NK cells.
d. kNN transfer votes on the cluster names rather than on clusters, so sibling clusters with the same identity do not
   split the vote (first pass and v2a/v2b counted clusters; at 20 TNK clusters most cells fell below the 0.6 share)."""
from common_v2 import *
PARENT = {k: (v if k in CHILD_OF or k == 'TNK' else v + '.' + k) for k, v in PARENT.items()}
import scipy.sparse as sp
co = cohort(); n = len(co)
S = pd.read_pickle(C / 'screen/scores.pkl'); D = pd.read_pickle(C / 'screen/det.pkl')
z6 = np.load(C / 'decision_sensitivity.npy')
sensitive = np.any(z6[:, 3:] != z6[:, 3, None], axis=1)
qc = co.l2_label.astype(str).str.startswith('QC_').values
units = co.unit.values
lo = np.searchsorted(units, np.arange(1139), 'left'); hi = np.searchsorted(units, np.arange(1139), 'right')
mnames = np.load(C / 'screen/marker_names.npy'); mav = np.load(C / 'screen/marker_availability.npy')
IX = {k: np.load(C / k / 'all.npy') for k in BR}
REF = {k: ref_rows(k, co) for k in BR}
NN = {k: np.full((len(IX[k]), 26), -1, 'i4') for k in BR}
for i in np.unique(units):
    with np.load(C / f'transfer/{i}.npz') as f:
        for k in BR:
            if k not in f.files: continue
            a, b = np.searchsorted(IX[k], [lo[i], hi[i]])
            NN[k][a:b] = f[k]
print('transfer loaded', flush=True)

def transfer(k, y):
    ix, nn, ref = IX[k], NN[k], REF[k]
    pred = np.full(len(ix), -1, 'i4'); frac = np.zeros(len(ix), 'f')
    v = nn[:, 0] >= 0
    nv = nn[v]
    other = ref[nv] != ix[v, None]
    near = y[nv[other & (other.cumsum(1) <= 25)].reshape(-1, 25)]
    K = y.max() + 1
    ct = np.zeros((len(near), K), 'i2')
    np.add.at(ct, (np.repeat(np.arange(len(near)), 25), near.ravel()), 1)
    pred[v] = ct.argmax(1); frac[v] = ct.max(1) / 25
    return pred, frac, v, ct

def name_vote(pred, frac, v, ct, names):
    u, g = np.unique(names, return_inverse=True)
    G = np.zeros((len(names), len(u)), 'i2'); G[np.arange(len(names)), g] = 1
    cn = ct @ G
    best = cn.argmax(1)
    pred, frac = pred.copy(), frac.copy()
    masked = np.where(G[:, best].T.astype(bool), ct, -1)
    pred[v] = masked.argmax(1); frac[v] = cn.max(1) / 25
    return pred, frac

T_PANELS = ['TNK.CD4_T', 'TNK.CD8_T', 'TNK.gdT_like', 'TNK.MAIT_like']
def name_clusters(k, y, refpos):
    cols = [k + '.' + s for s in PANELS[k]]
    M = S[cols].iloc[refpos].groupby(y).mean()
    if k == 'TNK':
        tfrac = (D['States.TCR'].iloc[refpos] >= 1).groupby(y).mean()
    F = (D[cols].iloc[refpos] >= 2).groupby(y).mean()
    Z = (M - M.mean()) / M.std(ddof=0).clip(lower=.1)
    out = []
    for c in M.index:
        m = M.loc[c].sort_values(ascending=False)
        el = (M.loc[c] >= .35) & (F.loc[c] >= .3) & (Z.loc[c] >= .5)
        if k == 'TNK':
            allow = M.columns.isin(T_PANELS) if tfrac.loc[c] >= .5 else ~M.columns.isin(T_PANELS)
            el &= allow; m = m[[i for i in m.index if allow[list(M.columns).index(i)]]]
        mc = M.loc[c].where(el).sort_values(ascending=False).dropna()
        sec = mc.index[1] if len(mc) > 1 else ''
        if len(mc):
            nm, basis = mc.index[0], 'contrast'
        elif m.iloc[0] >= .5 and m.iloc[0] - m.iloc[1] >= .25 and F.loc[c, m.index[0]] >= .3:
            nm, basis = m.index[0], 'dominant'
        else:
            nm, basis = 'unresolved', 'none'
        if basis != 'contrast': sec = ''
        top = nm if nm != 'unresolved' else m.index[0]
        out.append([c, nm, basis, sec, M.loc[c, top], Z.loc[c, top], m.iloc[0] - m.iloc[1], F.loc[c, top]])
    return pd.DataFrame(out, columns=['cluster', 'name', 'basis', 'secondary', 'panel_mean', 'panel_z', 'panel_margin', 'detect_frac']), cols

def evaluate(k, row, refpos):
    emb, kk, r = row.embedding, int(row.k), float(row.resolution)
    y = np.load(C / k / 'grid.npz')[f'{emb}_{kk}_{r}']
    st = pd.read_csv(C / k / f'stability{r}.tsv', sep='\t')
    ev, cols = name_clusters(k, y, refpos)
    assert len(st) == len(ev) == y.max() + 1
    me = method_of(emb)
    sup = np.zeros(len(st), int)
    for m in METHODS:
        if m == me: continue
        sub = st[[c for c in st.columns if c not in ('cluster', 'n', 'J') and method_of(c) == m]]
        if sub.shape[1]: sup += (sub.max(1) >= .5).values
    ev['n_ref'] = st.n.values; ev['J'] = st.J.values; ev['other_methods'] = sup
    ev['sources'] = co.source.iloc[refpos].groupby(y, observed=True).nunique().reindex(ev.cluster).values
    ev['top_source'] = co.source.iloc[refpos].groupby(y, observed=True).agg(lambda s: s.value_counts(normalize=True).iloc[0]).reindex(ev.cluster).values
    named = ev.name.ne('unresolved')
    ev['tier'] = np.select([named & (ev.J >= .75) & (ev.sources >= 3) & (ev.other_methods >= 1),
                            named & (ev.J >= .6) & (ev.sources >= 3)], ['high', 'medium'], 'parent')
    if k == 'DC': ev.loc[ev.name.eq('DC.Mono_like') & ev.tier.eq('high'), 'tier'] = 'medium'
    ev.insert(0, 'embedding', emb); ev.insert(1, 'k', kk); ev.insert(2, 'resolution', r)
    return y, ev, cols

over = co[['row', 'route', 'split', 'l2_label']].copy()
over['qc'] = qc; over['route_sensitive'] = sensitive
choices, evid = [], []
for k in BR:
    refpos = REF[k]
    cand = pd.read_csv(C / k / 'candidates.tsv', sep='\t')
    cand['eligible'] = (cand.J >= .75) & (cand.stable_fraction >= .8) & (cand.dominance <= .1)
    old = json.load(open(C / k / 'choice.json'))
    res = []
    for row in cand.itertuples():
        y, ev, cols = evaluate(k, row, refpos)
        ids = set(ev.name[ev.tier == 'high']) - {'unresolved'}
        res.append((row, y, ev, cols, len(ids), len(set(ev.name[ev.tier != 'parent']) - {'unresolved'})))
    pool = [x for x in res if x[0].eligible] or res
    pick = sorted(pool, key=lambda x: (-x[4], -x[5], x[0].clusters, -x[0].J))[0]
    row, y, ev, cols, nh, nm = pick
    scale_ok = bool(row.eligible)
    for x in res:
        e = x[2].copy(); e.insert(0, 'branch', k); e['chosen'] = x is pick; evid.append(e)
    choices.append(dict(branch=k, embedding=row.embedding, k=int(row.k), resolution=float(row.resolution), clusters=int(row.clusters),
                        J=float(row.J), eligible=scale_ok, identities_high=nh, identities_any=nm,
                        first_pass=f"{old['embedding']} k{old['k']} r{old['resolution']}"))
    ix = IX[k]
    pred, frac = name_vote(*transfer(k, y), ev.name.values)
    name = np.where(pred >= 0, ev.name.values[pred.clip(0)], 'unresolved')
    ctier = np.where(pred >= 0, ev.tier.values[pred.clip(0)], 'parent')
    sc = S[cols].iloc[ix].to_numpy(); sc0 = np.nan_to_num(sc, nan=-1)
    top = sc0.argmax(1); second = np.sort(sc0, 1)[:, -2]
    supported = (np.array(cols)[top] == name) & (sc0[np.arange(len(ix)), top] >= np.maximum(.35, second + .1)) & \
                (D[cols].iloc[ix].to_numpy()[np.arange(len(ix)), top] >= 2)
    gate = np.ones(len(ix), bool)
    if k == 'TNK':
        tcr = D['States.TCR'].values[ix]
        gate = np.where(np.isin(name, ['TNK.NK', 'TNK.ILC_like']), tcr == 0, tcr >= 1)
    if k in CHILD_OF:
        gate = over['TNK_label'].values[ix] == CHILD_OF[k]
    if k == 'Fib': gate = (D['States.Fibroblast'].values[ix] >= 2) & (D['States.Endothelium'].values[ix] < 2)
    if k == 'EC': gate = (D['States.Endothelium'].values[ix] >= 2) & (D['States.Fibroblast'].values[ix] < 2)
    reason = np.select([pred < 0, qc[ix], sensitive[ix], frac < .6, ~gate, name == 'unresolved', ~supported, ctier == 'parent'],
                       ['insufficient_data', 'qc', 'route_change', 'weak_vote', 'lineage_gate', 'unnamed_cluster', 'panel_conflict', 'unstable_cluster'], 'pass')
    tier = np.where(reason == 'pass', np.where(scale_ok, ctier, 'medium'), 'parent')
    lab = np.where(reason == 'pass', name, PARENT[k])
    for c, v in [('label', lab), ('tier', tier), ('reason', reason), ('cluster', pred), ('share', frac), ('panel_support', supported)]:
        col = f'{k}_{c}'
        over[col] = None if v.dtype == object else np.nan
        over.loc[over.index[ix], col] = v
    np.savez(f'transfer_{k}.npz', ix=ix, y_ref=y, cluster=pred, share=frac)
    vc = pd.Series(tier).value_counts().to_dict()
    print(k, choices[-1], vc, flush=True)
pd.DataFrame(choices).to_csv('choice_v2.tsv', sep='\t', index=False)
pd.concat(evid).to_csv('clusters_v2.tsv', sep='\t', index=False)
# plasma isotype
ia = [np.flatnonzero(mnames == g)[0] for g in ('IGHA1', 'IGHA2')]; ig = [np.flatnonzero(mnames == g)[0] for g in ('IGHG1', 'IGHG2', 'IGHG3', 'IGHG4')]
Mc = sp.load_npz(C / 'screen/marker_counts.npz').tocsc()
a = np.asarray(Mc[:, ia].sum(1)).ravel(); g = np.asarray(Mc[:, ig].sum(1)).ravel()
meas = mav[units][:, ia].all(1) & mav[units][:, ig].all(1)
share = a / np.maximum(1, a + g)
iso = np.select([~meas, a + g < 10, share >= .8, share <= .2], ['unmeasured', 'low_counts', 'IgA', 'IgG'], 'mixed')
over['isotype'] = None
pl = IX['Plasma']; over.loc[over.index[pl], 'isotype'] = iso[pl]
# DC flags (co-existing programs / contamination evidence)
dc = IX['DC']
for col, p, th in [('DC_migration', 'States.Migration', .6), ('DC_mono_evidence', 'DC.Mono_like', .35), ('DC_macrophage_evidence', 'States.C1QC', .35)]:
    over[col] = np.nan
    over.loc[over.index[dc], col] = ((S[p].values[dc] >= th) & (D[p].values[dc] >= 2)).astype(float)
# final hierarchical label
lab = pd.DataFrame({k: over[f'{k}_label'] for k in BR}); tr = pd.DataFrame({k: over[f'{k}_tier'] for k in BR})
ok = tr.isin(['high', 'medium'])
for c in CHILD_OF:  # a passed child supersedes its TNK parent
    ok.loc[ok[c], 'TNK'] = False
cnt = ok.sum(1).values
first = ok.values.argmax(1)
fine = np.where(cnt == 1, lab.values[np.arange(n), first], None)
ftier = np.where(cnt == 1, tr.values[np.arange(n), first], 'parent')
memb = pd.DataFrame({k: over[f'{k}_label'].notna() for k in BR if k not in CHILD_OF and k != 'TNK'})
one = memb.sum(1).values == 1
parent = np.where(over.TNK_tier.isin(['high', 'medium']), over.TNK_label,
                  np.where(one, np.array([PARENT[k] for k in memb.columns])[memb.values.argmax(1)], over.route.astype(str)))
fine = np.where(cnt == 1, fine, parent)
freason = np.select([qc, cnt > 1, cnt == 1], ['qc', 'branch_conflict', 'pass'], 'insufficient_evidence')
fine = np.where(qc, 'QC', fine)
over['parent_label'] = parent; over['fine_label'] = fine; over['fine_tier'] = np.where(qc, 'qc', ftier); over['fine_reason'] = freason
# available marker fraction of the assigned (or parent) branch panel genes in the cell's unit
br_of = np.where(cnt == 1, np.array(BR)[first], None)
amf = np.full(n, np.nan)
for k in BR:
    gi = np.isin(mnames, sum(PANELS[k].values(), []))
    m = br_of == k
    amf[m] = mav[units[m]][:, gi].mean(1)
over['available_marker_fraction'] = amf
for s in S.filter(regex='^States[.]'): over[s] = S[s].values
assert over.row.is_unique and len(over) == 2776289
over.to_pickle('hierarchy_v2_private.pkl')
print(pd.crosstab(over.route, over.fine_tier))
print('PASS adjudicate_v2')
