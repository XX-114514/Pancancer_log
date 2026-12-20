"""CD8 states step 2 (rules: cd8_rules.json, committed before running). Scores identity panels and state programs for
all TNK rows, re-adjudicates the CD8 branch with the new identity panels on the frozen first-pass grid, applies the
changed parent gate, and recomputes the final hierarchical label from v2e. Output (v2f): hierarchy_v2_private.pkl
in cwd; v2e CD8 columns kept as CD8v2e_*. Everything not in the rules is the v2d code, copied."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
import scipy.sparse as sp
PARENT = {k: (v if k in CHILD_OF or k == 'TNK' else v + '.' + k) for k, v in PARENT.items()}
rules = json.load(open('cd8_rules.json'))
IDP = rules['identity_panels']; STP = {k: v for k, v in rules['state_programs'].items() if not k.startswith('_')}
co = cohort(); n = len(co); units = co.unit.values
over = pd.read_pickle('../v2e/hierarchy_v2_private.pkl')
z = np.load('cd8_counts.npz')
X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
R = z['rows']; GN = list(z['genes']); UA = z['unit_avail']; gi = {g: i for i, g in enumerate(GN)}
uR = units[R]
Xn = X.astype('f4', copy=True)
Xn.data = np.log1p(Xn.data * np.repeat(1e4 / co.umi.values[R], np.diff(Xn.indptr))).clip(0, 3)
def score(panel):
    idx = [gi[g] for g in panel if g in gi]
    nm = UA[uR][:, idx].sum(1) if idx else np.zeros(len(R))
    s = np.asarray(Xn[:, idx].sum(1)).ravel() / np.maximum(1, nm)
    s[nm < np.ceil(.6 * len(panel))] = np.nan
    d = np.asarray((X[:, idx] > 0).sum(1)).ravel().astype('i1')
    return s.astype('f4'), d
SC, DT = {}, {}
for k, v in IDP.items(): SC['ID.' + k], DT['ID.' + k] = score(v)
for k, v in STP.items(): SC['ST.' + k], DT['ST.' + k] = score(v)
for k, v in rules['gates_extra_genes'].items(): _, DT['G.' + k] = score(v)
S8 = pd.DataFrame(SC, index=R); D8 = pd.DataFrame(DT, index=R)
pd.concat([S8, D8.add_prefix('det_')], axis=1).to_pickle('cd8_scores_private.pkl')
print('scores done', S8.shape, flush=True)
ids = ['ID.' + k for k in IDP]
qc = over.qc.values; sensitive = over.route_sensitive.values
k = 'CD8'
IX = np.load(C / k / 'all.npy'); REF = ref_rows(k, co)
assert np.isin(IX, R).all() and np.isin(REF, R).all()
px = np.searchsorted(R, IX); pr_ = np.searchsorted(R, REF)
lo = np.searchsorted(units, np.arange(1139), 'left'); hi = np.searchsorted(units, np.arange(1139), 'right')
NN = np.full((len(IX), 26), -1, 'i4')
for i in np.unique(units[IX]):
    with np.load(C / f'transfer/{i}.npz') as f:
        if k not in f.files: continue
        a, b = np.searchsorted(IX, [lo[i], hi[i]]); NN[a:b] = f[k]
def transfer(y):
    pred = np.full(len(IX), -1, 'i4'); frac = np.zeros(len(IX), 'f')
    v = NN[:, 0] >= 0; nv = NN[v]
    other = REF[nv] != IX[v, None]
    near = y[nv[other & (other.cumsum(1) <= 25)].reshape(-1, 25)]
    ct = np.zeros((len(near), y.max() + 1), 'i2')
    np.add.at(ct, (np.repeat(np.arange(len(near)), 25), near.ravel()), 1)
    pred[v] = ct.argmax(1); frac[v] = ct.max(1) / 25
    return pred, frac, v, ct
def name_vote(pred, frac, v, ct, names):
    u, g = np.unique(names, return_inverse=True)
    G = np.zeros((len(names), len(u)), 'i2'); G[np.arange(len(names)), g] = 1
    cn = ct @ G; best = cn.argmax(1)
    pred, frac = pred.copy(), frac.copy()
    pred[v] = np.where(G[:, best].T.astype(bool), ct, -1).argmax(1); frac[v] = cn.max(1) / 25
    return pred, frac
def name_clusters(y):
    M = S8[ids].iloc[pr_].groupby(y).mean(); F = (D8[ids].iloc[pr_] >= 2).groupby(y).mean()
    Z = (M - M.mean()) / M.std(ddof=0).clip(lower=.1)
    out = []
    for c in M.index:
        m = M.loc[c].sort_values(ascending=False)
        el = (M.loc[c] >= .35) & (F.loc[c] >= .3) & (Z.loc[c] >= .5)
        mc = M.loc[c].where(el).sort_values(ascending=False).dropna()
        sec = mc.index[1] if len(mc) > 1 else ''
        if len(mc): nm, basis = mc.index[0], 'contrast'
        elif m.iloc[0] >= .5 and m.iloc[0] - m.iloc[1] >= .25 and F.loc[c, m.index[0]] >= .3: nm, basis = m.index[0], 'dominant'
        else: nm, basis = 'unresolved', 'none'
        if basis != 'contrast': sec = ''
        top = nm if nm != 'unresolved' else m.index[0]
        out.append([c, nm, basis, sec, M.loc[c, top], Z.loc[c, top], m.iloc[0] - m.iloc[1], F.loc[c, top]])
    ev = pd.DataFrame(out, columns=['cluster', 'name', 'basis', 'secondary', 'panel_mean', 'panel_z', 'panel_margin', 'detect_frac'])
    ev['name'] = ev.name.str.replace('ID.', 'CD8.', regex=False); ev['secondary'] = ev.secondary.str.replace('ID.', 'CD8.', regex=False)
    return ev
cap = ['CD8.' + c for c in rules['capped_medium']]
def evaluate(row):
    emb, kk, r = row.embedding, int(row.k), float(row.resolution)
    y = np.load(C / k / 'grid.npz')[f'{emb}_{kk}_{r}']
    st = pd.read_csv(C / k / f'stability{r}.tsv', sep='\t')
    ev = name_clusters(y); assert len(st) == len(ev) == y.max() + 1
    me = method_of(emb); sup = np.zeros(len(st), int)
    for m in METHODS:
        if m == me: continue
        sub = st[[c for c in st.columns if c not in ('cluster', 'n', 'J') and method_of(c) == m]]
        if sub.shape[1]: sup += (sub.max(1) >= .5).values
    ev['n_ref'] = st.n.values; ev['J'] = st.J.values; ev['other_methods'] = sup
    src = co.source.iloc[REF]
    ev['sources'] = src.groupby(y, observed=True).nunique().reindex(ev.cluster).values
    ev['top_source'] = src.groupby(y, observed=True).agg(lambda s: s.value_counts(normalize=True).iloc[0]).reindex(ev.cluster).values
    named = ev.name.ne('unresolved')
    ev['tier'] = np.select([named & (ev.J >= .75) & (ev.sources >= 3) & (ev.other_methods >= 1),
                            named & (ev.J >= .6) & (ev.sources >= 3)], ['high', 'medium'], 'parent')
    ev.loc[ev.name.isin(cap) & ev.tier.eq('high'), 'tier'] = 'medium'
    ev.insert(0, 'embedding', emb); ev.insert(1, 'k', kk); ev.insert(2, 'resolution', r)
    return y, ev
cand = pd.read_csv(C / k / 'candidates.tsv', sep='\t')
cand['eligible'] = (cand.J >= .75) & (cand.stable_fraction >= .8) & (cand.dominance <= .1)
res = []
for row in cand.itertuples():
    y, ev = evaluate(row)
    res.append((row, y, ev, len(set(ev.name[ev.tier == 'high']) - {'unresolved'}), len(set(ev.name[ev.tier != 'parent']) - {'unresolved'})))
pool = [x for x in res if x[0].eligible] or res
pick = sorted(pool, key=lambda x: (-x[3], -x[4], x[0].clusters, -x[0].J))[0]
row, y, ev, nh, nm = pick; scale_ok = bool(row.eligible)
evid = []
for x in res:
    e = x[2].copy(); e['chosen'] = x is pick; evid.append(e)
pd.concat(evid).to_csv('cd8_clusters.tsv', sep='\t', index=False)
pd.DataFrame([dict(embedding=row.embedding, k=int(row.k), resolution=float(row.resolution), clusters=int(row.clusters), J=float(row.J),
                   eligible=scale_ok, identities_high=nh, identities_any=nm)]).to_csv('cd8_choice.tsv', sep='\t', index=False)
print(pd.concat(evid).to_string(), flush=True)
pred, frac = name_vote(*transfer(y), ev.name.values)
name = np.where(pred >= 0, ev.name.values[pred.clip(0)], 'unresolved')
ctier = np.where(pred >= 0, ev.tier.values[pred.clip(0)], 'parent')
sc0 = np.nan_to_num(S8[ids].to_numpy()[px], nan=-1)
top = sc0.argmax(1); second = np.sort(sc0, 1)[:, -2]
cols8 = np.array([c.replace('ID.', 'CD8.') for c in ids])
supported = (cols8[top] == name) & (sc0[np.arange(len(IX)), top] >= np.maximum(.35, second + .1)) & \
            (D8[ids].to_numpy()[px][np.arange(len(IX)), top] >= 2)
tcr_ok = D8['G.TCR'].values[px] >= 2
tnk_pass = over.TNK_tier.isin(['high', 'medium']).values[IX]
conflict = tnk_pass & (over.TNK_label.astype(str).values[IX] != 'TNK.CD8_T')
reason = np.select([pred < 0, qc[IX], sensitive[IX], frac < .6, conflict, ~tcr_ok, name == 'unresolved', ~supported, ctier == 'parent'],
                   ['insufficient_data', 'qc', 'route_change', 'weak_vote', 'branch_conflict', 'lineage_gate', 'unnamed_cluster', 'panel_conflict', 'unstable_cluster'], 'pass')
tier = np.where(reason == 'pass', np.where(scale_ok, ctier, 'medium'), 'parent')
lab = np.where(reason == 'pass', name, PARENT[k])
for c in ('label', 'tier', 'reason', 'cluster', 'share', 'panel_support'):
    over[f'CD8v2e_{c}'] = over[f'{k}_{c}']
for c, v in [('label', lab), ('tier', tier), ('reason', reason), ('cluster', pred), ('share', frac), ('panel_support', supported)]:
    col = f'{k}_{c}'; over[col] = None if v.dtype == object else np.nan
    over.loc[over.index[IX], col] = v
np.savez('transfer_CD8.npz', ix=IX, y_ref=y, cluster=pred, share=frac)
print(pd.crosstab(reason, lab), flush=True)
# ---- final hierarchical label: v2d code, except passed CD8 children no longer need a passed TNK.CD8_T parent ----
lab_ = pd.DataFrame({b: over[f'{b}_label'] for b in BR}); tr = pd.DataFrame({b: over[f'{b}_tier'] for b in BR})
ok = tr.isin(['high', 'medium'])
for c in CHILD_OF:
    ok.loc[ok[c], 'TNK'] = False
cnt = ok.sum(1).values; first = ok.values.argmax(1)
fine = np.where(cnt == 1, lab_.values[np.arange(n), first], None)
ftier = np.where(cnt == 1, tr.values[np.arange(n), first], 'parent')
memb = pd.DataFrame({b: over[f'{b}_label'].notna() for b in BR if b not in CHILD_OF and b != 'TNK'})
one = memb.sum(1).values == 1
cd8_ok = ok['CD8'].values
parent = np.where(over.TNK_tier.isin(['high', 'medium']), over.TNK_label,
                  np.where(cd8_ok, 'TNK.CD8_T',
                           np.where(one, np.array([PARENT[b] for b in memb.columns])[memb.values.argmax(1)], over.route.astype(str))))
fine = np.where(cnt == 1, fine, parent)
freason = np.select([qc, cnt > 1, cnt == 1], ['qc', 'branch_conflict', 'pass'], 'insufficient_evidence')
fine = np.where(qc, 'QC', fine)
before = over[['fine_label', 'fine_tier', 'parent_label']].copy()
over['parent_label'] = parent; over['fine_label'] = fine; over['fine_tier'] = np.where(qc, 'qc', ftier); over['fine_reason'] = freason
br_of = np.where(cnt == 1, np.array(BR)[first], None)
m8 = br_of == 'CD8'
if m8.any():
    gidx = [gi[g] for g in sorted(set(sum(IDP.values(), []))) if g in gi]
    over.loc[m8, 'available_marker_fraction'] = UA[units[m8]][:, gidx].mean(1)
for c in S8.columns:
    over[c.replace('ID.', 'CD8score.').replace('ST.', 'TNKstate.')] = np.nan
    over.loc[over.index[R], c.replace('ID.', 'CD8score.').replace('ST.', 'TNKstate.')] = S8[c].values
assert over.row.is_unique and len(over) == 2776289
over.to_pickle('hierarchy_v2_private.pkl')
nonT = (co.route.astype(str) != 'TNK').values
assert (before.fine_label.astype(str).values[nonT] == over.fine_label.astype(str).values[nonT]).all(), 'non-TNK rows changed'
t = pd.crosstab(before.fine_label.astype(str).values[R] + '|' + before.fine_tier.astype(str).values[R],
                over.fine_label.astype(str).values[R] + '|' + over.fine_tier.astype(str).values[R])
t = t.loc[t.sum(1) > 0, t.sum(0) > 0]; t.to_csv('v2e_to_v2f_tnk.tsv', sep='\t')
print(pd.crosstab(over.route, over.fine_tier)); print(over[over.route.astype(str) == 'TNK'].parent_label.value_counts())
print('PASS cd8_adjudicate')
