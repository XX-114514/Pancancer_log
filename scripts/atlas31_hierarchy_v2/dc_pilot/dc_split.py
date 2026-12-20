"""DC pilot step 2: split the v2d cDC2 (cluster 0) and unresolved (cluster 3) DC clusters by the rules in dc_rules.json.
Grid on train reference cells -> pseudobulk decisions on train cells -> choice -> transfer to all scoped cells ->
ambient test, held-out paired replication, source hold-out re-clustering, crosstabs. Writes only in cwd.
Run 2 (after run 1 failed at the old-cluster crosstab): crosstab fixed; added dc_decision_sensitivity.tsv, where
each eligible setting is re-decided with mregDC clusters left out of the comparator. With 2-3 clusters the pooled
comparator is mostly mregDC, so 'DC3_like' at low resolution reflects the comparator; labels still follow the
original rule."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
import scipy.sparse as sp, random, igraph as ig
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score as ari
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
rules = json.load(open('dc_rules.json')); P = rules['programs']
co = cohort(); n = len(co)
site = pd.read_csv(L / 'tissue_join_private.tsv.gz', sep='\t', usecols=['row', 'sampling_site'])
co['site'] = site.sampling_site.values[co.row]
z = np.load('dc_counts.npz', allow_pickle=True)
X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
CR, CG, GN, AV = z['rows'], z['group'], list(z['genes']), z['avail']
gi = {g: i for i, g in enumerate(GN)}
def rowpos(rows): p = np.searchsorted(CR, rows); assert (CR[p] == rows).all(); return p
t = np.load('../v2d/transfer_DC.npz'); IXD = t['ix']; YREF = t['y_ref']; TCL = t['cluster']
o = pd.read_pickle('../v2d/hierarchy_v2_private.pkl')
REF = ref_rows('DC', co)
units = co.unit.values
lo = np.searchsorted(units, np.arange(1139), 'left'); hi = np.searchsorted(units, np.arange(1139), 'right')
NN = np.full((len(IXD), 26), -1, 'i4')
for i in np.unique(units[IXD]):
    with np.load(C / f'transfer/{i}.npz') as f:
        if 'DC' not in f.files: continue
        a, b = np.searchsorted(IXD, [lo[i], hi[i]]); NN[a:b] = f['DC']
sel = np.isin(YREF, [0, 3]); RS = REF[sel]
LAT = {e: np.load(C / 'DC' / f'{e}.npy')[sel] for e in ('scVI', 'Harmony3000')}
pat = co.patient_id.astype(str).values; src = co.source.astype(str).values
RES = [.2, .4, .6, .8, 1., 1.5]
print('scope reference cells', len(RS), 'patients', len(np.unique(pat[RS])), flush=True)

def leiden(j, r, seed):
    m, k = j.shape; rows = np.repeat(np.arange(m), k)
    a = sp.csr_matrix((np.ones(len(rows)), (rows, j.ravel())), shape=(m, m))
    e = sp.triu(a + a.T, 1).tocoo()
    g = ig.Graph(m, edges=np.column_stack((e.row, e.col)).tolist())
    ig.set_random_number_generator(random.Random(seed))
    return np.array(g.community_leiden(objective_function='modularity', weights=e.data.tolist(), resolution=r, n_iterations=2).membership)
def knn(x, k=50): return NearestNeighbors(n_neighbors=k).fit(x).kneighbors(return_distance=False)
def jac(y, w):
    c = pd.crosstab(y, w).values
    return (c / (c.sum(1)[:, None] + c.sum(0)[None] - c)).max(1)

# 1. grid + stability
rng = np.random.default_rng(31); ups = np.unique(pat[RS])
subs = [np.flatnonzero(np.isin(pat[RS], rng.choice(ups, int(.8 * len(ups)), replace=False))) for _ in range(20)]
import pickle
if os.path.exists('dc_grid_cache.pkl'):
    grid, LAB = pickle.load(open('dc_grid_cache.pkl', 'rb')); LAT_ = {}
else:
    grid, LAB = [], {}; LAT_ = LAT
for e, x in LAT_.items():
    J0 = knn(x); Js = [knn(x[s]) for s in subs]
    for k in (15, 30, 50):
        for r in RES:
            y = leiden(J0[:, :k], r, 31); LAB[e, k, r] = y
            seed_ari = np.mean([ari(y, leiden(J0[:, :k], r, s)) for s in (1, 2)])
            Jc = np.median([jac(y[s], leiden(js[:, :k], r, 31)) for s, js in zip(subs, Js)], 0)
            grid.append(dict(embedding=e, k=k, resolution=r, clusters=y.max() + 1, min_size=np.bincount(y).min(),
                             median_J=np.median(Jc), seed_ARI=seed_ari, cluster_J=list(np.round(Jc, 3))))
    print(e, 'grid done', flush=True)
grid = pd.DataFrame(grid)
if LAT_: pickle.dump((grid, LAB), open('dc_grid_cache.pkl', 'wb'))

# 2. transfer helper (first-pass frozen-PCA neighbours, as v2d) and pseudobulk tests
scope = np.flatnonzero(np.isin(TCL, [0, 3]))           # positions in IXD
refpos_of = -np.ones(len(REF), 'i8'); refpos_of[np.flatnonzero(sel)] = np.arange(sel.sum())
def transfer(ysub, names=None):
    nn = NN[scope]; v = nn[:, 0] >= 0
    other = REF[nn.clip(0)] != IXD[scope][:, None]
    first = np.where(other & (other.cumsum(1) <= 25), nn, -1)[:, :26]
    lab = np.where(first >= 0, refpos_of[first.clip(0)], -1)
    lab = np.where(lab >= 0, (ysub if names is None else names)[lab.clip(0)], -1)
    K = lab.max() + 1; ct = np.zeros((len(lab), K + 1), 'i2')
    np.add.at(ct, (np.repeat(np.arange(len(lab)), lab.shape[1]), lab.ravel()), 1)
    ct = ct[:, :-1]                                       # drop the -1 bucket (wrapped to last column)
    pred = np.where(v, ct.argmax(1), -1); share = np.where(v, ct.max(1) / 25, 0)
    return pred, share
def pseudobulk_tests(rows, y, splits, exclude=()):
    m = np.isin(co.split.values[rows], splits) & co.patient_id.notna().values[rows] & co.site.notna().values[rows] & (y >= 0) & ~np.isin(y, list(exclude))
    rows, y = rows[m], y[m]
    p = rowpos(rows); x = X[p]; av = AV[p]; umi = co.umi.values[rows]
    key = pd.MultiIndex.from_arrays([src[rows], pat[rows], co.site.astype(str).values[rows]])
    kc, kk = pd.factorize(key)
    out = []
    for c in np.unique(y):
        grpc = np.where(y == c, 0, 1)
        code = kc * 2 + grpc; u, inv = np.unique(code, return_inverse=True)
        B = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(u), len(inv)))
        cnt = (B @ x).toarray(); den = B @ (umi[:, None] * av); nm = B @ av.astype(float); ncell = np.asarray(B.sum(1)).ravel()
        ex = np.log2(cnt * 1e6 / np.maximum(1, den) + 1); ex[nm < 10] = np.nan
        T = pd.DataFrame({'pair': u // 2, 'g': u % 2, 'n': ncell, 'ri': np.arange(len(u))})
        a = T[(T.g == 0) & (T.n >= 5)].set_index('pair'); b = T[(T.g == 1) & (T.n >= 5)].set_index('pair')
        both = a.index.intersection(b.index)
        if len(both) < 5: continue
        d = ex[a.loc[both, 'ri'].values] - ex[b.loc[both, 'ri'].values]
        kk_ = kk[both.values]
        Dd = pd.DataFrame(d, columns=GN); Dd['source'] = [q[0] for q in kk_]; Dd['patient'] = [q[1] for q in kk_]
        Y = Dd.groupby(['source', 'patient']).median()
        for g in GN:
            v = Y[g].dropna()
            if len(v) < 5: continue
            s = v.groupby(level=0).median()
            pv = wilcoxon(v, method='approx').pvalue if (v != 0).any() else 1.
            out.append([c, g, len(v), len(s), float(v.median()), (s > 0).mean(), pv])
    o_ = pd.DataFrame(out, columns='cluster gene patients sources median_log2fc positive_sources p'.split())
    if len(o_):
        o_['FDR'] = multipletests(o_.p, method='fdr_bh')[1]
        o_['up'] = (o_.FDR < .05) & (o_.median_log2fc >= 1) & (o_.sources >= 3) & (o_.positive_sources >= .75)
        o_['down'] = (o_.FDR < .05) & (o_.median_log2fc <= -1) & (o_.sources >= 3) & (o_.positive_sources <= .25)
    return o_

# 3. ambient: per subcluster x unit CP10k vs same-unit T and Mac
def cp10k(p): x = X[p].multiply(1e4 / co.umi.values[CR[p]][:, None]).tocsr(); return x
GRP_T = np.flatnonzero(CG == 'T'); GRP_M = np.flatnonzero(CG == 'Mac')
UT = units[CR[GRP_T]]; UM = units[CR[GRP_M]]
amb_idx = [gi[g] for g in rules['ambient_genes'] if g in gi]
def ambient(rows, y):
    out = []
    for c in np.unique(y[y >= 0]):
        r = rows[y == c]; uc = units[r]
        for u in np.unique(uc):
            pc = rowpos(r[uc == u]); pt = GRP_T[UT == u]; pm = GRP_M[UM == u]
            if len(pc) < 20 or len(pt) < 50 or len(pm) < 20: continue
            mc, mt, mm = [np.asarray(cp10k(q)[:, amb_idx].mean(0)).ravel() for q in (pc, pt, pm)]
            ok = AV[pc[0], amb_idx]
            ex = np.clip((mc - mt) / np.where(np.abs(mm - mt) > 1e-6, mm - mt, np.nan), -1, 2)
            for g, a, b, d, e_, k_ in zip(np.array(GN)[amb_idx], mc, mt, mm, ex, ok):
                if k_: out.append([c, u, src[r[uc == u][0]], g, a, b, d, e_])
    A = pd.DataFrame(out, columns='cluster unit source gene dc_cp10k t_cp10k mac_cp10k excess'.split())
    S = A.groupby(['cluster', 'gene']).agg(units=('unit', 'nunique'), sources=('source', 'nunique'), excess_median=('excess', 'median'),
                                          dc_cp10k=('dc_cp10k', 'median'), t_cp10k=('t_cp10k', 'median'), mac_cp10k=('mac_cp10k', 'median')).reset_index()
    return S

def decide(T, amb):
    out = {}
    for c, g in T.groupby('cluster'):
        up = set(g.gene[g.up]); dn = set(g.gene[g.down])
        n_up = lambda k: len(up & set(P[k])); n_dn = lambda k: len(dn & set(P[k]))
        flags = [s for s in ('CD1A', 'AS_DC', 'ISG', 'IL1B', 'Cycle') if n_up(s) >= 2]
        c1q = amb[(amb.cluster == c) & amb.gene.isin(['C1QA', 'C1QB', 'C1QC'])].excess_median.median() if len(amb) else np.nan
        origin = ''
        if any(n_up(s) >= 2 for s in ('T_contam', 'B_contam', 'Epi_contam')): d = 'Doublet_like'
        elif n_up('mregDC') >= 3:
            d = 'mregDC'; origin = 'cDC1' if n_up('cDC1_core') >= 2 else ('cDC2' if n_dn('cDC2_core') == 0 else 'unassigned')
        elif len(up & {'C1QA', 'C1QB', 'C1QC'}) >= 2 and n_dn('cDC2_core') >= 2 and c1q > .5: d = 'Mac_overlap'
        elif n_up('Mono') >= 2 and n_dn('cDC2_core') >= 2: d = 'Mono_overlap'
        elif n_up('DC3') >= 2 and n_dn('cDC2_core') == 0: d = 'DC3_like'
        else: d = 'cDC2'
        out[c] = dict(decision=d, origin=origin, flags=','.join(flags), c1q_excess=c1q,
                      up=','.join(sorted(up)), down=','.join(sorted(dn)))
    return pd.DataFrame(out).T

# 4. evaluate eligible settings
rows_scope = IXD[scope]
elig = grid[(grid.median_J >= .75) & (grid.min_size >= 30)].copy()
print('eligible settings', len(elig), flush=True)
DEC, CAT, SENS = {}, {}, []
for r in elig.itertuples():
    y = LAB[r.embedding, r.k, r.resolution]
    pred, share = transfer(y)
    yt = np.where(share >= .6, pred, -1)
    T = pseudobulk_tests(rows_scope, yt, ['train'])
    A = ambient(rows_scope[co.split.values[rows_scope] == 'train'], yt[co.split.values[rows_scope] == 'train'])
    d = decide(T, A); DEC[r.embedding, r.k, r.resolution] = (d, T, A)
    CAT[r.Index] = set(d.decision)
    # sensitivity (added after the first run, labels unaffected): comparator excludes clusters decided mregDC
    mreg = [c for c in d.index if d.decision[c] == 'mregDC']
    T2 = pseudobulk_tests(rows_scope, yt, ['train'], mreg) if mreg else T
    d2 = decide(T2, A) if len(T2) else pd.DataFrame({'decision': []})
    SENS.append([r.embedding, r.k, r.resolution, r.clusters, ','.join(f'{a}:{b}' for a, b in d.decision.value_counts().items()),
                 ','.join(f'{a}:{b}' for a, b in d2.decision.value_counts().items())])
    print(r.embedding, r.k, r.resolution, r.clusters, dict(d.decision.value_counts()), '| excl mregDC:', dict(d2.decision.value_counts()), flush=True)
elig['categories'] = [','.join(sorted(CAT[i])) for i in elig.index]
target = set().union(*CAT.values())
elig['n_cat'] = [len(CAT[i] & target) for i in elig.index]
pick = elig.sort_values(['n_cat', 'clusters', 'embedding', 'resolution'], ascending=[False, True, False, True]).iloc[0]
key = (pick.embedding, int(pick.k), float(pick.resolution))
d, T, A = DEC[key]
print('chosen', key, 'target categories', target, flush=True)
grid.merge(elig[['embedding', 'k', 'resolution', 'categories']], how='left').to_csv('dc_grid.tsv', sep='\t', index=False)
pd.DataFrame(SENS, columns=['embedding', 'k', 'resolution', 'clusters', 'decisions', 'decisions_excluding_mregDC']).to_csv('dc_decision_sensitivity.tsv', sep='\t', index=False)
T.to_csv('dc_paired_train.tsv', sep='\t', index=False); A.to_csv('dc_ambient.tsv', sep='\t', index=False)

# 5. names, tiers, cluster table
y = LAB[key]; Jc = np.array(pick.cluster_J)
other = 'Harmony3000' if key[0] == 'scVI' else 'scVI'
om = np.max([jac(y, LAB[other, key[1], rr]) for rr in RES], 0)
NAME = {'cDC2': 'DC.cDC2', 'DC3_like': 'DC.DC3_like', 'mregDC': 'DC.mregDC', 'Mono_overlap': 'Myeloid.DC', 'Mac_overlap': 'Myeloid.DC', 'Doublet_like': 'Myeloid.DC'}
cl = d.reindex(range(y.max() + 1)).fillna({'decision': 'untested'})
cl['name'] = cl.decision.map(NAME).fillna('Myeloid.DC')
cl['n_ref'] = np.bincount(y); cl['J'] = Jc; cl['other_embedding_J'] = om
cl['sources'] = [len(np.unique(src[RS[y == c]])) for c in cl.index]
cl['top_source'] = [pd.Series(src[RS[y == c]]).value_counts(normalize=True).iloc[0] for c in cl.index]
ident = cl.name.str.startswith('DC.')
cl['tier'] = np.select([ident & (cl.J >= .75) & (cl.sources >= 3) & (cl.other_embedding_J >= .5), ident & (cl.J >= .6) & (cl.sources >= 3)], ['high', 'medium'], 'parent')
cl.loc[(cl.decision == 'DC3_like') & (cl.tier == 'high'), 'tier'] = 'medium'
cl.index.name = 'cluster'; cl.to_csv('dc_clusters.tsv', sep='\t')
print(cl[['decision', 'origin', 'flags', 'name', 'tier', 'n_ref', 'J', 'other_embedding_J', 'sources', 'top_source', 'c1q_excess']].to_string(), flush=True)

# 6. per-cell transfer by name, gates
nm_ref = cl.name.values[y]; tier_c = cl.tier.values[y]
uname, ncode = np.unique(nm_ref, return_inverse=True)
pred, share = transfer(ncode)
lab = np.where(share >= .6, uname[pred.clip(0)], 'Myeloid.DC')
# tier of the winning name: best tier among the reference clusters carrying that name
rank = {'high': 2, 'medium': 1, 'parent': 0}
ntier = {u: max(cl.tier[cl.name == u], key=lambda q: rank[q]) for u in uname}
tier = np.where(share >= .6, [ntier[u] for u in lab], 'parent')
reason = np.where(share >= .6, 'pass', 'weak_vote')
# which decision for parent names
dec_ref = cl.decision.values[y]; ud, dcode = np.unique(dec_ref, return_inverse=True)
pd_, sd_ = transfer(dcode); dec = np.where(sd_ >= .6, ud[pd_.clip(0)], 'weak_vote')
reason = np.where((reason == 'pass') & np.isin(dec, ['Mono_overlap', 'Mac_overlap', 'Doublet_like']), np.char.lower(dec.astype(str)), reason)
p = rowpos(rows_scope); xc = X[p]
det = lambda prog: np.asarray((xc[:, [gi[g] for g in P[prog] if g in gi]] > 0).sum(1)).ravel()
g1 = np.isin(lab, ['DC.cDC2', 'DC.DC3_like']) & (det('cDC2_core') < 1)
g2 = (lab == 'DC.mregDC') & (det('mregDC') < 2)
weak = (g1 | g2) & (reason == 'pass')
reason = np.where(weak, 'weak_cell_evidence', reason)
tier = np.where(weak | ~np.char.startswith(lab.astype(str), 'DC.'), 'parent', tier)
lab = np.where(tier == 'parent', 'Myeloid.DC', lab)
ov = o.iloc[rows_scope]
keep = ov.DC_reason.isin(['qc', 'route_change', 'insufficient_data']).values
lab = np.where(keep, ov.DC_label.astype(str).values, lab); tier = np.where(keep, ov.DC_tier.astype(str).values, tier)
reason = np.where(keep, ov.DC_reason.astype(str).values, reason)
orig = cl.origin.reindex(range(y.max() + 1)).values[y]; uo, oc = np.unique(orig.astype(str), return_inverse=True)
po, so = transfer(oc); origin = np.where((lab == 'DC.mregDC') & (so >= .6), uo[po.clip(0)], '')
out = pd.DataFrame({'row': co.row.values[rows_scope], 'split': co.split.values[rows_scope], 'l2_label': co.l2_label.astype(str).values[rows_scope],
                    'v2d_label': ov.DC_label.astype(str).values, 'v2d_tier': ov.DC_tier.astype(str).values,
                    'dc_label': lab, 'dc_tier': tier, 'dc_reason': reason, 'dc_decision': dec, 'mreg_origin': origin, 'dc_share': share}, index=rows_scope)
out.to_pickle('dc_pilot_private.pkl')
assert out.index.is_unique and len(out) == len(scope)
assert not ((out.dc_tier.isin(['high', 'medium'])) & ~out.dc_label.str.startswith('DC.')).any()
assert not (o.qc.values[rows_scope] & out.dc_tier.isin(['high', 'medium'])).any()
summ = out.groupby(['dc_label', 'dc_tier']).agg(cells=('row', 'size'), sources=('row', lambda q: len(np.unique(src[q.index]))),
                                                 patients=('row', lambda q: len(np.unique(pat[q.index]))),
                                                 cancers=('row', lambda q: co.oncotree_code.iloc[q.index].nunique())).reset_index()
summ.to_csv('dc_label_support.tsv', sep='\t', index=False); print(summ.to_string())
pd.crosstab(out.v2d_label + '|' + out.v2d_tier, out.dc_label + '|' + out.dc_tier).to_csv('dc_migration.tsv', sep='\t')
pd.crosstab(out.dc_reason, out.dc_label).to_csv('dc_reasons.tsv', sep='\t'); print(pd.crosstab(out.dc_reason, out.dc_label))
pd.crosstab(out.l2_label, out.dc_label).to_csv('dc_vs_l2.tsv', sep='\t'); print(pd.crosstab(out.l2_label, out.dc_label))
mr = np.load(L / 'Myeloid/rows.npy'); hl = np.load(L / 'Myeloid/Harmony_leiden.npy')[:, 6]
ii = np.searchsorted(mr, out.row.values); okk = (ii < len(mr)) & (mr[ii.clip(0, len(mr) - 1)] == out.row.values)
old = np.where(okk, hl[ii.clip(0, len(mr) - 1)], -1)
oc_ = pd.crosstab(np.where(np.isin(old, [18, 28]), np.char.add('old2.0_', old.astype(str)), 'other'), out.dc_label); oc_.to_csv('dc_vs_old18_28.tsv', sep='\t'); print(oc_)
pd.crosstab(out.dc_label[out.dc_label == 'DC.mregDC'], out.mreg_origin[out.dc_label == 'DC.mregDC']).to_csv('dc_mreg_origin.tsv', sep='\t')

# 7. replication on held-out splits (decision clusters transferred by reference cluster)
pr, sh = transfer(y)
H = pseudobulk_tests(rows_scope, np.where(sh >= .6, pr, -1), ['source', 'patient'])
H.to_csv('dc_paired_heldout.tsv', sep='\t', index=False)
rep = T[T.up | T.down].merge(H, on=['cluster', 'gene'], how='left', suffixes=('', '_heldout'))
rep['same_direction'] = np.sign(rep.median_log2fc) == np.sign(rep.median_log2fc_heldout)
rep['replicated'] = rep.same_direction & (rep.FDR_heldout < .05)
rep.to_csv('dc_replication.tsv', sep='\t', index=False)
print(rep.groupby('cluster').agg(decisive=('gene', 'size'), tested=('p_heldout', lambda q: q.notna().sum()), same_dir=('same_direction', 'sum'), replicated=('replicated', 'sum')))

# 8. source hold-out re-clustering in frozen PCA, resolution matched to cluster count
av = np.load(C / 'availability.npy'); b = C / 'DC'
smp = np.load(b / 'sample.npy'); xs_all = sp.load_npz(b / 'sample.npz')
m = dict(np.load(b / 'model3000.npz')); h = m['h']
hold = co.split.values[smp] == 'source'
posh = smp[hold]; xs = xs_all[hold][:, h]
full = av[units[posh]][:, h].all(1); posh, xs = posh[full], xs[full]
inn = np.isin(posh, out.index); posh, xs = posh[inn], xs[inn]
lab_h = out.dc_decision.reindex(posh).values
e = np.log1p(xs.toarray().astype('f') * (1e4 / co.umi.values[posh])[:, None])
zz = ((e - m['mu']) / m['sd'] - m['center']) @ m['V'].T
jj = knn(zz, key[1]); target_n = y.max() + 1
best = min(((abs(leiden(jj, rr, 31).max() + 1 - target_n), rr) for rr in [.1, .2, .3, .4, .6, .8, 1., 1.5, 2.]))[1]
res_h = []
for seed in (1, 2, 3):
    yy = leiden(jj, best, seed)
    keepd = lab_h != 'weak_vote'
    res_h.append([seed, best, yy.max() + 1, keepd.sum(), len(np.unique(src[posh])), ari(lab_h[keepd], yy[keepd])] +
                 list(np.round(jac(lab_h[keepd], yy[keepd]), 3)))
cols = ['seed', 'resolution', 'clusters', 'cells', 'sources', 'ARI'] + list(np.unique(lab_h[lab_h != 'weak_vote']))
H2 = pd.DataFrame(res_h, columns=cols); H2.to_csv('dc_sourcehold.tsv', sep='\t', index=False); print(H2.to_string())
print('PASS dc_split')
