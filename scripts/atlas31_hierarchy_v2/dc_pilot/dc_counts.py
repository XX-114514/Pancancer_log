"""DC pilot step 1: raw counts of the rule genes (dc_rules.json) for every DC-branch row, plus same-unit background
rows: T cells (v2d fine label in TNK.CD4_T/CD8_T or their children, high/medium; <=300 per unit) and Mac-branch
non-QC rows (<=300 per unit). Reads first-pass caches read-only; writes dc_counts.npz in cwd."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
import scipy.sparse as sp
from multiprocessing import Pool
rules = json.load(open('dc_rules.json'))
G = sorted(set(sum(rules['programs'].values(), [])) | set(rules['ambient_genes']))
genes = pd.Index(np.load(C / 'genes.npy'))
pos = genes.get_indexer(G)
missing = [g for g, p in zip(G, pos) if p < 0]
print('missing from gene space:', missing)
G = [g for g, p in zip(G, pos) if p >= 0]; pos = pos[pos >= 0]
co = cohort(); av = np.load(C / 'availability.npy')
o = pd.read_pickle('../v2d/hierarchy_v2_private.pkl')
lab = o.fine_label.astype(str).values; tier = o.fine_tier.astype(str).values
qc = co.l2_label.astype(str).str.startswith('QC_').values
tcell = pd.Series(lab).str.match(r'^(TNK\.CD4_T|TNK\.CD8_T|CD4\.|CD8\.)').values & np.isin(tier, ['high', 'medium'])
dc = np.zeros(len(co), bool); dc[np.load(C / 'DC/all.npy')] = True
mac = np.zeros(len(co), bool); mac[np.load(C / 'Mac/all.npy')] = True; mac &= ~qc
rng = np.random.default_rng(20261220)
grp = np.full(len(co), '', object); grp[dc] = 'DC'
for name, m in (('T', tcell & ~dc), ('Mac', mac & ~dc)):
    for u, ix in pd.Series(np.flatnonzero(m)).groupby(co.unit.values[m]):
        ix = ix.values
        grp[rng.choice(ix, min(300, len(ix)), replace=False)] = name
units = co.unit.values
def fetch(i):
    rows = np.flatnonzero((units == i) & (grp != ''))
    if not len(rows): return i, rows, None
    lo = np.searchsorted(units, i)
    with np.load(C / f'cache/{i}.npz') as z:
        x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=(len(z['rows']), len(genes)))
    return i, rows, x[rows - lo][:, pos]
if __name__ == '__main__':
    R, X = [], []
    with Pool(6) as pool:
        for j, (i, rows, x) in enumerate(pool.imap(fetch, range(1139))):
            if x is None: continue
            R.append(rows); X.append(x)
    R = np.concatenate(R); X = sp.vstack(X, format='csr')
    assert (np.diff(R) > 0).all()
    np.savez('dc_counts.npz', rows=R, group=grp[R].astype(str), genes=np.array(G), avail=av[units[R]][:, pos],
             data=X.data, indices=X.indices, indptr=X.indptr, shape=X.shape)
    print(pd.Series(grp[R]).value_counts()); print('PASS dc_counts', X.shape)
