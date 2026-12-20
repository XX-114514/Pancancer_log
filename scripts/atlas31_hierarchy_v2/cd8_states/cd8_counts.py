"""CD8 states step 1: raw counts of every gene in cd8_rules.json (identity panels, state programs, gate genes) for all
TNK-route rows. Reads first-pass caches read-only; writes cd8_counts.npz in cwd."""
import sys; sys.path.insert(0, '..')
from common_v2 import *
import scipy.sparse as sp
from multiprocessing import Pool
rules = json.load(open('cd8_rules.json'))
G = set()
for blk in ('identity_panels', 'state_programs', 'gates_extra_genes'):
    for k, v in rules[blk].items():
        if not k.startswith('_'): G |= set(v)
G = sorted(G)
genes = pd.Index(np.load(C / 'genes.npy'))
pos = genes.get_indexer(G)
print('missing from gene space:', [g for g, p in zip(G, pos) if p < 0])
G = [g for g, p in zip(G, pos) if p >= 0]; pos = pos[pos >= 0]
co = cohort(); av = np.load(C / 'availability.npy'); units = co.unit.values
want = (co.route.astype(str) == 'TNK').values
def fetch(i):
    rows = np.flatnonzero((units == i) & want)
    if not len(rows): return rows, None
    lo = np.searchsorted(units, i)
    with np.load(C / f'cache/{i}.npz') as z:
        x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=(len(z['rows']), len(genes)))
    return rows, x[rows - lo][:, pos]
if __name__ == '__main__':
    R, X = [], []
    with Pool(6) as pool:
        for rows, x in pool.imap(fetch, range(1139)):
            if x is None: continue
            R.append(rows); X.append(x)
    R = np.concatenate(R); X = sp.vstack(X, format='csr')
    assert (np.diff(R) > 0).all() and len(R) == want.sum()
    np.savez('cd8_counts.npz', rows=R, genes=np.array(G), unit_avail=av[:, pos],
             data=X.data, indices=X.indices, indptr=X.indptr, shape=X.shape)
    print('PASS cd8_counts', X.shape)
