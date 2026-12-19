"""Reference PCA on lineage-specific HVGs (same design as the myeloid pilot): log1p CP10k by total
UMI, per-source balanced reference (<=2000 cells/source), z-scored with sd floor 0.2, 35 PCs, project all."""
from base2 import *
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits
c = sys.argv[1]; D = cdir(c)
x = sp.load_npz(D / 'counts_hvg.npz')
obs = pd.read_pickle(D / 'obs.pkl')
assert x.shape[0] == len(obs)
rng = np.random.default_rng(31)
s = obs.source.values
ref = np.sort(np.concatenate([rng.choice(j, min(len(j), 2000), replace=False)
                              for v in np.unique(s) for j in [np.flatnonzero(s == v)] if len(j) >= 100]))
x.data *= np.repeat(1e4 / obs.umi.values, np.diff(x.indptr))
np.log1p(x.data, out=x.data)
z = x[ref].toarray()
mu = z.mean(0); sd = z.std(0).clip(.2)
with threadpool_limits(limits=8):
    fit = PCA(n_components=35, svd_solver='randomized', random_state=31).fit((z - mu) / sd)
w = fit.components_.T / sd[:, None]
pc = np.asarray(x @ w - (mu / sd + fit.mean_) @ fit.components_.T, dtype='f')
assert np.isfinite(pc).all()
np.savez(D / 'loadings.npz', mu=mu, sd=sd, center=fit.mean_, w=w, ref=ref, var_ratio=fit.explained_variance_ratio_)
np.save(D / 'PCA.npy', pc)
pc.astype('<f4').tofile(D / 'pc.bin')
np.savetxt(D / 'source.txt', s, fmt='%d')
print('PASS PCA', c, pc.shape, 'ref', len(ref), 'var explained', round(float(fit.explained_variance_ratio_.sum()), 3))
