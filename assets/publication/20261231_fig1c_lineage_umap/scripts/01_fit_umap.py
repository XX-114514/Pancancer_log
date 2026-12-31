"""Display UMAP for lineages that have no stored UMAP in the space matching the current release. Display only: labels are never changed.
usage: 01_fit_umap.py atlas_T_NK|atlas_Myeloid|atlas_B_Plasma|ici_T_NK OUTDIR
atlas: compartment-level L2 Harmony (35 dims; embedding chosen on 2026-12-19 by a pre-specified scIB rule), all admitted v1.4 cells; k and min_dist as in the project's stored lineage UMAPs.
ici  : label-free, state-purified scVI identity latent (25 dims) in which the L4 v1 T/NK clusters were called; k and min_dist as in the stored ICI lineage UMAPs."""
import os, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, umap, pynndescent
R = Path(os.environ['PANCANCER_ROOT']); job, OUT = sys.argv[1], Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
SEED, CAP, KEEP_ALL = 20261231, 600_000, 2000
t0 = time.time(); say = lambda *a: print(job, round(time.time()-t0), 's', *a, flush=True)
if job.startswith('atlas_'):
    comp = {'T_NK': 'TNK', 'Myeloid': 'Myeloid', 'B_Plasma': 'BPlasma'}[job[6:]]; D = R/'atlas31_l2_fine_20261219'/comp
    rows = np.load(D/'rows.npy'); src = D/'Harmony.npy'; Z = np.load(src, mmap_mode='r'); assert len(Z) == len(rows)
    m = pd.read_pickle(R/'atlas31_v14_downstream_20261222/master_v14_private.pkl').set_index('row')
    m = m[m.l4_main_analysis.astype(bool)]; i = np.flatnonzero(np.isin(rows, m.index.values)); ids = rows[i]; key = m.cluster_key.astype(str).loc[ids].values; k = 30
    want = {'TNK': ('CD4T', 'CD8T', 'NKILC'), 'Myeloid': ('MonoMac', 'DC', 'Gran'), 'BPlasma': ('B', 'Plasma')}[comp]
    assert len(i) == m.group.astype(str).isin(want).sum(), 'latent does not cover every admitted cell'
else:
    P = R/'Pan-cancer/python/PanCancer/Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1'; D = P/'p1_3_tnk_identity/scvi_identity'
    src = D/'X_scVI_tnk_identity.npy'; Z = np.load(src, mmap_mode='r'); o = pd.read_csv(D/'cell_order_private.txt.gz', header=None)[0].astype(str); assert len(o) == len(Z)
    c = pd.read_csv(P/'ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz', sep='\t', usecols=['cell_id', 'group', 'cluster_key', 'l4_main_analysis'], dtype=str)
    c = c[c.group.eq('TNK') & c.l4_main_analysis.eq('1')].set_index('cell_id').cluster_key
    i = np.flatnonzero(o.isin(c.index).values); assert len(i) == len(c); key = c.loc[o.values[i]].values
    n = pd.Series(key).value_counts(); small = np.isin(key, n.index[n < KEEP_ALL]); rng = np.random.default_rng(SEED)
    big = np.flatnonzero(~small); j = np.sort(np.r_[np.flatnonzero(small), rng.choice(big, CAP-small.sum(), replace=False)]); i, key = i[j], key[j]; ids = o.values[i]; k = 15
X = np.ascontiguousarray(Z[i], dtype=np.float32); assert np.isfinite(X).all(); say('input', X.shape)
nn = pynndescent.NNDescent(X, n_neighbors=k, random_state=SEED, n_jobs=16, low_memory=True); idx, dist = nn.neighbor_graph; say('knn')
np.savez(OUT/f'{job}_knn.npz', idx=idx.astype(np.int32))
xy = umap.UMAP(n_neighbors=k, min_dist=.3, spread=1., metric='euclidean', init='spectral', random_state=SEED, precomputed_knn=(idx, dist, nn), low_memory=True, verbose=True).fit_transform(X)
assert np.isfinite(xy).all()
pd.DataFrame(dict(cell_id=ids, cluster_key=key, umap1=xy[:, 0].round(4), umap2=xy[:, 1].round(4))).to_csv(OUT/f'{job}.tsv.gz', sep='\t', index=False)
json.dump(dict(job=job, latent=str(src), latent_dims=int(X.shape[1]), cells_fitted=len(X), n_neighbors=k, min_dist=.3, spread=1., metric='euclidean', init='spectral', seed=SEED, umap=umap.__version__, pynndescent=pynndescent.__version__, seconds=round(time.time()-t0)), open(OUT/f'{job}.json', 'w'), indent=1)
say('PASS')
