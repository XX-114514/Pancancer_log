"""Shared paths for the atlas31 L2 fine-annotation run. Execute from the v3.1 root."""
from pathlib import Path
import sys, json
W = Path(__file__).resolve().parent
O = Path(__import__('os').environ['PANCANCER_DATA4'] + '/atlas31_raw_v2_20261218')
PILOT = W.parent / 'atlas31_l2_myeloid_pilot_20261219'
L1 = W.parent / 'atlas31_l1_lineage_20261219'
AUDIT = W.parent / 'Pan-cancer/atlas31_platform_audit_20261219/source_platform_audit.tsv'
sys.path.insert(0, str(O))
from raw import a, path, symbols, sources, batch, np, pd, sp
COMPS = ['Myeloid', 'TNK', 'BPlasma', 'Stroma']
PANELS = json.loads((W / 'panels.json').read_text())
RES = [0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0]
EMB = ['PCA', 'Harmony', 'scVI', 'reducedMNN']
def cdir(c):
    p = W / c
    p.mkdir(exist_ok=True)
    return p
def panel_genes(c):
    return sorted({g for v in PANELS[c].values() for g in v})

STATE_PANELS = {'Prolif', 'ISG', 'Stress_HSP'}
def subsample(obs, cap=2500, total=150000, seed=31):
    """Source-stratified subsample: at most `cap` cells per source, scaled down to `total`."""
    rng = np.random.default_rng(seed)
    s = obs.source.values
    parts = [rng.choice(j, min(len(j), cap), replace=False) for v in np.unique(s) for j in [np.flatnonzero(s == v)]]
    ix = np.sort(np.concatenate(parts))
    if len(ix) > total:
        ix = np.sort(rng.choice(ix, total, replace=False))
    return ix
def load_emb(D, name, n=None):
    z = np.fromfile(D / 'reducedMNN.bin', dtype='<f4').reshape(-1, 35) if name == 'reducedMNN' else np.load(D / (name + '.npy'))
    assert np.isfinite(z).all() and (n is None or len(z) == n)
    return z
def panel_scores(c, D, obs, pos=None):
    """Per-cell literature panel score: mean over measured panel genes of clip(log1p(CP10k),0,3).
    Genes not in a unit's feature list are excluded for that cell (NaN-aware mean)."""
    M = sp.load_npz(D / 'counts_markers.npz').tocsr()
    if pos is not None: M = M[pos]
    assert M.shape[0] == len(obs)
    g = list(np.load(D / 'marker_genes.npy'))
    mm = np.load(D / 'marker_measured.npz')
    meas = pd.DataFrame(mm['measured'], index=mm['units'], columns=g).loc[obs.unit.values].values
    X = M.multiply(1e4 / obs.umi.values[:, None]).tocsr()
    X.data = np.log1p(X.data).clip(0, 3)
    X = X.toarray()
    X[~meas] = np.nan
    out = {}
    for k, genes in PANELS[c].items():
        j = [g.index(x) for x in genes]
        out[k] = np.nanmean(X[:, j], axis=1)
    return pd.DataFrame(out, index=obs.index)
def panel_label(S, min_score=0.3, min_gap=0.1):
    T = S[[k for k in S.columns if k not in STATE_PANELS]]
    v = T.fillna(-1).values
    o = np.argsort(-v, axis=1)
    top = v[np.arange(len(v)), o[:, 0]]; gap = top - v[np.arange(len(v)), o[:, 1]]
    lab = np.array(T.columns)[o[:, 0]]
    return np.where((top >= min_score) & (gap >= min_gap), lab, 'unassigned')
