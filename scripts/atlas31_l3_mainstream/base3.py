"""Shared paths for the atlas31 L3 (mainstream marker-named) run, ADR-0006. Execute from the v3.1 root via launch.sh.
Copied from the L2 base2.py; groups are sub-lineages instead of compartments."""
from pathlib import Path
import sys, json
W = Path(__file__).resolve().parent
O = Path('<PANCANCER_DATA4>/atlas31_raw_v2_20261218')
L2 = W.parent / 'atlas31_l2_fine_20261219'
PILOT = W.parent / 'atlas31_l2_myeloid_pilot_20261219'
L1 = W.parent / 'atlas31_l1_lineage_20261219'
AUDIT = W.parent / 'Pan-cancer/atlas31_platform_audit_20261219/source_platform_audit.tsv'
sys.path.insert(0, str(O))
from raw import a, path, symbols, sources, batch, np, pd, sp
COMPS = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
PARENT = {'CD4T': 'TNK', 'CD8T': 'TNK', 'NKILC': 'TNK', 'MonoMac': 'Myeloid', 'DC': 'Myeloid', 'Gran': 'Myeloid',
          'B': 'BPlasma', 'Plasma': 'BPlasma', 'FibMural': 'Stroma', 'EC': 'Stroma'}
_L2P = json.loads((L2 / 'panels.json').read_text())
EXTRA = json.loads((W / 'panels_extra.json').read_text())
PANELS = {g: {**_L2P[PARENT[g]], **EXTRA.get(g, {})} for g in COMPS}
RES = [0.4, 0.8, 1.2, 1.6, 2.0, 3.0]
EMB = ['Harmony']
def cdir(c):
    p = W / c
    p.mkdir(exist_ok=True)
    return p
def panel_genes(c):
    return sorted({g for v in PANELS[c].values() for g in v})
STATE_PANELS = {'Prolif', 'ISG', 'Stress_HSP'}
def load_emb(D, name, n=None):
    z = np.load(D / (name + '.npy'))
    assert np.isfinite(z).all() and (n is None or len(z) == n)
    return z
def panel_scores(c, D, obs, pos=None):
    M = sp.load_npz(D / 'counts_markers.npz').tocsr()
    if pos is not None: M = M[pos]
    assert M.shape[0] == len(obs)
    g = list(np.load(D / 'marker_genes.npy'))
    mm = np.load(D / 'marker_measured.npz')
    meas = pd.DataFrame(mm['measured'], index=mm['units'], columns=g).loc[obs.unit.values].values
    X = M.multiply(1e4 / obs.umi.values[:, None]).tocsr()
    X.data = np.log1p(X.data).clip(0, 3)
    X = X.toarray(); X[~meas] = np.nan
    out = {}
    for k, genes in PANELS[c].items():
        j = [g.index(x) for x in genes]
        out[k] = np.nanmean(X[:, j], axis=1)
    return pd.DataFrame(out, index=obs.index)
