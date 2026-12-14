"""Extract frozen UMAP coordinates + labels into one server-side npz.

No refit: integration_v2 X_umap (4,720,931) and tme_v1 X_umap (3,347,659)
are read as stored. Identity labels = R4 44-node view, rebuilt exactly as
R4_preprint_20261120_v1/code/prepare_atlas.py (asserted against its npz).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import zarr

ROOT = Path('/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107')
OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)


def col(g, k):
    o = g['obs'][k]
    if isinstance(o, zarr.hierarchy.Group):
        return pd.Categorical.from_codes(o['codes'][:], o['categories'][:]).astype(str)
    return o[:].astype(str)


gi = zarr.open(str(ROOT / 'zarr/integration_v2.zarr'), 'r')
gt = zarr.open(str(ROOT / 'zarr/tme_v1.zarr'), 'r')
ai = pd.Index(gi['obs/_index'][:]); at = pd.Index(gt['obs/_index'][:])
assert ai.is_unique and at.is_unique and len(ai) == 4720931 and len(at) == 3347659

xy_atlas = gi['obsm/X_umap'][:].astype(np.float32)
xy_tme = gt['obsm/X_umap'][:].astype(np.float32)
assert np.isfinite(xy_atlas).all() and np.isfinite(xy_tme).all()

# Atlas lineage: tme_v1 compartment for TME cells, 'Malignant' for the rest.
comp = col(gt, 'compartment')
pos = ai.get_indexer(at); assert (pos >= 0).all()
lineage = np.full(len(ai), 'Malignant', dtype=object); lineage[pos] = comp
cancer = col(gi, 'analysis_main')
source = col(gi, 'source')

# R4 44-identity view on tme_v1 rows (reuse frozen npz; verify against tme axis).
emb = np.load(ROOT / 'R4_preprint_20261120_v1/atlas/atlas_embedding_PRIVATE.npz')
nodes = emb['nodes'].tolist(); rows = emb['native_rows']
assert len(nodes) == 44 and len(rows) == 1974309
assert np.allclose(emb['xy'], xy_tme[rows])
node = np.full(len(at), -1, np.int16); node[rows] = emb['node']

def codes(values):
    cats = sorted(pd.unique(values))
    return pd.Categorical(values, categories=cats).codes.astype(np.int16), cats

lc, lcats = codes(lineage); cc, ccats = codes(cancer); sc, scats = codes(source)
tcc, tccats = codes(comp)
np.savez(OUT / 'umap_inputs_PRIVATE.npz', xy_atlas=xy_atlas, lineage=lc, cancer=cc, source=sc,
         xy_tme=xy_tme, node=node, tme_comp=tcc,
         lineage_cats=np.array(lcats), cancer_cats=np.array(ccats), source_cats=np.array(scats),
         tme_comp_cats=np.array(tccats), nodes=np.array(nodes))
summary = {'atlas_cells': len(ai), 'tme_cells': len(at), 'identity_cells': int((node >= 0).sum()),
           'lineage': pd.Series(lineage).value_counts().to_dict(),
           'cancers': pd.Series(cancer).value_counts().to_dict(), 'sources': len(scats)}
(OUT / 'extract_summary.json').write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
