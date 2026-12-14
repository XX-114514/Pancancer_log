"""Cross-check every UMAP we drew against the frozen stores the preprint used."""
import json, hashlib, sys
from pathlib import Path
import numpy as np, zarr
R = Path('/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107')
PAL = R / 'umap_palette_20261213'; BM = R / 'integration_benchmark_20261213'
sys.path.insert(0, str(PAL / 'code')); import paper_palette as P
out = {}
gi = zarr.open(str(R / 'zarr/integration_v2.zarr'), 'r'); gt = zarr.open(str(R / 'zarr/tme_v1.zarr'), 'r')
def attrs(g, k):
    try: return dict(g[k].attrs)
    except Exception as e: return repr(e)
out['integration_v2_uns_keys'] = list(gi['uns'].keys()) if 'uns' in gi else None
out['tme_v1_uns_keys'] = list(gt['uns'].keys()) if 'uns' in gt else None
for name, g in [('integration_v2', gi), ('tme_v1', gt)]:
    u = g['uns'] if 'uns' in g else {}
    def walk(node, path, depth=0):
        if depth > 3: return
        if hasattr(node, 'keys'):
            if dict(node.attrs): out[path + '@attrs'] = dict(node.attrs)
            for kk in node.keys(): walk(node[kk], path + '/' + kk, depth + 1)
        else:
            if node.size <= 8: out[path] = node[...].tolist()
    for k in ['umap', 'neighbors', 'harmony', 'integration', 'pca', 'provenance']:
        if 'uns' in g and k in g['uns']: walk(g['uns'][k], f'{name}.uns.{k}')
    out[f'{name}.obsm'] = list(g['obsm'].keys())
xa = gi['obsm/X_umap'][:].astype(np.float32); xt = gt['obsm/X_umap'][:].astype(np.float32)
Z = np.load(PAL / 'data/umap_inputs_PRIVATE.npz')
out['palette.xy_atlas == integration_v2 X_umap'] = bool(np.array_equal(Z['xy_atlas'], xa))
out['palette.xy_tme == tme_v1 X_umap'] = bool(np.array_equal(Z['xy_tme'], xt))
emb = np.load(R / 'R4_preprint_20261120_v1/atlas/atlas_embedding_PRIVATE.npz')
rows = emb['native_rows']
out['preprint.xy == tme_v1 X_umap[rows] (exact)'] = bool(np.array_equal(emb['xy'].astype(np.float32), xt[rows]))
out['preprint.xy max abs diff'] = float(np.abs(emb['xy'].astype(np.float64) - xt[rows].astype(np.float64)).max())
node = Z['node']; out['palette identity cells'] = int((node >= 0).sum())
out['palette node codes == preprint node codes'] = bool(np.array_equal(node[rows], emb['node']))
out['palette nodes == preprint nodes'] = Z['nodes'].tolist() == emb['nodes'].tolist()
# numbering: preprint labels identity i as nodes.index(n)+1, nodes in preprint order
PAR = ['B', 'Plasma', 'CD4T', 'CD8T', 'ILC', 'Myeloid', 'Endothelial', 'Stromal']
ours = [n for p in PAR for n in P.IDENTITY if P.identity_parent(n) == p]
pre = emb['nodes'].tolist()
out['identity numbering identical to preprint'] = ours == pre
out['numbering mismatches'] = [(i + 1, a, b) for i, (a, b) in enumerate(zip(ours, pre)) if a != b]
# benchmark inputs
xh = np.load(BM / 'data/umap_harmony.npy', mmap_mode='r')
out['benchmark umap_harmony == integration_v2 X_umap'] = bool(np.array_equal(np.asarray(xh, np.float32), xa))
ph = gi['obsm/X_pca_harmony']; bh = np.load(BM / 'data/X_harmony.npy', mmap_mode='r')
idx = np.random.default_rng(0).choice(ph.shape[0], 200000, replace=False); idx.sort()
out['benchmark X_harmony == X_pca_harmony (200k rows)'] = bool(np.allclose(np.asarray(bh[idx], np.float64), ph.get_orthogonal_selection((idx, slice(None))).astype(np.float64), atol=1e-5))
pp = gi['obsm/X_pca']; bp = np.load(BM / 'data/X_pca.npy', mmap_mode='r')
out['benchmark X_pca == X_pca (200k rows)'] = bool(np.allclose(np.asarray(bp[idx], np.float64), pp.get_orthogonal_selection((idx, slice(None))).astype(np.float64), atol=1e-5))
m = np.load(BM / 'data/meta.npz')
lin_b = m['lineage_cats'][m['lineage']]; lin_p = Z['lineage_cats'][Z['lineage']]
out['benchmark lineage == palette lineage'] = bool((lin_b == lin_p).all())
src_b = m['source_cats'][m['source']]; src_p = Z['source_cats'][Z['source']]
out['benchmark source == palette source'] = bool((src_b == src_p).all())
can_b = m['cancer_cats'][m['cancer']]; can_p = Z['cancer_cats'][Z['cancer']]
out['benchmark cancer == palette cancer'] = bool((can_b == can_p).all())
hv = gi['var/selected_HVG'][:]; out['selected_HVG count'] = int(np.asarray(hv).astype(bool).sum())
ps = json.loads((BM / 'data/prep_summary.json').read_text()); out['prep_summary'] = ps
for k in ['pca', 'combat', 'harmony', 'bbknn', 'scvi']:
    a = np.load(BM / f'data/umap_{k}.npy', mmap_mode='r'); out[f'umap_{k} shape'] = list(a.shape)
print(json.dumps(out, indent=1, default=str))
