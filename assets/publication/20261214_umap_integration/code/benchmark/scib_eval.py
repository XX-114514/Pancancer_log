"""scIB (scib-metrics 0.5.6) on one shared stratified subset of R4-labelled TME cells; batch = source.
A) Benchmarker on embeddings: PCA (unintegrated), ComBat, Harmony, scVI.
B) Graph-level table for all five incl. BBKNN, same k for every method."""
import json, time, numpy as np, pandas as pd, anndata as ad
import scib_metrics as sm
from scib_metrics.benchmark import Benchmarker
from scib_metrics.nearest_neighbors import NeighborsResults, pynndescent
from common import *
t = time.time(); m = np.load(D / 'meta.npz'); sub = m['subset']
OUT = W / 'scib'; OUT.mkdir(exist_ok=True)
EMB = {'Unintegrated (PCA)': 'pca', 'ComBat': 'combat', 'Harmony': 'harmony', 'scVI': 'scvi'}
obs = pd.DataFrame({'source': pd.Categorical(m['source_cats'][m['source'][sub]]),
                    'parent': pd.Categorical(m['parents'][m['parent'][sub]]),
                    'identity': pd.Categorical(m['nodes'][m['node'][sub]])}, index=sub.astype(str))
a = ad.AnnData(obs=obs)
for lab, key in EMB.items():
    a.obsm[lab] = np.ascontiguousarray(np.load(D / f'X_{key}.npy', mmap_mode='r')[sub]).astype(np.float32)
print('loaded', a.n_obs, f'{time.time()-t:.0f}s', flush=True)

for level in ['parent', 'identity']:
    if (OUT / f'scib_{level}_scaled.tsv').exists():
        print(level, 'benchmarker cached', flush=True); continue
    bm = Benchmarker(a, batch_key='source', label_key=level, embedding_obsm_keys=list(EMB),
                     pre_integrated_embedding_obsm_key='Unintegrated (PCA)', n_jobs=32, progress_bar=False)
    bm.benchmark()
    bm.get_results(min_max_scale=False).to_csv(OUT / f'scib_{level}_unscaled.tsv', sep='\t')
    bm.get_results(min_max_scale=True).to_csv(OUT / f'scib_{level}_scaled.tsv', sep='\t')
    print(level, 'benchmarker done', f'{time.time()-t:.0f}s', flush=True)

# Graph-level metrics, identical k for all methods.
# Resumable: rows are checkpointed to graph_rows.jsonl (the first run's finished rows were recovered from its log).
CK = OUT / 'graph_rows.jsonl'
rows = [json.loads(l) for l in CK.read_text().splitlines() if l.strip()] if CK.exists() else []
done = {(r['method'], r['level']) for r in rows}
bb = np.load(D / 'bbknn_subset_knn.npz'); K = bb['indices'].shape[1]
graphs = {'BBKNN': NeighborsResults(indices=bb['indices'], distances=bb['distances'])}
for lab in EMB:
    if all((lab, l) in done for l in ['parent', 'identity']): continue
    graphs[lab] = pynndescent(a.obsm[lab], n_neighbors=K, random_state=0, n_jobs=32)
batches = a.obs['source'].cat.codes.to_numpy()
for meth, nn in graphs.items():
    for level in ['parent', 'identity']:
        if (meth, level) in done: continue
        y = a.obs[level].cat.codes.to_numpy()
        r = dict(method=meth, level=level, k=K - 1,
                 iLISI=float(sm.ilisi_knn(nn, batches)), kBET=float(sm.kbet_per_label(nn, batches, y)),
                 graph_connectivity=float(sm.graph_connectivity(nn, y)), cLISI=float(sm.clisi_knn(nn, y)))
        r.update({f'Leiden_{k}': float(v) for k, v in sm.nmi_ari_cluster_labels_leiden(nn, y, optimize_resolution=True, n_jobs=8).items()})
        r['Batch correction'] = np.mean([r['iLISI'], r['kBET'], r['graph_connectivity']])
        r['Bio conservation'] = np.mean([r['cLISI'], r['Leiden_nmi'], r['Leiden_ari']])
        r['Total'] = .4 * r['Batch correction'] + .6 * r['Bio conservation']
        rows.append(r); print(r, flush=True)
        with open(CK, 'a') as f: f.write(json.dumps({k: (float(v) if isinstance(v, np.floating) else v) for k, v in r.items()}) + '\n')
pd.DataFrame(rows).to_csv(OUT / 'graph_level_all_methods.tsv', sep='\t', index=False)
(OUT / 'scib_receipt.json').write_text(json.dumps(dict(subset=int(a.n_obs), sources=int(a.obs.source.nunique()),
    parents=int(a.obs.parent.nunique()), identities=int(a.obs.identity.nunique()), k_graph=int(K - 1),
    scib_metrics=sm.__version__, seconds=time.time() - t), indent=1))
print('all done', f'{time.time()-t:.0f}s')
