"""scIB-style benchmark (Luecken et al. 2022, scib-metrics) of L2 embeddings on a source-stratified
subsample. Batch = source. Two independent label sets: CellTypist subtype from L1, and literature
marker-panel labels; each run only on cells carrying a label with >=50 cells in the subsample.
PCA (no integration) is the pre-integration reference. Raw (unscaled) metrics reported."""
from base2 import *
import anndata as ad
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection
c = sys.argv[1]; D = cdir(c)
obs = pd.read_pickle(D / 'obs.pkl'); rows = np.load(D / 'rows.npy'); n = len(rows)
ix = subsample(obs, cap=2000, total=100000)
embs = {k: load_emb(D, k, n)[ix] for k in EMB}
keep = np.ones(len(ix), bool)
if c == 'Myeloid':  # pilot arms: same methods on the 11,019 shared-gene HVG panel
    prow = np.load(PILOT / 'rows.npy')
    pos = np.searchsorted(prow, rows[ix]); pos = pos.clip(0, len(prow) - 1)
    keep = prow[pos] == rows[ix]
    for k in EMB:
        z = np.fromfile(PILOT / 'mnn.bin', dtype='<f4').reshape(-1, 35) if k == 'reducedMNN' else np.load(PILOT / f'{k}.npy')
        embs[k + '_sharedgenes'] = z[pos]
ix = ix[keep]; embs = {k: v[keep] for k, v in embs.items()}
o = obs.iloc[ix].copy()
S = panel_scores(c, D, o, ix)
o['panel_label'] = panel_label(S)
o['celltypist'] = o.subtype.fillna('').astype(str).replace('', 'unassigned').replace('nan', 'unassigned')
L1N = ['T','NK','B','Plasma','Monocyte','Macrophage','DC','pDC','Neutrophil','Mast','Endothelial','Fibroblast','Pericyte_SMC','Epithelial','Melanocytic','Glial','Neuroendocrine','Hepatocyte','Mesothelial','Erythroid','Platelet','unassigned']
if o.celltypist.ne('unassigned').sum() == 0:  # immune CellTypist model gives no subtype for stroma: use L1 lineage labels
    o['celltypist'] = [L1N[int(x)] for x in o.l1_label]
    print('celltypist label set empty; using L1 lineage labels instead', flush=True)
o['batch'] = o.source.astype(str)
res = []
for key in ['celltypist', 'panel_label']:
    vc = o[key].value_counts()
    ok = o[key].isin(vc.index[(vc >= 50)]) & o[key].ne('unassigned')
    v = ad.AnnData(np.zeros((ok.sum(), 1), 'f'), obs=o.loc[ok, ['batch', key]].astype('category'))
    for k, z in embs.items():
        v.obsm[k] = z[ok.values]
    print(key, 'cells', ok.sum(), 'labels', v.obs[key].nunique(), 'sources', v.obs.batch.nunique(), flush=True)
    bm = Benchmarker(v, batch_key='batch', label_key=key, embedding_obsm_keys=list(embs),
                     pre_integrated_embedding_obsm_key='PCA', n_jobs=4, progress_bar=False,
                     bio_conservation_metrics=BioConservation(nmi_ari_cluster_labels_leiden=False, nmi_ari_cluster_labels_kmeans=True),
                     batch_correction_metrics=BatchCorrection())
    bm.benchmark()
    t = bm.get_results(min_max_scale=False)
    t['label_set'] = key; t['cells'] = int(ok.sum()); t['labels'] = int(v.obs[key].nunique())
    res.append(t)
    print(t.to_string(), flush=True)
pd.concat(res).to_csv(D / 'bench_scib.tsv', sep='\t')
pd.crosstab(o.panel_label, o.celltypist).to_csv(D / 'bench_label_crosstab.tsv', sep='\t')
print('PASS bench', c)
