# 4. Batch integration and benchmarking

Goal: choose the batch variable and the method from evidence on your own cells, and know how to read the metrics.

## Recipe that was adopted

| Step | Setting |
|---|---|
| Cells | Non-malignant cells (see stage 3). An all-cell run is useful only as an overview |
| Genes | 4,000 HVGs: `seurat_v3` per source on raw counts of commonly measured genes, 6,500 candidates, technical genes removed (MALAT1, MT-, RPS/RPL, haemoglobin, ERCC) |
| Normalisation | `normalize_total(1e4)`, `log1p` on ambient-corrected counts |
| PCA | 50 PCs, centred, ARPACK, no scaling |
| Harmony | batch = source, theta 2, lambda 1, up to 20 iterations |
| Graph and embedding | 15-NN on the Harmony PCs; UMAP `min_dist` 0.3 |

```python
import harmonypy as hm, numpy as np, pandas as pd, scanpy as sc

sc.pp.pca(B, n_comps=50, zero_center=True, svd_solver='arpack', random_state=seed)
ho = hm.run_harmony(data_mat=np.asarray(B.obsm['X_pca'], np.float64),
                    meta_data=pd.DataFrame({'source': B.obs['source'].values}),
                    vars_use=['source'], theta=2.0, lamb=1.0, max_iter_harmony=20, random_state=seed)
Z = np.asarray(ho.Z_corr)
B.obsm['X_pca_harmony'] = (Z.T if Z.shape[0] == 50 else Z).astype(np.float32)
sc.pp.neighbors(B, n_neighbors=15, use_rep='X_pca_harmony', random_state=seed)
```

The orientation check on `Z_corr` is needed because harmonypy versions differ in whether they return PCs x cells or cells x PCs. Record the harmonypy version.

On the full 3.35M-cell object this recipe moved the median source iLISI from 3.02 to 12.82 and the same-source neighbour fraction from 0.483 to 0.067, compared with the earlier source-plus-sample run. Clusters of 2,000 cells or more with at least 80% from one source fell from 31 (652,715 cells) to 5 (29,453 cells).

## Choosing the batch variable

Test at least source alone and sample alone. Do not assume that more covariates correct more.

| Variable | Harmony | scVI |
|---|---|---|
| Source | Best overall (same-source fraction 0.154) | Weaker (0.335) |
| Sample or library | Not tested alone | Better than source (0.212) |
| Source and sample together | Almost no mixing (0.602, unintegrated is 0.628) | Not tested |

Chemistry (3', 5', BD, Singleron, Drop-seq) is nested within source here, so correcting by source covers it. Check it afterwards with LISI on the chemistry label. A design that corrects only for technology, as some published atlases do, assumes few laboratories; with 70 sources from different laboratories it was not enough.

Source-level correction leaves within-source sample effects. They show up later as clusters dominated by one sample; see the rule in [05-annotation.md](05-annotation.md).

## Running your own benchmark

1. **One shared subsample for every method.** 300,000 cells was enough to separate methods and small enough for all of them. Store raw HVG counts (for scVI), log-normalised values, and the full-data PCA restricted to the subsample.
2. **Labels that do not come from any embedding.** Score marker sets per cell from expression only, at a coarse and a fine level, and mark cells without a clear winner as ambiguous. Labels taken from clusters of one method's embedding favour that method.
3. **Run the candidates.** Harmony (one or two variable choices), scVI (source, sample), Scanorama, ComBat, BBKNN. Record wall time and hardware.
4. **Graph metrics for every method**, computed on each method's own 15-NN graph:
   - weighted same-source and same-sample neighbour fraction;
   - source iLISI from the neighbour weights;
   - label purity among confident cells, coarse and fine;
   - graph connectivity per coarse label (share of a label's cells in its largest connected component).
5. **scib-metrics Benchmarker for embedding methods**, on about 100,000 cells with a confident coarse label, batch = source, label = coarse label. Graph-only methods such as BBKNN cannot be scored here, which is why step 4 exists.
6. **Read by compartment.** Report mixing separately for T/NK, B/plasma, myeloid, stromal, endothelial and remaining epithelial cells. A good global median can hide an unmixed compartment.

## Should you use scIB?

Yes, as one input.

- It gives a standard, comparable panel and separates batch removal from biological conservation.
- The total did not separate the leading methods: 0.661, 0.633 and 0.632 for Harmony, Scanorama and ComBat, although their same-source neighbour fractions were 0.154, 0.375 and 0.489.
- Its sub-scores disagreed in informative ways. Scanorama had the highest biological conservation (0.770) and lower batch correction (0.430); Harmony had 0.733 and 0.555.
- Batch metrics reward over-mixing. Always read them next to label purity or another conservation measure.
- It needs labels. With no trusted annotation yet, expression-only marker labels are the least circular option.
- It runs on a subsample. Full-atlas scoring is not practical.

Decide the selection rule before looking at results, for example: lowest same-source neighbour fraction among methods whose fine-label purity is within 0.05 of unintegrated.

## Reading the table

| Pattern | Meaning |
|---|---|
| Mixing improves, purity drops slightly | Expected. Harmony lost 0.037 fine-label purity for a fourfold drop in same-source neighbours |
| Mixing near perfect, purity drops clearly | Over-correction. BBKNN reached 0.014 same-source and 0.633 purity |
| Mixing unchanged from unintegrated | Wrong batch variable or correction not applied |
| One compartment stays unmixed | Residual malignant or tissue-specific cells there; inspect before increasing strength |

## Harmony convergence

harmonypy's default tolerances stop early (2 to 4 iterations in the case study). Forcing all 20 iterations changed source LISI by less than 0.1 and did not improve clustering stability. Keeping the defaults was reasonable; record which setting was used, because methods text and code can drift apart.

## Cost

Subsample of 300,000 cells: Harmony 55 to 85 s, ComBat about 4.5 min, BBKNN about 5 min, scVI about 23 to 25 min on a GPU. The full 4.7M-cell integration (HVG passes, PCA, Harmony, neighbours, UMAP, writing) took about 7 hours with a peak of about 66 GB.

## After integration

- The UMAP is for reading structure. Quantify mixing on the embedding or graph.
- Corrected PCs are not expression. Use counts for markers and differential expression.
- A new embedding does not replace earlier frozen results; keep pointers so older labels can be read back per cell.
