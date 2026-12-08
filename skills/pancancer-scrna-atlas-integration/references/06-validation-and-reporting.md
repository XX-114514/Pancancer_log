# 6. Validation and reporting

Goal: make each stage checkable by someone who did not run it.

## Read-back checks on every store

Run these from a separate script that only reads the output.

| Check | Expectation |
|---|---|
| Cell IDs | All unique |
| `layers['counts']` | Integers; per-source cell numbers and total-count sums equal the input shards |
| Shapes | `X`, layers and every `obsm` entry agree with `obs` and `var` |
| Embeddings | All values finite |
| HVG flag | Exactly the intended number of genes selected |
| Cell order | Order in the store equals the order used to compute the embeddings |
| Measured mask | genes x sources, column order recorded |
| Cross-source duplicates | Zero identical full-profile fingerprints |

Keep the result as a small JSON next to the store.

## Mixing checks that are cheap to repeat

- Subsample 200,000 cells, build a k-NN graph on the corrected embedding, and report the same-source neighbour fraction and LISI by coarse compartment, before and after correction.
- List clusters above a size cut-off that are 80% or more from one source, and clusters that are 70% or more from one sample.
- Compare against the expectation under random mixing, which depends on the number and size of sources (about 0.02 to 0.04 in the case study).

## Composition tables

One table each for cells, units, patients and sources by: ingest batch, cancer type, OncoTree code, sampling site, treatment status, fresh/frozen, technology, capture scope, QC flag, and source. Publish them with the atlas description.

State the limits next to the numbers:

- which cancer types have one source;
- how many cells have unknown treatment or preservation status;
- that patient keys are unique within a source only;
- which cells went through inherited rather than uniform QC.

## What to record per run

- Code commit and whether the working tree was clean, written as the first line of the job log and into `uns`.
- Random seeds. Use a different, recorded seed per stage.
- Package versions (at least scanpy, anndata, zarr, harmonypy, numpy), and the R packages used for ambient correction and CNV.
- Cell and gene filters with per-source counts before and after.
- Wall time, peak memory, node type.
- Failures and reruns. Keep the failed attempt in the record and give the rerun a new identifier.

Store the recipe as text in `uns`, for example:

```python
uns = {'schema': 'atlas_integration_v2', 'code_commit': commit, 'seed': str(seed),
       'X': 'log1p(normalize_total 1e4) of ambient-corrected counts',
       'hvg': 'seurat_v3 per source on raw counts of common genes; 6500 candidates -> 4000 non-technical',
       'pca': '50 PCs, centred, ARPACK, no scaling',
       'harmony': 'batch=source, theta 2, lambda 1, max_iter 20',
       'graph': '15-NN on X_pca_harmony; UMAP default',
       'cell_filter': 'ambient correction done and contamination < 0.5'}
```

## Separating kinds of statement

In the atlas description, keep apart:

- observed results with a file or log behind them;
- interpretation;
- decisions taken by the analyst (inclusion rules, what to do with uncertain or low-depth cells);
- known unresolved issues.

Readers of a public atlas need the third and fourth lists as much as the first.

## Versioning

- A new integration is a new versioned store. Do not overwrite the previous one.
- Keep `origin_store` and `origin_native_row` so labels and embeddings from earlier versions can be joined back per cell.
- Annotation labels are versioned separately from the embedding. Mark working labels as working until stability has been assessed.

## What stays out of a public repository

Patient-level rows, expression matrices, credentials, host names and absolute paths. Publish code, aggregate tables, method descriptions and logical path variables.
