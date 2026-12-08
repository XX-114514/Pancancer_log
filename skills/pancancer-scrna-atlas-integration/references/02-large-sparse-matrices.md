# 2. Large sparse matrices

Goal: get from per-source files to one on-disk store of millions of cells without loading it all, and without losing track of which genes each source measured.

Scale in the case study: 4,720,931 cells by 99,071 gene symbols after an outer join; 12,563 genes measured in all 72 sources. Peak memory for the whole integration step was about 66 GB.

## Layout

```text
shards/<source>.h5ad      one per source, X = raw integer counts (CSR)
decontx/<source>.h5ad     X = ambient-corrected counts, layers['counts'] = raw
atlas.zarr                concatenated on disk; X = log1p-normalised, layers counts / decontx, obsm embeddings
```

One shard per source is the unit of work for ingest, QC, ambient correction and HVG ranking. A failed source is rerun alone.

## Gene axis

- Key genes by symbol. Sum duplicate symbols within a source. Sum in int64, check the result fits int32, then store int32.
- Drop non-RNA features (antibody tags, hashtags) and keep a table of what was dropped.
- Keep only the genes each source measured in its shard. Do not pad with zeros.
- After the outer join, store a boolean genes x sources matrix in `varm['measured_in_source']`, plus `var['n_sources_measured']` and `var['measured_in_all_sources']`.

A gene that a source did not measure is a structural zero in the joined matrix. Consequences:

- HVG selection uses only genes measured in every source.
- Single-gene comparisons across sources use only commonly measured genes.
- Detection rates are computed among cells whose source measured the gene.

## Two-pass HVG and embedding without co-loading sources

Pass 1 ranks genes per source. Pass 2 normalises each source, writes its shard, and keeps only the HVG columns in memory.

```python
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc

# pass 1: per-source seurat_v3 ranks on raw counts of the common genes
ranks = {}
for f, s in zip(files, sources):
    a = ad.read_h5ad(f)
    b = ad.AnnData(X=a.layers['counts'][:, a.var_names.get_indexer(common)].astype(np.float32),
                   var=pd.DataFrame(index=common))
    sc.pp.highly_variable_genes(b, n_top_genes=6500, flavor='seurat_v3')
    ranks[s] = b.var['highly_variable_rank'].values.astype(float)
    del a, b
R = pd.DataFrame(ranks, index=common)
hv = pd.DataFrame({'rank': np.nanmedian(R.values, axis=1), 'nbatches': R.notna().sum(1).values}, index=common)
```

Combine as scanpy's `batch_key` does (number of batches in which the gene is in the top n, then median rank), drop technical genes, keep the top 4,000. Then in pass 2 collect `a[:, selected].X` per source and `sp.vstack` them: 4.7M cells by 4,000 genes is small enough for PCA.

`seurat_v3` can fail with a singular loess fit when a source or lineage pool has few cells. Merge small sources into one HVG batch (start at a minimum of 200 cells, double until it fits) and log the threshold used.

## Concatenating on disk

```python
from anndata.experimental import concat_on_disk
concat_on_disk([f'{out}/shards/{s}.h5ad' for s in sources], f'{out}/atlas.zarr',
               join='outer', max_loaded_elems=200_000_000)
```

Afterwards assert that the cell order in the store equals the order of the in-memory embedding before writing `obsm`. Then add `var` columns and `uns`, and consolidate metadata.

## Operations that densify

| Operation | Problem | Alternative |
|---|---|---|
| `sc.pp.scale` on all genes | Dense cells x genes | Centred ARPACK PCA on the sparse HVG matrix, no scaling; or scale only the HVG block |
| `regress_out` with sample dummies | Over a thousand dummy columns on millions of cells | Subtract the per-sample mean of each gene (equivalent to joint OLS with the continuous covariates by Frisch-Waugh), then regress the continuous covariates |
| `.toarray()` for per-gene statistics | Dense | Use sparse column sums and counts of nonzeros |
| Reading the whole store to plot | Unnecessary | Read `obs` and `obsm` only with `anndata.io.read_elem` |

After centring for PCA, free the expression matrix before building the neighbour graph: the graph only needs the embedding.

## Zarr chunking and file counts

Default chunking produced 319,665 files for the integrated store. Rewriting the data arrays with chunks of 4,194,304 elements (about 16 MiB) reduced it to 16,164 files with identical values. Do this before copying to a filesystem with an inode quota or slow small-file performance.

Verify a rechunked store value by value against the original before deleting the original.

## Memory and scheduling

Measure, then request. In the case study the integration job asked for 480 GB and used about 66 GB; per-lineage annotation jobs asked for 480 GB and peaked at 15 to 111 GB, which made three of them queue behind a per-user memory quota. Requests of about 1.5 times the measured peak cleared the queue.

## Index width

Check the dtype of CSR `indices` and `indptr` whenever an in-memory matrix may exceed 2^31 - 1 stored values. Whether a given library handles 64-bit indices should be tested on your versions; the per-source design above avoids the question for everything except the final on-disk store.
