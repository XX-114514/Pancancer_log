---
name: pancancer-scrna-atlas-integration
description: Builds and extends multi-study, multi-cancer scRNA-seq atlases (dozens of public datasets, millions of cells). Covers source admission rules, metadata harmonisation, out-of-core sparse matrix handling, uniform QC and ambient RNA correction, malignant-cell separation, choosing the batch variable and integration method (Harmony, scVI, Scanorama, BBKNN, ComBat) with scIB and graph metrics, hierarchical per-lineage annotation, clustering stability, and read-back validation. Use when integrating many GEO/CELLxGENE tumour datasets, building a pan-cancer or cross-tissue TME atlas, adding sources to an existing atlas, benchmarking batch correction at atlas scale, or annotating an integrated atlas. Not for single-dataset analysis.
license: MIT
compatibility: Python 3.11+ with scanpy, anndata, zarr, harmonypy 2.x; bundled scripts tested with scanpy 1.13 / anndata 0.14 / zarr 3.4 and with scanpy 1.11 / anndata 0.11 / zarr 2.18 (exact pins in scripts/requirements-tested.txt). Optional scvi-tools, scib-metrics, scanorama, bbknn, pynndescent; R with celda (decontX), scATOMIC, infercnv. Tens of GB of RAM for million-cell steps.
metadata:
  version: "0.2-draft"
  evidence: One 72-source, 4.7M-cell, 28-cancer-type atlas (2026). Numbers are from that build and are examples, not universal constants.
---

# Pan-cancer scRNA-seq atlas integration

A Chinese translation for human readers is in [SKILL.zh-CN.md](SKILL.zh-CN.md) and `references/zh-CN/`. The English files are authoritative.

Guidance for integrating many independent tumour scRNA-seq studies into one atlas. It assumes you already know a single-dataset scanpy or Seurat workflow, and covers what changes when the batches are whole studies and the matrix no longer fits in memory.

## Governing principles

1. **A batch is a study, and studies differ in everything.** Chemistry, dissociation, enrichment, depth, gene annotation, upstream filtering and cancer type are all confounded with source. Decide what may enter before deciding how to correct it.
2. **Keep raw integer counts and provenance for every cell.** Every derived layer (ambient-corrected, normalised, embeddings) must trace back to raw counts and to a row in the original source.
3. **Never build a dense cells x genes matrix.** Work per source, write shards, concatenate on disk.
4. **An unmeasured gene is not a zero.** After an outer gene join, track which source measured which gene.
5. **Separate malignant cells before integrating the microenvironment.** Malignant cells cluster by patient for biological reasons and degrade every mixing metric.
6. **Choose the batch variable and the method with a benchmark on your own data.** Published rankings do not transfer reliably to 70 compositionally different batches.
7. **Annotation is hierarchical and manual.** One global clustering is a coarse map. Subtypes come from per-lineage rounds with evidence tables, and a single Leiden run is not stable enough to finalise labels.
8. **Corrected values are for embeddings only.** Differential expression, abundance and scoring use counts with source or sample in the design.

## When not to integrate

| Situation | Do this instead |
|---|---|
| Malignant or other patient-specific cells | Keep them out of the cross-study embedding; analyse per patient or per cancer type |
| CNV or clone analysis | Run per sample on uncorrected counts |
| A cancer type present in only one source | Integrate it, but flag every claim about it as source-confounded |
| Lineage-enriched libraries (CD45 sorted, CD3 sorted) mixed with whole-tumour libraries | Exclude, or keep as a separate context; composition is not comparable |
| Organ-specific populations (Kupffer cells, microglia, alveolar macrophages) | Identify within one cancer type first, then keep them out of the cross-cancer lineage pool |

## Workflow

| Stage | What to decide | Read |
|---|---|---|
| 1. Source admission and metadata | Inclusion rules, one obs schema, patient and unit keys, duplicate detection | [references/01-source-admission-and-metadata.md](references/01-source-admission-and-metadata.md) |
| 2. Matrix handling | Shards, gene axis, measured mask, on-disk concatenation, chunking, memory | [references/02-large-sparse-matrices.md](references/02-large-sparse-matrices.md) |
| 3. QC, ambient RNA, malignant cells | Uniform per-sample QC, per-unit decontX, malignant consensus | [references/03-qc-ambient-malignant.md](references/03-qc-ambient-malignant.md) |
| 4. Integration and benchmark | HVGs across sources, batch variable, method, scIB and graph metrics | [references/04-batch-integration-and-benchmark.md](references/04-batch-integration-and-benchmark.md) |
| 5. Annotation | Per-cancer major types, per-lineage rounds, evidence tables, low-depth cells, stability | [references/05-annotation.md](references/05-annotation.md) |
| 6. Validation and release | Read-back checks, composition tables, what to record | [references/06-validation-and-reporting.md](references/06-validation-and-reporting.md) |

Do the stages in order. Stage 4 run on all cells gives an overview embedding; rerun it on non-malignant cells after stage 3 for the embedding that downstream analysis uses.

## Scripts

Runnable helpers for the stages that do not depend on a particular source. Each one is a standalone command-line script; run it with `--help` for options.

| Script | Stage | What it does |
|---|---|---|
| [scripts/check_sources.py](scripts/check_sources.py) | 1 | Admission table per source (integer counts, obs schema, genes measured, patients, depth relative to the cross-source median); `--duplicates` finds cells duplicated across sources by a full-profile fingerprint |
| [scripts/select_hvg_two_pass.py](scripts/select_hvg_two_pass.py) | 2, 4 | Per-source `seurat_v3` ranks on commonly measured genes, rank combination, technical-gene removal, measured mask; pools sources that are too small for the loess fit |
| [scripts/integrate_out_of_core.py](scripts/integrate_out_of_core.py) | 2, 4 | Per-source normalisation, `concat_on_disk`, centred sparse PCA, Harmony, k-NN graph, optional UMAP and Leiden; writes embeddings, `var` flags, measured mask and the recipe into the zarr store; logs peak memory |
| [scripts/mixing_metrics.py](scripts/mixing_metrics.py) | 4, 6 | Same-batch neighbour fraction, iLISI, label purity, graph connectivity, per compartment, for any embeddings in a store; lists clusters dominated by one batch |
| [scripts/readback_check.py](scripts/readback_check.py) | 6 | Read-only validation of a store against the input shards; exits non-zero on failure and writes a JSON |
| [scripts/make_synthetic_sources.py](scripts/make_synthetic_sources.py) | test | Small synthetic shards with different gene sets and batch effects, for trying the chain |

```bash
python scripts/make_synthetic_sources.py --out demo --inject-duplicates 5
python scripts/check_sources.py --shards demo/shards --out demo/admission.tsv --duplicates --min-genes-measured 2000
python scripts/select_hvg_two_pass.py --shards demo/shards --out demo/hvg --n-hvg 800 --n-candidates 1200
python scripts/integrate_out_of_core.py --shards demo/shards --hvg demo/hvg --out demo/atlas --batch source --umap --leiden 0.5
python scripts/mixing_metrics.py --store demo/atlas/atlas.zarr --reps X_pca,X_pca_harmony --batch source --label true_label --out demo/mixing
python scripts/readback_check.py --store demo/atlas/atlas.zarr --shards demo/shards --n-hvg 800
```

Scope and status:

- Input is one raw-count h5ad shard per source with gene symbols as `var_names` and the obs schema of stage 1. Building those shards is source-specific and is not scripted here.
- The scripts are a generalised rewrite of the case-study code. They ran end to end on synthetic data (6 sources, about 10,000 cells) under both version sets in [scripts/requirements-tested.txt](scripts/requirements-tested.txt). They have not been run at millions of cells in this form; measure memory on your first real run.
- Not scripted: ambient RNA correction, malignant-cell calling, scVI/Scanorama/BBKNN/ComBat runs, scib-metrics, annotation, zarr rechunking. The references describe them.

## Defaults that worked at 4.7M cells

Start here, then confirm on a subsample of your own data.

| Choice | Default | Why |
|---|---|---|
| Per-source storage | One raw-count h5ad shard per source | Sources never share memory |
| Gene key | Symbol, duplicate symbols summed | Works across sources with different annotations |
| Genes used for HVG | Only genes measured in every source | Avoids structural zeros driving variance |
| HVG | `seurat_v3` per source on raw counts, combine ranks, drop technical genes, keep 4,000 | Equivalent to scanpy `batch_key` without co-loading sources |
| Normalisation | `normalize_total(1e4)` then `log1p` on ambient-corrected counts | Standard |
| PCA | 50 PCs, centred, ARPACK, no scaling | Scaling densifies; centred sparse PCA does not |
| Batch correction | Harmony, batch = source, theta 2, lambda 1 | Best trade-off in the benchmark below |
| Graph | 15-NN on the Harmony embedding; UMAP `min_dist` 0.3 | Standard |
| Clustering | Leiden at several resolutions, repeated over 10 seeds | Single runs are unstable |

## Method choice at a glance

Benchmark on one shared 300k-cell subsample of non-malignant cells from 70 sources. Labels are per-cell marker labels computed from expression alone, so no method is favoured by how labels were made.

| Method | Same-source neighbour fraction (lower mixes more) | Source iLISI | Fine-label purity | scIB total |
|---|---|---|---|---|
| Unintegrated | 0.628 | 2.11 | 0.738 | 0.594 |
| **Harmony, source, theta 2** | **0.154** | **5.64** | **0.701** | **0.661** |
| Scanorama | 0.375 | 3.38 | 0.744 | 0.633 |
| ComBat | 0.489 | 2.86 | 0.728 | 0.632 |
| scVI, batch = sample | 0.212 | 4.62 | 0.703 | 0.621 |
| scVI, batch = source | 0.335 | 3.67 | 0.709 | 0.592 |
| BBKNN, source | 0.014 | 7.56 | 0.633 | graph only |
| Harmony then BBKNN | 0.049 | 6.84 | 0.621 | graph only |
| Harmony, source theta 2 + sample theta 1 | 0.602 | 2.24 | 0.656 | 0.546 |

What to take from it:

- The batch variable mattered as much as the method. Adding sample as a second Harmony variable gave almost no mixing; scVI behaved the other way and was better with sample than with source.
- BBKNN mixed most and lost most label purity. Forcing neighbours from every one of 70 compositionally different batches over-mixes.
- scIB totals for the top three were within 0.03. Read them together with per-compartment mixing and label purity, not alone.
- Harmony took about 1 minute on the subsample; scVI took about 25 minutes on a GPU.

Details and how to run your own comparison: [references/04-batch-integration-and-benchmark.md](references/04-batch-integration-and-benchmark.md).

## Common errors

| Symptom | Likely cause | Fix |
|---|---|---|
| Out of memory during concatenation or HVG | Sources loaded together, or matrix densified by scaling or regression | Per-source passes; `concat_on_disk`; centred sparse PCA; regress by per-sample demeaning |
| A marker looks absent in some sources | Gene not measured there (structural zero after outer join) | Compute detection only among cells whose source measured the gene |
| `seurat_v3` fails with a loess error | A source or pool has too few cells | Merge small sources into one HVG batch and retry; log the threshold |
| Epithelial, melanocytic or glial cells form one island per source | Malignant cells are in the embedding | Separate malignant cells, recompute HVGs on the rest, reintegrate |
| Mixing barely changes after Harmony | Too many batch variables, or the wrong one | Benchmark source alone against sample alone |
| Excellent iLISI but cell types blur | Over-correction (typical for BBKNN with many batches) | Check label purity and graph connectivity per label; lower the strength |
| A cluster is 70% or more from one sample | Within-source sample effect that source-level correction cannot remove | Count it in the lineage total; do not name it as a subtype |
| Liver, lung or brain markers detected in most clusters of a pool | Residual ambient RNA | Compare detection between clusters only; require several specific markers to co-occur |
| Subtype labels change when the seed changes | Leiden partition at that resolution is unstable | Multi-seed consensus; merge labels that swap; report per-cell stability |
| Label transfer validation gives accuracy 1.0 | Wrong label column read, or leakage | Read columns by name; hold out the lowest-depth cells per label |
| Tens of thousands of small files, quota exceeded | Zarr chunks too small | Rewrite with chunks of about 4 million elements |
| `'csr_array' object has no attribute 'getnnz'` in `sc.pp.neighbors`, or anndata refuses to write string columns | Old scanpy or anndata installed next to newer scipy, scikit-learn, umap-learn, pynndescent or pandas 3 | Install a consistent set; see `scripts/requirements-tested.txt` |
| Jobs queue for days | Memory request far above real use | Measure peak memory once, then request about 1.5 times that |

## Related skills

- Single-dataset QC, normalisation, clustering: a general scanpy or Seurat skill.
- scVI, scANVI, scArches details: a scvi-tools skill.
- Reference-based annotation (CellTypist, SingleR, Azimuth): a cell-annotation skill.

## References

- Luecken MD et al. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods 2022.
- Korsunsky I et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods 2019.
- Lopez R et al. Deep generative modeling for single-cell transcriptomics. Nat Methods 2018.
- Yang S et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biol 2020.
- Wolock SL et al. Scrublet: computational identification of cell doublets. Cell Syst 2019.
- Nofech-Mozes I et al. Pan-cancer classification of single cells in the tumour microenvironment (scATOMIC). Nat Commun 2023.
- Tirosh I et al. Science 2016 and Neftel C et al. Cell 2019, for CNV score and correlation.
- Lodi F et al. Cell Rep Med 2025, doi:10.1016/j.xcrm.2025.102416, for the per-lineage two-round annotation design.
- Case-study records and code: https://github.com/XX-114514/Pancancer_log
