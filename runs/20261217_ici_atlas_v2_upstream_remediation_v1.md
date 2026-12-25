# 20261217_ici_atlas_v2_upstream_remediation_v1

- **Date**: 2026-12-17
- **Spec**: [ICI_ATLAS_V2_UPSTREAM_REMEDIATION_SPEC_20261217.md](../docs/ICI_ATLAS_V2_UPSTREAM_REMEDIATION_SPEC_20261217.md)
- **Scripts**: [scripts/ici_atlas_v2_upstream_remediation_v1/](../scripts/ici_atlas_v2_upstream_remediation_v1/) (plus hardened Stage 6 scripts `60`/`62`/`64` + `lineage_specs.json` in [scripts/ici_atlas_v2_full_integration_prep_v1/](../scripts/ici_atlas_v2_full_integration_prep_v1/))
- **Server Run Root (logical)**: `${SCRATCH_STAGE6_ROOT}/20261217_ici_atlas_v2_upstream_remediation_v1` (total footprint **11 GB**; staged on secondary scratch volume while primary project quota was saturated; all historical runs untouched and read-only).

## 1. Execution & SLURM Provenance

| Stage | Script | SLURM JobID | Elapsed | Exit | Key Output / Verification |
|---|---|---|---:|---:|---|
| Unit tests | `test_upstream_remediation_unit.py` | interactive (`scanpy`) | <5s | 0 | 5/5 P0/P1 regression tests passed |
| **A1** QC/Masks/MAD/Scrublet | `01_qc_mask_scrublet_v3.py` | `27383` | 16m 18s | `0:0` | 24 ptrs / 5,517,335 cells; `max_abs_mt_diff = 0.0`; doublet rate `0.315% → 1.899%` (`cap=0.25`, pooled `GSE266919` + 72 small libs); `measured_in_shard`/`source` masks |
| **A2** Per-library `decontX` | `02_decontx_worker.py` + `decontx_lib.R` | `27525_[0-31%32]` | ~1h 40m | `0:0` | **1,235 / 1,235** physical libs across 12 unassessed sources (4,736,023 converged, 776 tiny-lib skipped, **0 failed**) |
| **A2b** `decontX` merge | `02b_decontx_merge.py` | `27526` | 2m 08s | `0:0` | 100% alignment asserted across all 24 ptrs; **202,666 (3.67%)** high-ambient cells uniformly gated across all 16 sources |
| **A3** Scope & leak-free HVG | `03_scope_and_assemble_v3.py` | `28510` | 14m 59s | `0:0` | `counts_hvg_v3.h5ad`: **4,757,021 × 4,074** (`int32`, `nnz=993,211,487`); `hvg_marker_overlap=0`, `hvg_sex_overlap=0`, `bare_patient_keys=0`, `GSE305078=32` specimens, `GSE206325` 44,613 quarantined |
| **A4** Converged label-free scVI | `04_scvi_converged_v3.py` | `28511` + `28615` (KL-fix) | 1h36m + 41m | `0:0` | Backbone 150 ep `val_elbo 1077.13 → 858.79` (`-0.10%` last 10 ep); Query 40 ep (`n_epochs_kl_warmup=None`) `val_elbo 544.32 → 535.80` (`-0.04%` last 10 ep; **24.1 nats/cell better** than default KL-warmup reset) |
| **A4b** `scib-metrics` benchmark | `05_benchmark_v3.py` | `28512` + `28513` | 1m41s + 1h07m | `0:0` | `scVI_backbone_v3` Total **0.6654** (vs old v2 `0.6483`), Batch **0.6091** (#1), KMeans NMI **0.7473** (#1), KMeans ARI **0.6803** (#1) |
| **A5-CT** CellTypist patch | `07a_find_missing_ct.py` + `32` | `28616` | 1m 07s | `0:0` | Scored 1,666 newly admitted cells → **100.000%** coverage (`4,757,021 / 4,757,021`) |
| **A5** Clustering + Codex ARI | `06_cluster_and_stability_v3.py` | `28617` | 42m 44s | `0:0` | `leiden_r2`: 45 raw → 43 populated; `ari_raw_seed = 0.6870`, `prevote_vs_postvote = 93.73%` (ARI `0.8624`), `ari_indep_subsample_all = 0.6198` |
| **A5b** Bug-fixed consensus | `07_consensus_broad_v3.py` | `28618` + override pass | 2m 48s + 2m 30s | `0:0` | Non-immune false-pass fixed; 4 verified overrides applied (`40→Myeloid`, `34→NK`, `23→Pericyte_SMC`, `13→ambiguous`); 40/43 clusters agree (`immune_vs_ct = 0.9179`) |

## 2. Before vs After Remediation Comparison

| Metric | Old `v2_candidate` / `v3_annotation` | Remediated `20261217` (Option A) |
|---|---:|---:|
| Admitted cells (`backbone` / `query_tumour` / `ref_nontumour`) | 4,933,574 (1.59M / 1.32M / 2.02M) | **4,757,021** (1.56M / 1.39M / 1.80M) |
| Doublets removed | 17,349 (0.31%) | **104,720 (1.90%)** |
| High-ambient cells gated (`decontX`) | 4 legacy sources only | **All 16 sources: 202,671 (3.67%)** |
| `HVG ∩ MARKERS` (74 broad/state markers) | 61 / 74 leaked | **0 / 74** |
| `HVG ∩ SEX` genes | `XIST` leaked | **0** |
| `GSE305078` patient/specimen keys | 1 (`GSE305078::`) | **32** verified specimen keys |
| `GSE206325` unmatched collapse (`GSE206325::`) | 44,613 collapsed to 1 patient | **0** bare keys (44,613 quarantined) |
| `scVI` backbone training | 30 epochs (unconverged) | **150 epochs** (`-0.10%` last 10 ep) |
| `scArches` query surgery | 10 epochs (KL-warmup drift) | **40 epochs, KL=1.0** (`-0.04%` last 10 ep) |
| `scIB` Total / Batch / KMeans ARI | `0.6483` / `0.5695` / `0.6308` | **`0.6654`** / **`0.6091` (#1)** / **`0.6803` (#1)** |
| Broad clustering stability check | None (`int64` crash) | Full 3-way Codex ARI decomposition |
| `Pericyte_SMC` recovered in broad consensus | 0 cells (erased) | **26,178 cells** (cluster 23) |

## 3. Final Broad Lineage Counts (`v3_broad_rebuilt/consensus_final/`)

- `T`: 3,180,483 | `NK`: 78,209 (**`T + NK` = 3,258,692**)
- `Myeloid`: 509,876 (incl. cluster 40 pDC: 13,299)
- `B`: 302,912 | `Plasma`: 157,972 (**`B + Plasma` = 460,884**)
- `Epithelial_malignant`: 295,671
- `Fibroblast`: 105,302 | `Pericyte_SMC`: 26,178 (**`Stromal` = 131,480**)
- `Endothelial`: 57,968
- `Mast`: 19,508 (purified after separating cluster 34 ILC3 → `NK`)
- `ambiguous`: 22,942 (`0.48%`: cluster 13 multi-lineage doublet/mixed 21,318 + cluster 30 CRC unlabelled 1,624)

## 4. Transparent Residual Caveats

1. **Legacy `v1_residual_doublet` type promotion**: During Stage A3 `pd.concat` across legacy (`bool`) and new (`NaN`) tables, `v1_residual_doublet` promoted `True` to `1.0`, so ~799 legacy residual-doublet cells (`0.017%` of 4.76M) were not removed by `fail_legacy_doublet_or_excl` (fixed in `03_scope_and_assemble_v3.py` for future runs; retained as transparent note rather than re-running 1.5h GPU training for 0.017% of cells, and those cells remain identifiable in `qc_v3_private/`).
2. **`scIB` isolated-label metric**: While `scVI_backbone_v3` ranked #1 on Batch correction (`0.6091`), KMeans NMI (`0.7473`), and KMeans ARI (`0.6803`), `Isolated labels` (`0.5658`) remained lower than `Harmony_library` (`0.6951`). Downstream Stage 6 pipelines (`61`/`65`) retain parallel Harmony comparator embeddings for cross-embedding label recall verification.
3. **T/NK boundary in broad clusters 3 & 16**: Broad clusters 3 (367,759) and 16 (209,361) mix cytotoxic T and NK (`t_frac 0.57–0.59`, `nk_frac 0.41–0.43`). Stage 6 T/NK fine annotation always pools `T` + `NK` (`3,258,692` cells) together before separating CD4/CD8/γδT/NK substates.
