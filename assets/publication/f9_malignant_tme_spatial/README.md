# F9 Malignant–TME Coupling & Spatial Validation (`integration_v2`)

[English Home](../../../README.md#f9) · [中文首页](../../../README.zh-CN.md#f9) · [Vector PDF](Figure_F9_Malignant_TME_Spatial.pdf) · [High-res PNG](Figure_F9_Malignant_TME_Spatial.png)

## Scope

This six-panel figure summarises the pan-cancer malignant–TME coupling factor **F9** discovered in multi-view pseudobulk MOFAcell on `integration_v2` (4,720,931 cells; 1,150 sample units across 65 sources) and its spatial validation on three Xenium 5K cohorts (TNBC, RCC and melanoma).

**Limitation / version boundary:** F9 was identified on `integration_v2` (six views including malignant cells). After upgrading to **Atlas31 L4 v1.4**, the current MOFAcell fit (ten TME views) only passed stress-dominated Factor 1 and Factor 5 and has not yet incorporated a malignant view.

## Source run records

| Panel | Evidence | Public run report |
|---|---|---|
| A–C | Multi-view MOFAcell (6 views incl. malignant), stress/shared-gene ablation, CNV-confidence tiers (`hc` / `strict`) and CNV-strict full refit | [20261208_integration_v2_MOFAcell_malignant_view_v1.md](../../../runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md) |
| D–F | TNBC Xenium 5K (GSE348499, 44 patients): 100 µm local covariation (SP1), vessel-distance hypoxia gradient (SP2) and lineage-specific sensitivity | [20261209_F9_spatial_TNBC_v1.md](../../../runs/20261209_F9_spatial_TNBC_v1.md) |
| E–F | RCC (S-BIAD4387, 10 patients / 42 sections) and melanoma (GSE316387, 15 sections) Xenium 5K spatial replication | [20261209_F9_spatial_replication_RCC_MEL_v1.md](../../../runs/20261209_F9_spatial_replication_RCC_MEL_v1.md) |

No patient-level rows, original specimen identifiers or raw count matrices are stored in this directory.
