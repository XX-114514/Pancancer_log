# Data and figures behind the homepage · 27 December 2026

[← Home](../../README.md) · [首页](../../README.zh-CN.md) · [Progress page](PROGRESS_20261227.en.md) · [进展页](PROGRESS_20261227.md) · [Same table as TSV](../../inventories/homepage_data_figures_20261227.tsv)

This page says which data, result tables and figures to use now, and which are kept only for the record. Nothing was moved or deleted. Matrices, coordinates and patient rows are not in this repository.

现在该用哪些数据、结果表和图，哪些只作存档，都登记在这一页。没有移动或删除任何文件；表达矩阵、坐标和患者行不在本仓库。

## Data / 数据

| Item | Status | Scale | Location | Record | Note |
|---|---|---|---|---|---|
| Atlas31 L4 v1.4 annotation | current | 2,375,295 cells; 159 clusters; 136 clusters / 2,333,627 cells in the main analysis | [atlas31_L4_v1.4](../../releases/atlas31_L4_v1.4) | [README.md](../../releases/atlas31_L4_v1.4/README.md) | Join on group + cluster; display l4_name; pan-cancer analyses use l4_main_analysis = 1 |
| ICI Atlas v2 L4 v1 annotation | current | 4,757,021 cells; 873 sample units; 400 patients; 16 cohorts | [ici_atlas_v2_L4_v1](../../inventories/analysis/2026-12-23/p0_p2_recheck_v1/ici_atlas_v2_L4_v1) | [20261223_ici_atlas_v2_p0_p2_recheck_L4_v1.md](../../runs/20261223_ici_atlas_v2_p0_p2_recheck_L4_v1.md) | Immunotherapy atlas; 136 of 234 clusters admitted (4,299,652 cells) |
| integration_v2 harmonised atlas | current for the paper | 4,720,931 cells; 1,258 sampling units; 1,014 patients; 28 cancer labels | [preprint-v4](../../assets/publication/preprint-v4) | [README.md](../../README.md) | Basis of the 14 December paper; labels differ from Atlas31 |
| Source registry of the paper | current for the paper | 72 sources | [Table_S2_source_registry.tsv](../../assets/publication/preprint-v4/Table_S2_source_registry.tsv) | [README.md](../../README.md) |  |

## Result tables / 结果表

| Item | Status | Scale | Location | Record | Note |
|---|---|---|---|---|---|
| Pan-cancer state pairs | current | 10 pairs; 11-15 cancer codes each | [20261223_panpairs](../../runs/snapshots/20261223_panpairs) | [20261223_atlas31_panpairs.md](../../runs/20261223_atlas31_panpairs.md) | Pairs were preselected; abundance only |
| Pan-cancer pair audit (WS1) | current | Interferon and hypoxia pairs | [20261223_ws1_audit](../../runs/snapshots/20261223_ws1_audit) | [20261223_atlas31_ws1_audit.md](../../runs/20261223_atlas31_ws1_audit.md) | Type I interferon dominates the myeloid-CD8 pair |
| Atlas31 v1.4 modules and communication | current | CoVarNet, MOFAcell, ligand-receptor | [20261222_v14](../../runs/snapshots/20261222_v14) | [20261222_atlas31_v14_downstream.md](../../runs/20261222_atlas31_v14_downstream.md) | Cluster-level module CM05 and MOFAcell Factor5 are confounded by sample handling |
| Interferon and hypoxia proximity (WS2) | current | 3 Xenium 5K cohorts, 30 um | [20261224_ws2_spatial](../../runs/snapshots/20261224_ws2_spatial) | [20261224_atlas31_ws2_spatial.md](../../runs/20261224_atlas31_ws2_spatial.md) | Single platform |
| ICI niche discovery and paired change | current | 400 patients; 100-134 pairs per edge | [ici_atlas_v2_L4_niche_v1](../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1) | [20261225_ici_atlas_v2_L4_niche_v1.md](../../runs/20261225_ici_atlas_v2_L4_niche_v1.md) | Interferon-adjusted estimates are post hoc |
| External paired validation | current | 42 patients; 2 cohorts | [ici_triad_external_validation_v1](../../inventories/analysis/2026-12-26/ici_triad_external_validation_v1) | [20261226_ici_triad_external_validation_v1.md](../../runs/20261226_ici_triad_external_validation_v1.md) | Overall verdict: three-edge structure not replicated |
| Spatial and TCR bridge | current | 71 TCR pairs; CRC CosMx | [ici_spatial_tcr_bridge_v1](../../inventories/analysis/2026-12-26/ici_spatial_tcr_bridge_v1) | [20261226_ici_spatial_tcr_bridge_v1.md](../../runs/20261226_ici_spatial_tcr_bridge_v1.md) | TCR signal depends on source; CRC tests not significant |
| Triad proximity, 30 um | current | 3 Xenium 5K cohorts | [20261226_ici_triad_spatial_proximity_v1](../../runs/snapshots/20261226_ici_triad_spatial_proximity_v1) | [20261226_ici_triad_spatial_proximity_v1.md](../../runs/20261226_ici_triad_spatial_proximity_v1.md) | Use the 30 um results only; its 200 um claim is superseded |
| Triad co-organisation, 200 um | current | 3 Xenium 5K cohorts | [20261227_ici_triad_grid_autocorr_v1](../../runs/snapshots/20261227_ici_triad_grid_autocorr_v1) | [20261227_ici_triad_grid_autocorr_v1.md](../../runs/20261227_ici_triad_grid_autocorr_v1.md) | Autocorrelation-preserving null; replaces the free-reshuffle p values |
| Triad matched-gene baseline, 200 um | current | 3 Xenium 5K cohorts | [20261227_ici_triad_grid_g43_baseline_v1](../../runs/snapshots/20261227_ici_triad_grid_g43_baseline_v1) | [20261227_ici_triad_grid_g43_baseline_v1.md](../../runs/20261227_ici_triad_grid_g43_baseline_v1.md) | Second test required for a 200 um claim |
| B-cell aggregate and fibroblast checks | current | 3 Xenium 5K cohorts | [20261227_ici_triad_tls_proxy_v1](../../runs/snapshots/20261227_ici_triad_tls_proxy_v1) | [20261227_ici_triad_tls_proxy_v1.md](../../runs/20261227_ici_triad_tls_proxy_v1.md) | The aggregate mask is weak; does not rule out tertiary lymphoid structures |
| Kidney Tex-CXCL9 proximity, depth-matched | current | 9 patients, 30 um | [20261227_rcc_tex_cxcl9_depth_v1](../../runs/snapshots/20261227_rcc_tex_cxcl9_depth_v1) | [20261227_rcc_tex_cxcl9_depth_v1.md](../../runs/20261227_rcc_tex_cxcl9_depth_v1.md) | Partner preference over LAMP3 cells not shown |

## Figures / 图

| Item | Status | Scale | Location | Record | Note |
|---|---|---|---|---|---|
| P1 Atlas31 v1.4 overview | current, homepage | UMAP of 500,000 sampled cells and marker dot plot | [P1_atlas31_v14_overview.png](../../assets/publication/20261227_progress/P1_atlas31_v14_overview.png) | [README.md](../../releases/atlas31_L4_v1.4/README.md) | Ten per-lineage panels exist outside the repository |
| P2 Pan-cancer state pairs | current, homepage | 10 pairs x 15 cancer codes | [P2_pancancer_state_pairs.png](../../assets/publication/20261227_progress/P2_pancancer_state_pairs.png) | [20261223_atlas31_panpairs.md](../../runs/20261223_atlas31_panpairs.md) | Replaces the 23 December heatmap, whose neutral colour was not at zero |
| P3 Paired change during treatment | current, homepage | Discovery and external cohorts | [P3_ici_paired_change.png](../../assets/publication/20261227_progress/P3_ici_paired_change.png) | [20261226_ici_triad_external_validation_v1.md](../../runs/20261226_ici_triad_external_validation_v1.md) |  |
| P4 Co-organisation at 200 um | current, homepage | 3 pairs plus one comparison | [P4_spatial_triad_200um.png](../../assets/publication/20261227_progress/P4_spatial_triad_200um.png) | [20261227_ici_triad_grid_autocorr_v1.md](../../runs/20261227_ici_triad_grid_autocorr_v1.md) |  |
| P5 Interferon neighbourhoods at 30 um | current, homepage | 18 tests | [P5_interferon_neighbourhoods.png](../../assets/publication/20261227_progress/P5_interferon_neighbourhoods.png) | [20261224_atlas31_ws2_spatial.md](../../runs/20261224_atlas31_ws2_spatial.md) |  |
| S-F9 Malignant-TME coupling and spatial validation | current, homepage (integration_v2) | 6-view MOFAcell + 3 Xenium 5K cohorts (TNBC, RCC, MEL) | [Figure_F9_Malignant_TME_Spatial.png](../../assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.png) | [20261208_integration_v2_MOFAcell_malignant_view_v1.md](../../runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md) | integration_v2 only; Atlas31 L4 v1.4 MOFAcell has not yet added the malignant view |
| Six main figures of the paper | current for the paper | Fig1-Fig6, English and Chinese PDF | [six-figures](../../assets/publication/six-figures) | [README.md](../../assets/publication/six-figures/README.md) | Unchanged by this update |
| Extended and supplementary figures of the paper | current for the paper | Extended Data 1-8, FigS4-S18 | [atlas-web-20261214](../../assets/publication/atlas-web-20261214) | [README.md](../../README.md) | Linked from the paper sections |
| 23 December pan-cancer heatmap | superseded | One heatmap, Chinese labels | [panpairs.png](../../runs/snapshots/20261223_panpairs/panpairs.png) | [20261223_atlas31_panpairs.md](../../runs/20261223_atlas31_panpairs.md) | Keep for the record; use P2 |
| Atlas31 L3 figures | superseded | 11 PNG | [20261220_atlas31_l3](../../assets/publication/20261220_atlas31_l3) | [20261220_atlas31_l3_umap_and_covarnet_stage1.md](../../runs/20261220_atlas31_l3_umap_and_covarnet_stage1.md) | Earlier annotation level; use v1.4 |
| UMAP integration figures | historical | 8 PNG | [20261214_umap_integration](../../assets/publication/20261214_umap_integration) | [20261214_umap_integration](../../assets/publication/20261214_umap_integration) |  |
| Homepage figures of 5 November | historical | 10 PNG | [20261105_current_work](../../assets/publication/20261105_current_work) | [07_current_work.md](../../docs/homepage/07_current_work.md) |  |
| Homepage figures of 2 November | historical | 13 PNG | [20261102](../../assets/publication/20261102) | [01_datasets.en.md](../../docs/homepage/01_datasets.en.md) |  |
| Homepage figures of 26 October | historical | 5 PNG | [20261026](../../assets/publication/20261026) | [README_20261026_CM02.en.md](../../README_20261026_CM02.en.md) |  |
