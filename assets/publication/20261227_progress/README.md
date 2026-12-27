# Homepage progress figures · 27 December 2026

[Progress page](../../../docs/homepage/PROGRESS_20261227.en.md) · [进展页](../../../docs/homepage/PROGRESS_20261227.md) · [All data and figures](../../../docs/homepage/DATA_AND_FIGURES_20261227.md)

P2–P5 are drawn by [plot_progress.py](code/plot_progress.py) from aggregate tables in this repository. The script recomputes no statistic.

| Figure | Input | Reading note |
|---|---|---|
| P1 | Existing v1.4 overview figure, copied unchanged | 500,000 sampled cells; plotting data are not in the repository |
| P2 | [cancers.tsv](../../../runs/snapshots/20261223_panpairs/cancers.tsv) · [primary.tsv](../../../runs/snapshots/20261223_panpairs/primary.tsv) | Colour is centred on zero |
| P3 | [Discovery change](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p1_legacy_paired_delta_covariation.tsv) · [Discovery, adjusted](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p4b_exploratory_trilineage_delta_isg_adjusted.tsv) · [External change](../../../inventories/analysis/2026-12-26/ici_triad_external_validation_v1/paired_delta_correlations.tsv) · [External, adjusted](../../../inventories/analysis/2026-12-26/ici_triad_external_validation_v1/isg_adjusted_correlations.tsv) | The left panel uses rank-normal change and the right panel original-scale change, so compare within a panel. Gene p is BH-adjusted in discovery and Holm-adjusted in the external set |
| P4 | [autocorr_all.tsv](../../../runs/snapshots/20261227_ici_triad_grid_autocorr_v1/autocorr_all.tsv) · [maxT_all.tsv](../../../runs/snapshots/20261227_ici_triad_grid_autocorr_v1/maxT_all.tsv) | Kidney is drawn as undecided because the run record says so |
| P5 | [Verdicts](../../../runs/snapshots/20261224_ws2_spatial/combined/verdicts_main_radius.tsv) and the per-cohort `isg_summary.tsv` tables | Filled points meet all four criteria |

```bash
python3 assets/publication/20261227_progress/code/plot_progress.py
```
