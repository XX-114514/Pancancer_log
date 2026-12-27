# Atlas31 figure index · 主图与源数据

[English](../../../README.md) · [中文](../../../README.zh-CN.md) · [Article](../../../MANUSCRIPT.md)

Figure 1 preserves the released 2,291 × 2,137 pixel composite, including the 500,000-cell UMAP. The ten legend counts refer to the 136 eligible clusters. Individual cell coordinates and marker expression matrices are unavailable here. Figures 2–6 are rendered at 2,592 pixels wide and also supplied as SVG with editable text.

**Vector panels** · [02](fig2.svg) · [03](fig3.svg) · [04](fig4.svg) · [05](fig5.svg) · [06](fig6.svg)

| Figure | Question | Source |
|---|---|---|
| [01 · Reference](fig1.png) | Where do the ten lineages lie in the embedding? | [Released composite](../20261227_progress/P1_atlas31_v14_overview.png) and [release annotations](../../../releases/atlas31_L4_v1.4/atlas31_L4_v1.4.tsv) |
| [02 · Programmes](fig2.png) | Which correlations survived multiplicity adjustment? | [104 tests](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c1_malignant_state_coupling_all13.tsv), [marker selection](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_atlas31_13cm_bulk_signatures.tsv) and [original quality audit](../../../runs/20261223_atlas31_v14_cluster13.md) |
| [03 · TCGA](fig3.png) | How consistent are the hazard ratios across cancer types? | [Stratified estimates](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_tcga_pancancer_survival_all13.tsv) and [per-cancer estimates](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_tcga_per_cancer_cox_all13.tsv) |
| [04 · Tissue](fig4.png) | Which reference modules resemble selected neighbourhoods? | [Neighbourhood tables](../../../runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/) and [full alignment](../../../runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/cn_to_atlas31_13cm_alignment.tsv) |
| [05 · Clones](fig5.png) | Which programmes track changes in clonal expansion? | [All 21 comparisons](../../../runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/a2_tcr_dynamics_vs_delta_axes.tsv), [paired changes](../../../runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/a1_paired_change_and_meta_all.tsv) and [mixed models](../../../runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/a1_lmm_interaction_all.tsv) |
| [06 · ICI](fig6.png) | How sensitive are the pooled estimates to each cohort? | [Per-cohort estimates](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/), [full and leave-one-out models](../atlas31_abc/sensitivity.tsv) and [analysis plan](../../../docs/ATLAS31_ABC_AGGREGATE_AUDIT.md) |

The [TNBC table](../../../runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/TNBC_Xenium5K/tnbc_pcr_vs_rd_cn_association.tsv) reports five specifications on the same 44 chemotherapy patients. The article displays the k10_raw comparison.

## Visual methods

- The reference composite combines overview, marker dot plot and lineage-specific embeddings. Compare Fig. 1 of [Yan et al.](https://doi.org/10.1038/s41586-026-10469-9), [Qi et al.](https://doi.org/10.1038/s41467-022-29366-6) and [Yang et al.](https://doi.org/10.1186/s12943-026-02741-3).
- The [Yan et al. ecotype code](https://github.com/navinlabcode/tnbc-chemo/blob/e1fb5a8e58a48eeb2b6f7bb8653eb8ae60e20cc6/analysis/scripts/ecotype/ecotype_1_define.R) uses ComplexHeatmap and average linkage. Figure 2 implements average linkage in SciPy on the eight signed correlation coefficients. The reordered rows are shared by the annotation strip and lineage dot plot. No new modules were inferred.
- Following the spatial comparisons in Yan et al. Fig. 5, Figure 4 aligns mean programme scores, cosine similarity and compartment fractions for every neighbourhood. The original section coordinates are unavailable. The heatmaps use the archived programme means and compartment fractions, without synthetic tissue maps.
- Figure 5 uses the post-treatment fraction of cells in clonotypes detected before treatment for persistence. New clones denote the fraction in expanded clonotypes undetected at baseline. The response panels use separate paired and mixed-model tables. Figure 6 uses the recorded cohort HR limits and g ± 1.96 SE. All model intervals are descriptive.

Published figures informed layout only. All marks come from this project's data and reference composite.

## Reproduction

From the repository root with Python, NumPy, SciPy and Matplotlib, run the following commands. The first rebuilds the archived aggregate inputs for figures 4 and 6. The second copies the released first figure and draws the remaining five from the tables. Install Liberation Sans for matching text metrics.

```bash
python scripts/audit_atlas31_abc.py
python scripts/plot_atlas31_article.py
```

[Audit script](../../../scripts/audit_atlas31_abc.py) · [Figure script](../../../scripts/plot_atlas31_article.py)
