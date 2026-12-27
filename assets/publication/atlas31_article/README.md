# Atlas31 figure index · 主图与源数据

[English](../../../README.md) · [中文](../../../README.zh-CN.md) · [Article](../../../MANUSCRIPT.md)

Each linked image is 2,400 pixels wide. The plots use release tables and public aggregate estimates. Select an image to inspect the full resolution.

| Figure | Question | Source |
|---|---|---|
| [01 · Reference](fig1.png) | How many cells and clusters are in each lineage? | [Release annotations](../../../releases/atlas31_L4_v1.4/atlas31_L4_v1.4.tsv) |
| [02 · Programmes](fig2.png) | Which correlations survived multiplicity adjustment? | [104 tests](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c1_malignant_state_coupling_all13.tsv) and [original quality audit](../../../runs/20261223_atlas31_v14_cluster13.md) |
| [03 · TCGA](fig3.png) | How consistent are the hazard ratios across cancer types? | [Stratified estimates](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_tcga_pancancer_survival_all13.tsv) and [per-cancer estimates](../../../runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_tcga_per_cancer_cox_all13.tsv) |
| [04 · Tissue](fig4.png) | Which reference modules resemble selected neighbourhoods? | [Selected comparisons](../atlas31_abc/spatial.tsv) and [full alignment](../../../runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/cn_to_atlas31_13cm_alignment.tsv) |
| [05 · Clones](fig5.png) | Which programmes track changes in clonal expansion? | [All 21 comparisons](../../../runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/a2_tcr_dynamics_vs_delta_axes.tsv) |
| [06 · ICI](fig6.png) | How sensitive are the pooled estimates to each cohort? | [Full and leave-one-out models](../atlas31_abc/sensitivity.tsv) and [analysis plan](../../../docs/ATLAS31_ABC_AGGREGATE_AUDIT.md) |

The [TNBC table](../../../runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/TNBC_Xenium5K/tnbc_pcr_vs_rd_cn_association.tsv) reports five specifications on the same 44 chemotherapy patients. The article displays the k10_raw comparison.

## Reproduction

From the repository root with Python, NumPy, SciPy and Matplotlib, run the following commands. The first rebuilds the archived aggregate inputs for figures 4 and 6. The second renders all six images from the tables.

```bash
python scripts/audit_atlas31_abc.py
python scripts/plot_atlas31_article.py
```

[Audit script](../../../scripts/audit_atlas31_abc.py) · [Figure script](../../../scripts/plot_atlas31_article.py)
