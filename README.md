<a name="top"></a>

<a name="progress"></a>

# Atlas31 | Myeloid, vascular and inflammatory signatures across cancers

**Research article in progress** · 27 December 2026 · [简体中文](README.zh-CN.md) · [Full manuscript](MANUSCRIPT.md) · [Evidence audit 中文](VALIDATION.zh-CN.md) · [Figures and data](assets/publication/atlas31_article/README.md)

[Atlas](#fig1) · [Malignant programmes](#fig2) · [Prognosis](#fig3) · [Tissue](#fig4) · [Clonal change](#fig5) · [Treatment cohorts](#fig6) · [Discussion](#discussion) · [Methods](#methods)

<a name="abstract"></a>

**Do the same features of the tumour microenvironment track tissue structure and patient outcomes?** We compared 13 candidate modules from a pan-cancer single-cell reference with malignant cell states, spatial neighbourhoods and clinical records.

Two myeloid-associated scores tracked adverse outcomes across three survival endpoints. Vascular modules resembled local tissue neighbourhoods. During therapy, changes in CD8 clonal expansion tracked a CXCL9 myeloid programme. **These observations describe prognosis, tissue organisation and immune dynamics. Their value for choosing treatment remains unknown.**

<a name="fig1"></a>

## 1　A common reference for 2.38 million cells

[Atlas31 L4 v1.4](releases/atlas31_L4_v1.4/README.md) assigns 2,375,295 cells to 159 clusters. Excluding grade Q clusters and those with at least half their cells from one source retained 136 clusters comprising 2,333,627 cells.

Each dataset measures a different property. Single-cell samples capture the proportions of cell states, tissue sections preserve neighbourhoods and bulk expression scores approximate transcriptional features shared across lineages.

[![Lineages in Atlas31 L4 v1.4](assets/publication/atlas31_article/fig1.png)](assets/publication/atlas31_article/fig1.png)

**Figure 1. Lineages in Atlas31 L4 v1.4**　Bars count all cells before filtering. Cluster counts refer to the same release. The number of eligible cells decreases with each pair-specific requirement.

<details><summary>View the reference UMAP and markers for 500,000 sampled cells</summary>

![Reference UMAP and lineage markers](assets/publication/20261227_progress/P1_atlas31_v14_overview.png)

</details>

<a name="fig2"></a>

## 2　Which signatures track malignant cell states?

Across up to 860 sampling units from 53 sources, 48 of 104 partial correlations passed within-source permutation testing with Benjamini–Hochberg (BH) q < 0.05. We organised the results after inspection into three themes. They are neither mutually exclusive patient classes nor an inferred optimum of three clusters. CM03 tracked the malignant interferon programme (ρ = 0.413). CM04 and CM08 correlated positively with hypoxia and partial epithelial–mesenchymal transition (pEMT). CM06 and CM07 had weak inverse associations with interferon and MHC programmes.

[![Malignant programmes across 13 candidates](assets/publication/atlas31_article/fig2.png)](assets/publication/atlas31_article/fig2.png)

**Figure 2. Malignant programmes across 13 candidates**　Each entry is a partial rank correlation. Blue indicates inverse associations and orange indicates positive associations. Stars mark permutation q < 0.05 across 104 tests. The left column records the original quality assessment.

**Why retain candidates that failed screening?** Showing the complete exploratory screen makes selection visible. Only CM01, CM05, CM09 and CM10 passed the [original quality checks](runs/20261223_atlas31_v14_cluster13.md). CM03, CM06 and CM07 were classified as technical coverage artefacts. CM04 and CM08 were sensitive to initialisation. A bulk score may carry information even if the original module cannot be reconstructed.

<a name="fig3"></a>

## 3　Two myeloid-associated scores track shorter survival

Among 9,164 scored TCGA patients, only **CM08 (SPP1/TREM2 macrophage–fibroblast)** and **CM04 (SELE endothelial–myeloid)** reached permutation q = 0.013 for each of three endpoints. In the overall survival analysis, the hazard ratios per standard deviation were 1.169 and 1.105, respectively.

[![TCGA survival and progression](assets/publication/atlas31_article/fig3.png)](assets/publication/atlas31_article/fig3.png)

**Figure 3. TCGA survival and progression**　Dots show cancer-stratified hazard ratios per standard deviation before age and immune adjustment. Lines show descriptive 95% intervals. Each coloured tick on the right represents one cancer type with HR > 1, regardless of its individual significance.

Overall survival (OS), progression-free interval (PFI) and disease-specific survival (DSS) share patients. For CM08, 20 of 27 cancer types had an OS hazard ratio above one, with substantial heterogeneity (I² = 75%). Stage, tumour purity and stromal content remain important alternative explanations.

<a name="fig4"></a>

## 4　Vascular neighbourhoods show close compositional matches

We identified local neighbourhoods separately in triple-negative breast cancer (TNBC), melanoma (MEL) and renal cell carcinoma (RCC), covering 6,531,369 Xenium cells. A melanoma pericyte and tip endothelial neighbourhood resembled CM06 (cosine 0.824). Endothelial–fibroblast neighbourhoods in melanoma and RCC resembled CM07 (0.917 and 0.874).

CXCL9 myeloid neighbourhoods with T-cell features occurred in all three cancers. Their similarity to CM03 was modest (0.218–0.345), and a different module ranked first in each cancer.

[![Tissue neighbourhoods and reference modules](assets/publication/atlas31_article/fig4.png)](assets/publication/atlas31_article/fig4.png)

**Figure 4. Tissue neighbourhoods and reference modules**　The eight selected neighbourhoods are compared by cosine similarity after excluding epithelial dimensions. Darker cells indicate more similar composition. The final column identifies the highest match among all 13 modules.

### Two neighbourhoods in a chemotherapy cohort

[Yan and colleagues](https://doi.org/10.1038/s41586-026-10469-9) collected TNBC tissue before neoadjuvant chemotherapy. Median neighbourhood fractions differed between patients with pathological complete response (pCR, 25 patients) and residual disease (RD, 19 patients).

| Neighbourhood | pCR | RD | Covariate-adjusted P | BH q |
|---|---:|---:|---:|---:|
| CN08 inflammatory | 5.95% | 3.37% | 0.0390 | 0.156 |
| CN03 perivascular | 13.84% | 15.55% | 0.0362 | 0.156 |

Neither comparison passed multiplicity correction. Reanalysis of this chemotherapy cohort cannot establish immunotherapy resistance.

<a name="fig5"></a>

## 5　Clonal expansion tracks a CXCL9 myeloid programme

The companion immunotherapy atlas contains 400 patients from 16 cohorts. Among 71 patients from five sources with paired tumours and relevant measurements, changes in the fraction of CD8 cells in expanded clones correlated with changes in a CXCL9 myeloid programme (**ρ = 0.474, permutation q = 0.0105**). Expanded clones were observed at least twice.

[![Changes in tumour CD8 clonal expansion](assets/publication/atlas31_article/fig5.png)](assets/publication/atlas31_article/fig5.png)

**Figure 5. Changes in tumour CD8 clonal expansion**　The seven comparisons shown belong to a family of 21 tests. The source-centred correlation for the CXCL9 myeloid programme uses 71 patients. The other six estimates use 103 each.

The paired analysis asks whether two changes occur together. A [separate stringent test](runs/20261227_ici_clonal_multisource_closeout_v1.md) found insufficient support for a pathological response association. Too few eligible patients were available for the imaging endpoint.

<a name="fig6"></a>

## 6　Cohort composition affects immunotherapy estimates

Of five external immune checkpoint inhibitor (ICI) cohorts, four contributed survival and four contributed response data. For CM03 the pooled HR was 0.835 in the three overall survival cohorts. Responders had lower CM06 scores (Hedges g = −0.307). None of the 13 response comparisons reached model q < 0.05.

[![Influence of individual ICI cohorts](assets/publication/atlas31_article/fig6.png)](assets/publication/atlas31_article/fig6.png)

**Figure 6. Influence of individual ICI cohorts**　Filled points show the complete analysis. Open points omit the indicated cohort. Lines are descriptive 95% intervals. The two panels use different endpoints and different sets of four cohorts.

IMvigor210 accounted for 72.8% of CM03 survival weight and 66.3% of CM06 response weight. Removing it yielded a mixed-endpoint HR of 0.864 (0.649–1.151) and g of −0.206 (−0.588 to 0.176). Both intervals crossed the null. [All 130 estimates](assets/publication/atlas31_abc/sensitivity.tsv)

<a name="discussion"></a>

## Discussion · Tissue localisation and clinical interpretation

Earlier studies identified [multicellular ecosystems](https://doi.org/10.1016/j.cell.2021.09.014), [spatial associations between macrophages and fibroblasts](https://doi.org/10.1038/s41467-022-29366-6) and [regimen-dependent vascular associations](https://doi.org/10.1038/s41591-018-0053-3). Following the same candidates across assays revealed where the evidence diverged. Perivascular structures were readily identifiable in tissue, yet their scores had uncertain associations with ICI response. The two scores with the most consistent prognostic associations still require independent reconstruction of their source modules.

<a name="conclusion"></a>

**The next test** is whether the endothelial–myeloid score improves prognostic estimates beyond the macrophage–fibroblast score in an independent cohort with stage, tumour purity, immune and stromal measurements. The gene sets should be fixed before examining outcomes. [Validation plan in Chinese](VALIDATION.zh-CN.md)

<a name="methods"></a>

## Methods and reproducibility

| Data | Measurement and analysis |
|---|---|
| [Atlas31 and TCGA](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) | Partial rank correlations with 2,000 within-source permutations. Cancer-stratified Cox models and BH adjustment across 13 scores within each endpoint. |
| [Spatial neighbourhoods](runs/20261227_rerun_trackB_xenium_cn_v1.md) | Ten-neighbour compositions clustered separately by cancer. Eight TNBC neighbourhoods compared at patient level with depth and malignant fraction adjustment. |
| [CD8 clonal dynamics](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) | Paired changes centred within source, followed by pooled Spearman correlation and 2,000 within-source permutations. |
| [External ICI cohorts](docs/ATLAS31_ABC_AGGREGATE_AUDIT.md) | Restricted maximum likelihood synthesis. The combined survival analysis includes three OS cohorts and one progression-free survival cohort. Model intervals and q values are descriptive. |

The TCGA implementation used 500 within-cancer permutations against 1,000 planned. Successful fit counts cannot be verified from the summaries. The three themes emerged after review and may coexist in an individual tumour.

<a name="data"></a>
<a name="references"></a>

[Figures and source tables](assets/publication/atlas31_article/README.md) · [Plotting code](scripts/plot_atlas31_article.py) · [References](MANUSCRIPT.md#references) · [Study log](STATUS.md)

<a name="extended"></a>
<a name="supplement"></a>

## Extended results and earlier work

[All-module clinical comparison](assets/publication/atlas31_abc/overview.png) · [Interferon study](IFN_20261227.md) · [Two-scale paper](PREPRINT_20261214.md) · [Earlier results](docs/homepage/PROGRESS_20261227.en.md) · [Data inventory](docs/homepage/DATA_AND_FIGURES_20261227.md)
