<a name="top"></a>

<a name="progress"></a>

# Atlas31 | Myeloid and stromal signatures track prognosis while vascular neighbourhoods recur across cancers

**Research article · Exploratory analysis** · [中文全文](README.zh-CN.md) · [Manuscript](MANUSCRIPT.md) · [中文证据核查](VALIDATION.zh-CN.md) · [All 13 signatures](assets/publication/atlas31_abc/overview.png) · [Analysis protocol](docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md) · [Figure sources](assets/publication/atlas31_article/README.md)

[Atlas](#fig1) · [Parenchymal programmes](#fig2) · [Prognosis](#fig3) · [Tissue](#fig4) · [Clonal change](#fig5) · [Treatment cohorts](#fig6) · [F9 malignant–TME](#f9) · [Discussion](#discussion) · [Methods](#methods) · [References](#references)

<a name="abstract"></a>

## Abstract

Cell states that co-vary across tumours can mark tissue architecture, clinical prognosis or both. We asked which of these associations recur when the same single-cell reference is examined through spatial profiles and bulk expression scores. The reference comprised 3,230,655 cells, including 855,360 classified as malignant by Annotation 1. We revisited all 13 cluster-level modules from Atlas31 L4 v1.4, including modules that failed earlier quality checks. We assessed expression in mixed parenchymal cells. Among 104 module–parenchymal programme comparisons, 48 met a permutation false discovery threshold of 0.05. In The Cancer Genome Atlas (TCGA), signatures derived from SPP1/TREM2 macrophage–fibroblast and SELE endothelial–myeloid modules were associated with shorter overall, progression-free and disease-specific outcomes (overall survival hazard ratios per standard deviation, 1.169 and 1.105). Vascular modules resembled perivascular tissue neighbourhoods. In four immune checkpoint inhibitor (ICI) response cohorts, the tip endothelial–pericyte signature was lower among responders (Hedges g = −0.307, model q = 0.082). An interferon-associated signature tracked lower hazards in three overall survival cohorts (HR = 0.835), with substantial dependence on urothelial cohorts. Separately, changes in tumour CD8 clonal expansion correlated with changes in a CXCL9 myeloid programme in 71 patients (ρ = 0.474, permutation q = 0.0105). The strongest outcome evidence concerns prognosis. The data motivate independent tests of the signatures and leave treatment-specific benefit unresolved.

**Keywords**　Tumour microenvironment · Single-cell atlas · Spatial transcriptomics · Prognosis · Immune checkpoint blockade

## Introduction

Recurrent tumour ecosystems have been described using bulk, single-cell and spatial profiles [1–3]. Malignant cells also share transcriptional programmes across histologies [9]. These two observations pose a practical question. When the abundance of a cell population tracks a malignant programme, what carries across samples and assays? We considered the cell mixture, its local organisation or a transcriptional response shared by several lineages?

Existing examples make these alternatives clinically important. Macrophage polarity and fibroblast-rich neighbourhoods accompany tumour progression [6,10]. In renal cancer, response associations of vascular and immune signatures depend on the treatment regimen [11,12]. In triple-negative breast cancer (TNBC), macrophage states and malignant interferon and HLA programmes have already been associated with chemotherapy response [13]. We therefore followed an atlas-based screen with three distinct measurements covering cellular composition in tissue, within-patient change during treatment and associations of bulk signatures with clinical outcomes. We report all modules to show how the highlighted findings compare with the full screen.

## Results

<a name="fig1"></a>

### 1　A reference spanning 3,230,655 microenvironment and malignant cells

The ten lineages of [Atlas31 L4 v1.4](releases/atlas31_L4_v1.4/README.md) account for 2,375,295 cells in 159 clusters. The separate [Tissue route](runs/20261219_atlas31_l2_fine_v1.md) contributed 855,360 cells classified as malignant under Annotation 1, bringing the combined reference to **3,230,655 cells**. Malignant cells represented 26.5% of this reference. This proportion describes sampling across studies and cannot estimate tumour purity.

[![Atlas31 lineage and state maps](assets/publication/atlas31_article/fig1.png)](assets/publication/atlas31_article/fig1.png)

**Figure 1A. Atlas31 microenvironment lineage and state maps**　**a**, Reference UMAP coloured by lineage (500,000 sampled cells). Grey denotes excluded clusters. Legend counts cover the 136 eligible clusters. **b**, Marker expression by lineage. Dot area encodes the fraction of expressing cells and colour indicates mean expression relative to each gene’s maximum. **c**, Separate embeddings of ten lineages. The release image is reproduced unchanged.

[![Atlas31 · L4 + Tissue](assets/publication/atlas31_article/fig1b.png)](assets/publication/atlas31_article/fig1b.png)

**Figure 1B. Reference composition and malignancy assignment.** The left bar counts L4 and malignant cells once each. The right bar partitions all 1,298,452 Tissue cells. Only the red segment contributes to both bars. Uncertain, non-malignant and unmatched Tissue cells were excluded from the combined reference. The UMAP in Fig. 1A covers the L4 compartment only. [SVG](assets/publication/atlas31_article/fig1b.svg)

Excluding quality-flagged clusters and clusters dominated by a single source left 136 clusters with 2,333,627 L4 cells. Matching sample metadata retained [2,152,883 cells in 1,128 units](runs/20261222_atlas31_v14_downstream.md) with 913 patient keys across 65 sources and 34 cancer codes. These cells supplied the microenvironment composition data. The number of eligible units fell further when we required parenchymal expression.

<a name="fig2"></a>

### 2　Parenchymal expression distinguishes inflammatory, vascular and stromal associations

We used the 13 cluster-level modules throughout. The [original audit](runs/20261223_atlas31_v14_cluster13.md) retained CM01, CM05, CM09 and CM10 under all four criteria. CM03, CM06 and CM07 were classified as coverage artefacts by the original absolute correlation threshold of 0.4. CM04 and CM08 were sensitive to initialisation. We retained these candidates in an explicitly exploratory screen. A bulk association can arise even when the original module is unstable.

Across up to 860 sampling units from 53 sources, 48 of 104 partial correlations passed within-source permutation testing with Benjamini–Hochberg (BH) q < 0.05. We organised the results after inspection into three themes. The themes describe overlapping associations. CM03 tracked interferon activity, CM04 and CM08 tracked hypoxia and partial epithelial–mesenchymal transition, and CM06 and CM07 showed weak inverse interferon associations. The scores include normal and malignant parenchyma, so the cellular origin of these correlations remains open.

[![Parenchymal programmes and signature composition](assets/publication/atlas31_article/fig2.png)](assets/publication/atlas31_article/fig2.png)

**Figure 2. Parenchymal programmes and signature composition**　**a**, Partial rank correlations across 13 modules and eight parenchymal programmes. Dots mark permutation BH q < 0.05 across 104 tests. Average linkage on Euclidean distances orders the rows for display only. The strip flags the original quality screen. **b**, Numbers of genes contributed by each lineage to each 30-gene bulk signature. [SVG](assets/publication/atlas31_article/fig2.svg)

<a name="fig3"></a>

### 3　Myeloid and stromal signatures track adverse outcomes across TCGA endpoints

SPP1/TREM2 macrophage–fibroblast CM08 and SELE endothelial–myeloid CM04 correlated positively with parenchymal hypoxia (partial ρ = 0.222 and 0.271) and partial epithelial–mesenchymal transition (pEMT, 0.135 and 0.260). The hypoxia associations shared direction in 46/53 and 43/53 sources. In melanoma, a MARCO/TREM2-rich neighbourhood (CN04) resembled both modules, with a higher compositional cosine for CM08 (0.865) than CM04 (0.695). This comparison cannot identify a specific macrophage–fibroblast interaction. Earlier [spatial proxy tests](runs/20261224_atlas31_ws2_spatial.md) did not establish a shared myeloid–fibroblast hypoxia gradient.

Across 9,164 scored TCGA patients, endpoint eligibility differed. CM08 and CM04 were the only two signatures with permutation q < 0.05 for all three endpoints. Higher scores were associated with higher hazards in most cancer types. For CM08, between-cancer heterogeneity was substantial (I² of 75%, 69% and 75% in the order below).

| Endpoint | Patients / events | Cancer types | CM08 HR (95% CI) | CM04 HR (95% CI) | Cancer types with HR > 1, CM08 / CM04 |
|---|---:|---:|---:|---:|---:|
| Overall survival (OS) | 8,518 / 2,631 | 27 | 1.169 (1.123–1.217) | 1.105 (1.061–1.151) | 20 / 18 |
| Progression-free interval (PFI) | 9,051 / 3,006 | 32 | 1.132 (1.091–1.175) | 1.072 (1.032–1.113) | 23 / 23 |
| Disease-specific survival (DSS) | 7,127 / 1,752 | 24 | 1.212 (1.152–1.274) | 1.130 (1.075–1.188) | 20 / 19 |

**Table 1. TCGA outcomes.** Intervals are descriptive. Each displayed HR had permutation q = 0.013 within its endpoint. The six estimates reached the same permutation floor. Age and pan-immune adjusted HRs were 1.290, 1.238 and 1.348 for CM08 and 1.168, 1.124 and 1.196 for CM04. These adjusted estimates are descriptive. The same patients contribute to multiple endpoints. Stage, tumour purity and the independent contributions of the two scores remain unresolved.

[![Progression and survival in TCGA](assets/publication/atlas31_article/fig3.png)](assets/publication/atlas31_article/fig3.png)

**Figure 3. Progression and survival in TCGA**　**a**, Cancer-stratified log₂ HRs before covariate adjustment. Asterisks denote permutation q < 0.05 within endpoint. **b**, HRs before and after age and pan-immune adjustment. **c**, OS estimates by cancer type, ordered by CM08. Points and lines show HRs and descriptive 95% intervals on a log scale. [SVG](assets/publication/atlas31_article/fig3.svg)

<a name="fig4"></a>

### 4　Vascular composition recurs in spatial neighbourhoods

CM06 (tip endothelial cells and pericytes) correlated inversely with parenchymal TNF, MHC and interferon programmes (ρ = −0.190, −0.108 and −0.090). CM07 (venous endothelium) shared weaker inverse MHC and interferon associations (−0.093 and −0.080). Its TNF association was inconclusive (−0.034, q = 0.451). CM07 also correlated inversely with hypoxia (−0.241).

[![TNBC histology, Xenium niches and cell states in four fields](assets/publication/atlas31_article/fig4a.png)](assets/publication/atlas31_article/fig4a.png)

**Figure 4A. Pretreatment TNBC histology and Xenium maps from Yan et al.** **g**, Each haematoxylin and eosin (H&E) field sits above its corresponding niche map. Black boxes locate W1–W4. **h,i**, Read down from morphology to niche assignment and then cell identity. **j,k**, Read left to right in the same order. Bars beside the maps count cells by state in the highlighted niche. Scale bars, 100 μm. [Source notes](assets/publication/atlas31_article/README.md#histology)

> Adapted from Yan Y et al., *Nature* (2026), [Fig. 5g–k](https://doi.org/10.1038/s41586-026-10469-9), © The Author(s) 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Panels cropped and rearranged with original labels and scale bars retained.

**Two dense immune fields have different cellular compositions.** Both W1 and W2 contain many closely packed, dark nuclei. In W1 (N2, 360 cells), the cell map resolves interferon-associated T cells and macrophages. In W2 (N9, 403 cells), B cells dominate a lymphoid aggregate. The molecular labels come from Xenium. Nuclear density alone cannot distinguish these immune contexts.

**Two tumour fields share an EMT programme.** In W3 (N4, 68 cells), M10 tumour cells occur alongside angiogenesis-associated macrophages. In W4 (N8, 45 cells), the M10 population appears with cancer-associated fibroblasts. The windows illustrate how neighbouring cells can differ around a shared malignant state. Counts refer to selected examples and cannot estimate prevalence or response.

**From selected fields to the full cohort.** Yan et al. defined ten niches (N1–N10). We independently clustered ten-neighbour compositions within each cancer, yielding eight TNBC, twelve melanoma and eight renal neighbourhoods (CN). The TNBC samples come from the same study. We lack the coordinate transforms needed to place our CN labels on these sections. The fields illustrate morphology, and all estimates below use cohort tables. No one-to-one N–CN mapping or independent histological validation is assumed.

In 6,531,369 quality-filtered Xenium cells, CM06 matched a melanoma pericyte–tip endothelial neighbourhood (cosine 0.824). CM07 matched endothelial–fibroblast neighbourhoods in melanoma and renal cell carcinoma (RCC, 0.917 and 0.874). [Full comparisons for selected neighbourhoods](assets/publication/atlas31_abc/spatial.tsv)

[![Spatial neighbourhoods in three cancers](assets/publication/atlas31_article/fig4.png)](assets/publication/atlas31_article/fig4.png)

**Figure 4B. Spatial neighbourhoods in three cancers**　**a**, Mean standardised programme scores for all 28 neighbourhoods, with colour capped at ±2. **b**, Compositional cosine similarity to all 13 modules. A dot marks the highest value per row. **c**, Cell fractions by compartment. Row numbers are local to each cancer. **d,e**, Median neighbourhood fractions by chemotherapy response in TNBC and adjusted pCR minus RD differences. [SVG](assets/publication/atlas31_article/fig4.svg)

**Reading across a row of Fig. 4B.** TNBC CN03 has similar cosines for CM06 and CM07 (0.664 and 0.648). Selecting the maximum conceals this near tie. CN03 and inflammatory CN08 both concentrate in the stromal/margin compartment (71.5% and 73.5% of their cells). Only 10.2% of CN08 cells lie in B-cell aggregates. Thus location alone cannot distinguish the two neighbourhoods. [Pooled cell counts](runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/TNBC_Xenium5K/cn_centroids_k10.tsv) weight larger samples more heavily. Panels d and e return to the patient as the unit of comparison.

#### Pretreatment TNBC tissue addresses chemotherapy response

The 44 TNBC specimens were collected before neoadjuvant chemotherapy [13]. In the 25 patients with pathological complete response (pCR), inflammatory CN08 had a median fraction of 5.95%, compared with 3.37% in 19 patients with residual disease (RD). Perivascular CN03 showed the reverse ordering (13.84% versus 15.55%). Permutation P values after adjustment for depth and malignant fraction were 0.0390 and 0.0362. Both BH q values were 0.156. Across five specifications of CN08, including a compositional transform, q ranged from 0.156 to 0.328. Repeated specifications reuse the same patients. This analysis revisits a published chemotherapy cohort and cannot validate an ICI association.

<a name="fig5"></a>

### 5　Inflammatory transcription, tissue composition and clonal change provide complementary evidence

CM03, a multilineage interferon-stimulated gene (ISG) module containing plasmacytoid dendritic cell features, correlated with parenchymal interferon (ρ = 0.413, 46/52 sources in the same direction) and MHC programmes (ρ = 0.236). Its 30-gene score draws on eight lineages, with only two genes assigned to dendritic cells. We cannot infer plasmacytoid dendritic cell abundance from this score.

Using an independent measurement, the [ICI atlas analysis](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) associated changes in the fraction of tumour CD8 cells belonging to expanded clones with changes in a CXCL9 myeloid programme (71 patients, five sources, ρ = 0.474, permutation q = 0.0105). The GZMK-associated minus terminal exhaustion interaction had concordant signs for imaging and pathological outcomes but q = 0.220 and 0.080, respectively. A [stricter clonal analysis](runs/20261227_ici_clonal_multisource_closeout_v1.md) could not evaluate the imaging endpoint and did not support the pathological association. Coordinated change therefore remains distinct from clinical response.

[![Clonal dynamics and immune programmes](assets/publication/atlas31_article/fig5.png)](assets/publication/atlas31_article/fig5.png)

**Figure 5. Clonal dynamics and immune programmes**　**a**, Correlations of three TCR measures with seven programme changes. Asterisks mark BH q < 0.05 across 21 tests. **b**, Expanded fraction changes, with patient counts and q values. **c,d**, Mean paired changes in responders (R) and non-responders (NR) by imaging (41–76 pairs) or pathology (59–62 pairs). **e**, Time × response coefficients from separate mixed models. None passed 5% FDR within the nine-axis families. [SVG](assets/publication/atlas31_article/fig5.svg)

Immune hubs, tertiary lymphoid structures and helper-cell niches have been described in other tissues [4,5,7]. Spatial clustering identified CXCL9 myeloid neighbourhoods enriched for CXCL13 CD4 or exhausted CD8 features, mostly outside B-cell aggregates. Their closest reference module differed by tumour type. In TNBC, melanoma and RCC the CM03 cosines were only 0.308, 0.345 and 0.218. The [200 µm autocorrelation analysis](runs/20261227_ici_triad_grid_autocorr_v1.md) and [external paired study](runs/20261226_ici_triad_external_validation_v1.md) supported individual associations without confirming a unified three-cell structure. These measurements provide context for CM03 but cannot validate its cellular identity.

<a name="fig6"></a>

### 6　Immunotherapy associations depend on cohort composition

Five studies contributed to two overlapping sets of four immune checkpoint inhibitor (ICI) cohorts. We analysed survival and response separately.

In four ICI cohorts (107 responders, 337 non-responders), CM06 had the largest negative response contrast (g = −0.307, model q = 0.082). CM07 showed a smaller contrast (−0.234, q = 0.123). None of the 13 response contrasts met model q < 0.05. Estimated I² was zero for both scores, with only four cohorts available. CM06 survival estimates varied across cohorts (pooled HR = 1.158, I² = 65%). These data do not establish a vascular mechanism of ICI resistance.

CM03 was the only score with model q < 0.05 in the mixed survival analysis (487 patients, 321 events, three OS cohorts and one progression-free survival cohort). The combined HR was 0.838 (model q = 0.024). Restriction to OS yielded HR = 0.835 (460 patients, 300 events, model q = 0.028). IMvigor210 contributed 73% of the full survival weight and 66% of the CM06 response weight. Excluding it yielded CM03 HR = 0.864 (model interval 0.649–1.151) and CM06 g = −0.206 (−0.588 to 0.176). Excluding Rose2021 also weakened CM03 evidence (model q = 0.201).

**Table 2. External ICI outcomes for the interferon and vascular scores.** Survival combines three overall survival cohorts and one progression-free survival cohort. Response contrasts use Hedges g for responders minus non-responders. Each outcome was corrected across 13 scores. [Full estimates and omissions](assets/publication/atlas31_abc/sensitivity.tsv)

| Outcome | Score | Pooled effect | 95% model interval | Model q |
|---|---|---:|---:|---:|
| Survival | CM03 | HR 0.838 | 0.749 – 0.936 | 0.024 |
| Survival | CM06 | HR 1.158 | 0.836 – 1.603 | 0.586 |
| Survival | CM07 | HR 1.079 | 0.903 – 1.290 | 0.586 |
| Response | CM03 | g 0.279 | 0.058 – 0.501 | 0.082 |
| Response | CM06 | g -0.307 | -0.529 to -0.086 | 0.082 |
| Response | CM07 | g -0.234 | -0.456 to -0.013 | 0.123 |

[![External ICI cohorts and influence analysis](assets/publication/atlas31_article/fig6.png)](assets/publication/atlas31_article/fig6.png)

**Figure 6. External ICI cohorts and influence analysis**　**a,b**, Pooled survival HRs and response contrasts across all 13 signatures. **c,d**, Cohort estimates for CM03 and CM06. Square size increases with sample size. Diamonds mark pooled estimates. **e,f**, Each row omits the indicated cohort. Excluding Jung2019 restricts survival to OS. Intervals are descriptive normal-reference 95% intervals. Negative g indicates a lower score in responders. [SVG](assets/publication/atlas31_article/fig6.svg)

[All 130 estimates](assets/publication/atlas31_abc/sensitivity.tsv)

<a name="discussion"></a>

## Discussion

The clearest clinical observation was the adverse association of two bulk signatures across TCGA endpoints. The clearest spatial correspondence involved vascular cell populations. The clonal analysis supplied a third kind of evidence, linking changes within individuals to a myeloid inflammatory programme. These observations give different answers to prognosis, tissue architecture and immune dynamics. Comparing treated cohorts with TCGA cannot estimate a treatment interaction.

Prior work links FAP-positive fibroblasts with SPP1 macrophages [10] and CXCL9–SPP1 polarity with wider cellular programmes [6]. The question raised here is whether SELE-associated endothelial features retain information beyond a macrophage–fibroblast signature and stromal content. CM07’s inverse hypoxia association also argues against treating vascular abundance as a surrogate for hypoxic stroma. Regimen-specific vascular associations in renal cancer [11,12] make a controlled treatment comparison particularly important.

The original module stability failures are the strongest limitation. Bulk expression can reflect malignant transcription or lineage abundance, and a cosine based on coarse cell classes can favour a dominant lineage. A signature may retain prognostic utility while its proposed cellular interpretation fails. The tested ligand–receptor pairs supplied no corrected pseudobulk support (0/650). No inference of signalling direction follows. Independent reconstruction, matched random signatures, adjustment for stage and purity, and validation beyond established inflamed expression profiles [8] should precede any proposed clinical use.

<a name="conclusion"></a>

## Conclusion

CM08 and CM04 warrant a joint prognostic test in independent, stage-matched samples. Vascular neighbourhoods offer a spatial target for validation. The CD8–CXCL9 association motivates longitudinal study of immune activation. None of these observations currently supports selecting treatment for an individual patient.

<a name="methods"></a>

## Methods

### Reference construction and cell accounting

We counted the separate [Atlas31 routes](runs/20261220_atlas31_hierarchy_v2.md) using the released L4 table and the Tissue-specific Annotation 1 crosswalk. Matching used the unit identifier and barcode suffix, then a unique barcode core within the unit. The [later CNV reassessment](runs/20261220_cnv_recall_v1.md) identified 928,769 malignant cells in the broader integration v2 collection. Its published totals do not resolve the Atlas31 Tissue intersection. We retained the versioned Tissue count and did not add the later total. A joint embedding and refitting of the 13 modules with malignant cells remain outstanding.

### Programme measurements and statistical tests

The [extraction code](scripts/atlas31_v14/confound_extract.py) pooled epithelial, melanocytic, hepatocyte, neuroendocrine and Malignant_Other cells passing the base filter by library. Libraries required at least 50 parenchymal cells and 1,000 parenchymal UMIs. Gene expression was transformed as log₂(CPM + 1) and standardised across measured units with at least 20 observations per gene. Missing measurements were excluded. The archived Mal_ prefix denotes the programme definition. The extraction did not select cells by Annotation 1 malignancy calls.


**Design.** We synthesised a [post hoc rerun](docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md) and performed a separate [aggregate audit](docs/ATLAS31_ABC_AGGREGATE_AUDIT.md). Group and cluster keys identified the Atlas31 labels. Only cluster-level module identifiers are used. The [eight 12-gene panels](scripts/rerun_abc_20261227/trackC_01_atlas31_biology_liana.py) operationalised parenchymal programmes informed by earlier work [9]. Each required measurement of at least half the genes. Rank-transformed module activities and programme scores were residualised for source, cancer code, capture scope and parenchymal depth. We evaluated 2,000 within-source permutations and BH correction across 13 × 8 comparisons. Sampling units need not represent unique patients.

**Spatial and longitudinal data.** The [spatial study](runs/20261227_rerun_trackB_xenium_cn_v1.md) clustered ten-neighbour cell composition separately for TNBC, melanoma and RCC without outcome labels. Module members were mapped to broad spatial states by label rules. Cosines excluded malignant and non-malignant epithelial dimensions. The labels identify 8 TNBC, 12 melanoma and 8 RCC neighbourhoods. We compared eight TNBC neighbourhoods within each specification using 5,000 permutations. Spatial regions and cells were not treated as independent clinical outcomes. The ICI resource contains 400 patients in 16 cohorts. For TCR change, expansion denoted the cell fraction in clonotypes observed at least twice. We centred paired changes within source, calculated pooled Spearman correlation and used 2,000 within-source permutations with BH across 21 comparisons.

**Bulk projection.** The [projection code](scripts/rerun_abc_20261227/trackC_02_tcga_and_ici_bulk.py) selected 30 lineage-informed genes per module. Available gene z scores were averaged within cancer or cohort. TCGA used cancer-stratified Cox models with within-cancer standardised scores, ≥30 patients and ≥10 events per included cancer [14]. The implementation used 500 within-cancer score permutations instead of the planned 1,000. Its exception handler does not count failed fits separately. Successful permutation counts require verification before submission. Age and an immune proxy (PTPRC, CD3D, CD8A, C1QA and MS4A1) entered sensitivity models.

**External synthesis.** IMvigor210, Hugo2016 and Rose2021 contributed to both analyses. Riaz2017 contributed response only and Jung2019 contributed PFS only. Response definitions vary, including handling of stable disease. We fitted restricted maximum likelihood models to published repository log HRs and Hedges g with their sampling variances. BH was applied separately to 13 scores for each endpoint and omission. Pooled model results lack a joint permutation test and matched-gene calibration. We use them descriptively under the repository's [evidence rules](GUARDRAILS.md). No patient-level records were reanalysed in the audit.

<a name="data"></a>

## Data and code availability

[Aggregate tables and study report](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) · [Audit and figure code](scripts/audit_atlas31_abc.py) · [Prior IFN analysis](IFN_20261227.md) · [Vascular preprint](PREPRINT_20261214.md)

[Source tables and figures](assets/publication/atlas31_article/README.md) · [Plotting code](scripts/plot_atlas31_article.py) · [Histology extraction](scripts/extract_atlas31_histology.sh)

## Declarations

This secondary analysis uses archived results. This draft requires individual source citations, cohort overlap checks, ethics and reuse documentation, authorship, contributions, affiliations, funding and disclosures before submission.

<a name="references"></a>

## References

1. Luca BA et al. [Atlas of clinically distinct cell states and ecosystems across human solid tumors](https://doi.org/10.1016/j.cell.2021.09.014). Cell (2021).
2. Yang X et al. [Single-cell profiling defines cellular ecosystems and malignant cell state coupling across pan-cancer tumor microenvironments](https://doi.org/10.1186/s12943-026-02741-3). Molecular Cancer (2026).
3. Jerby-Arnon L, Regev A. [DIALOGUE maps multicellular programs in tissue from single-cell or spatial transcriptomics data](https://doi.org/10.1038/s41587-022-01288-0). Nature Biotechnology (2022).
4. Pelka K et al. [Spatially organized multicellular immune hubs in human colorectal cancer](https://doi.org/10.1016/j.cell.2021.08.003). Cell (2021).
5. Cho KS et al. [Pan-cancer spatial atlas of tertiary lymphoid structures](https://doi.org/10.1126/science.adz2742). Science (2026).
6. Bill R et al. [CXCL9:SPP1 macrophage polarity identifies a network of cellular programs that control human cancers](https://doi.org/10.1126/science.ade2292). Science (2023).
7. Magen A et al. [Intratumoral dendritic cell–CD4⁺ T helper cell niches enable CD8⁺ T cell differentiation following PD-1 blockade in hepatocellular carcinoma](https://doi.org/10.1038/s41591-023-02345-0). Nature Medicine (2023).
8. Ott PA et al. [T-cell-inflamed gene-expression profile, programmed death ligand 1 expression, and tumor mutational burden predict efficacy in patients treated with pembrolizumab across 20 cancers](https://doi.org/10.1200/JCO.2018.78.2276). Journal of Clinical Oncology (2019).
9. Gavish A et al. [Hallmarks of transcriptional intratumour heterogeneity across a thousand tumours](https://doi.org/10.1038/s41586-023-06130-4). Nature (2023).
10. Qi J et al. [Single-cell and spatial analysis reveal interaction of FAP⁺ fibroblasts and SPP1⁺ macrophages in colorectal cancer](https://doi.org/10.1038/s41467-022-29366-6). Nature Communications (2022).
11. McDermott DF et al. [Clinical activity and molecular correlates of response to atezolizumab alone or in combination with bevacizumab versus sunitinib in renal cell carcinoma](https://doi.org/10.1038/s41591-018-0053-3). Nature Medicine (2018).
12. Motzer RJ et al. [Molecular subsets in renal cancer determine outcome to checkpoint and angiogenesis blockade](https://doi.org/10.1016/j.ccell.2020.10.011). Cancer Cell (2020).
13. Yan Y et al. [Ecotypes of triple-negative breast cancer in response to chemotherapy](https://doi.org/10.1038/s41586-026-10469-9). Nature (2026). [GSE348499](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348499).
14. Liu J et al. [An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics](https://doi.org/10.1016/j.cell.2018.02.052). Cell (2018).

<a name="extended"></a>
<a name="supplement"></a>

## Extended results and earlier work

[All-module clinical comparison](assets/publication/atlas31_abc/overview.png) · [Interferon study](IFN_20261227.md) · [Two-scale paper](PREPRINT_20261214.md) · [Earlier results](docs/homepage/PROGRESS_20261227.en.md) · [Data inventory](docs/homepage/DATA_AND_FIGURES_20261227.md)

<a name="f9"></a>

### Malignant–TME coupling factor F9 and Xenium 5K spatial validation (`integration_v2`)

In six-view pseudobulk MOFAcell on `integration_v2` (4,720,931 cells; 1,150 units across 65 sources), **Factor 9 (F9)** was the sole malignant–TME coupled factor passing all pre-registered criteria (malignant hypoxia/p-EMT/squamous states coupled with inflammatory CAFs, *SPP1*/*CXCL1–3* macrophages, activated Treg/*CXCL13* T/NK and *PGF* angiogenic endothelium; retained at 94–100% across CNV `hc`/`strict` tiers and reproduced by CNV-strict full refit, |*r*| = 0.929). Across three independent Xenium 5K cohorts (TNBC, RCC and melanoma), within-section 100 µm local covariation (**SP1**) and malignant hypoxia gradients with distance to the nearest endothelial cell (**SP2**) argue against a purely ex vivo ischaemia artefact. **Limitation:** F9 derives from `integration_v2`; after upgrading to Atlas31 L4 v1.4, MOFAcell (10 TME views) passed only stress-dominated Factor 1 and Factor 5 and has not yet incorporated a malignant view.

[![F9 malignant–TME coupling and spatial validation](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.png)](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.png)

**Figure S-F9. Pan-cancer malignant–TME coupling factor F9 and spatial validation across three Xenium 5K cohorts.** **A**, Multi-view *R*² and pre-registered factor gates (F1–F10). **B**, Top signed F9 loadings across five active views and Gavish et al. (2023) malignant metaprogram correlations (*n* = 994 units). **C**, Stress/shared-gene ablation (71–88% retained), CNV-confidence tiers (94–100% retained) and cross-setting/CNV-strict refit weight matches. **D**, Representative anonymized TNBC Xenium 5K section (100 µm grid; scale bar, 1 mm). **E**, SP1 within-section 100 µm local covariation across TNBC (*n* = 44 patients), RCC (*n* = 10 patients / 42 sections) and melanoma (*n* = 15 sections) with full and lineage-specific signatures plus sensitivity checks. **F**, SP2 malignant hypoxia trajectories and malignant-specific-null-adjusted gradients Δ*ρ* across vessel-distance bins (0–25 to >200 µm; TNBC and melanoma pass, RCC non-significant in VHL/HIF-constitutive context). [Vector PDF](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.pdf) · [Figure sources](assets/publication/f9_malignant_tme_spatial/README.md) · [MOFAcell run](runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md) · [TNBC spatial](runs/20261209_F9_spatial_TNBC_v1.md) · [RCC/MEL replication](runs/20261209_F9_spatial_replication_RCC_MEL_v1.md)
