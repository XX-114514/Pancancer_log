# PanCancer · Cellular modules in the tumour microenvironment

**14 December 2026 · Integrated working draft**　 [English PDF](assets/publication/preprint-20261214/PanCancer-EN.pdf) · [中文 PDF](assets/publication/preprint-20261214/PanCancer-ZH.pdf)

Both PDFs include all 11 main figures and 18 supplementary figures. The overview below covers the November version.

**English** · [简体中文](README.zh-CN.md)　|　[Fig. 1](#atlas) · [Fig. 2–4](#modules) · [Fig. 5](#spatial) · [Fig. 6](#tex) · [Fig. S1](#bulk) · [Data & code](#data)

*Pan-cancer single-cell atlas defines cellular modules and exhausted CD8⁺ T-cell coupling in tumour microenvironments*
Xin Xiong, Kun Wang, Haoyang Cai · Preprint v4 · 29 November 2026

Which cell states rise and fall together across tumours? We found that patients with a higher fraction of exhausted CD8⁺ T cells (Tex) tended to have higher fractions of two CD4⁺ states, FOXP3⁺ regulatory T cells (Treg) and CXCL13⁺ peripheral-helper-like T cells (Tph). **Each tracked Tex, yet the two CD4⁺ states varied largely independently of one another.**

Two cohorts held out from discovery reproduced the pattern. The pooled patient-level Treg–Tex correlation was **ρ = 0.53 (95% CI 0.17–0.76)**. A separate test in bulk RNA found no clear association with immunotherapy response.

<a id="atlas"></a>
## 1 · Which cells enter each analysis?

The discovery collection provides the first module estimates. We then reprocessed whole-tissue datasets and resolved 44 identities in a non-malignant tumour microenvironment (TME) reference. Figure 1a shows coverage of the harmonised atlas across 28 cancer labels. Panels b and c show the same reference cells coloured first by compartment and then by identity. The resources overlap, so their cell counts cannot be added.

| Resource | Cells | Sources / units |
| --- | --- | --- |
| Pan-cancer discovery collection | 4,676,787 | 54 GEO series; 1,322 samples |
| Harmonised pan-cancer atlas | 4,720,931 | 72 sources; 1,258 units; 1,014 patients |
| Non-malignant TME atlas | 3,347,659 | 70 sources (2 excluded at source level) |
| TME identity reference | 1,974,309 | 70 sources; 1,196 units |
| Immunotherapy compendium | 2,670,057 | 9 collections; 400 libraries |
| Curated T-cell states | 276,787 | 6 sources |

[![Figure 1. Tissue coverage, reference UMAPs and RNA markers](assets/publication/preprint-v4/Fig1.png)](assets/publication/preprint-v4/Fig1.png)

[Table 1 · Processing and figure map](assets/publication/preprint-v4/Main_Table_1_en.tsv) · [S2 · 72 sources](assets/publication/preprint-v4/Table_S2_source_registry.tsv) · [S3 · 44 identities](assets/publication/preprint-v4/Table_S3_Figure1_identity_number_key.tsv)

<a id="modules"></a>
## 2 · What makes a module reproducible?

**Figure 2 · Source effects**
CoVarNet groups cell states whose fractions co-vary across samples. Even within one cancer type, the result can depend on the contributing studies. Across 34 groups of cell-state pairs measured in multiple sources, 14 descriptive intervals lay above zero, two below and 18 crossed zero. We therefore examined associations within sources and repeated fits after dropping each source in turn.

[![Discovery modules and within-cancer variation](assets/publication/preprint-v4/Fig2.png)](assets/publication/preprint-v4/Fig2.png)

**Figure 3 · From frequencies to members**
A sorted sample can record zero for a lineage the experiment never captured. Scaling each state to its own range also raised the simulated weight of rare noise nodes from 0% to 2.7–5.4%. In the immunotherapy module TM2, five of seven network members had factor weights ≤ 0.007. We checked the weights directly and revisited the annotations. A cluster labelled by CTLA4 had grouped Treg and CXCL13⁺ CD4⁺ cells together.

[![Scaling, rank selection, node weights and re-annotation](assets/publication/preprint-v4/Fig3.png)](assets/publication/preprint-v4/Fig3.png)

[Table 2 · Seven checks and their implications](assets/publication/preprint-v4/Main_Table_2_en.tsv)

**Figure 4 · Reading the catalogue**
DM01–09, RM01–15 and TM1–4 come from separate fits to the discovery collection, TME reference and immunotherapy compendium. Read each row below as one reference module. Treg and Tex passed the membership filter in all 15, so their presence alone cannot identify a specific pairing. The next two analyses ask where cells occur in tissue and how their proportions vary across patients.

[![Fifteen reference modules by lineage and source](assets/publication/preprint-v4/Fig4.png)](assets/publication/preprint-v4/Fig4.png)

[S1a · Summary](assets/publication/preprint-v4/Table_S1a_reference_module_summary.tsv) · [S1a · Members](assets/publication/preprint-v4/Table_S1a_reference_module_members.tsv)

<a id="spatial"></a>
## 3 · Does a known vascular pairing appear in tissue?

**Figure 5 · Vascular positive control**
RM12 pairs ESM1⁺ tip-like endothelial cells with RGS5⁺ pericytes. Across two breast and two clear-cell kidney cancer Visium sections, their inferred abundances tracked together after adjustment for total and epithelial abundance (partial ρ = 0.443–0.569). Cell-resolved imaging gave more limited support. Only 3 of 13 directional neighbour tests passed joint q < 0.05. This control tests the vascular pair only.

[![Vascular co-abundance and imaging neighbourhood tests](assets/publication/preprint-v4/Fig5.png)](assets/publication/preprint-v4/Fig5.png)

<a id="tex"></a>
## 4 · Two CD4⁺ partners of exhausted CD8⁺ T cells

**Figure 6 · Patient-level replication**
We re-annotated 276,787 T cells from six sources. For each sample we measured Treg and Tph as fractions of CD4⁺ cells and Tex as a fraction of CD8⁺ cells. The pattern survived removal of each source and emerged again when we fitted modules from scratch in the replication cohorts. The separately annotated TME reference shared three GEO series with the immunotherapy compendium, so it provides an annotation check.

[![Cohort estimates, module weights and source-adjusted correlations](assets/publication/preprint-v4/Fig6.png)](assets/publication/preprint-v4/Fig6.png)

| Stratum | Units | ρ Treg–Tex (P) | ρ Tph–Tex | ρ Treg–Tph |
| --- | --- | --- | --- | --- |
| HNSCC pre-treatment (discovery) | 26 patients | 0.42 (0.031) | 0.25 | −0.27 |
| ccRCC primary (discovery) | 13 patients | 0.61 (0.027) | 0.53 | 0.45 |
| TNBC (discovery) | 32 units | 0.31 (0.088) | 0.61 | 0.09 |
| TNBC pre-treatment (replication) | 13 patients | 0.63 (0.021) | 0.69 | 0.25 |
| NSCLC tumour (replication) | 15 patients | 0.43 (0.11) | 0.46 | 0.09 |
| Adjacent normal lung (control) | 12 patients | −0.11 (0.73) | 0.15 | 0.34 |

Table 3 shows Spearman correlations. The discovery TNBC series has 32 sample units without verified patient identifiers. The two replication cohorts comprise triple-negative breast cancer (TNBC) and non-small-cell lung cancer (NSCLC). The NSCLC estimate alone is uncertain. Adjacent normal lung showed no detectable Treg–Tex correlation. These observations leave direct cell contact and causal direction open.

[Table 3 · Full estimates](assets/publication/preprint-v4/Main_Table_3_en.tsv) · [S1b · Factor weights](assets/publication/preprint-v4/Table_S1b_curated_CoVarNet_W_shares_SUPPLEMENT_ONLY.tsv) · [S1c · Adjusted edges](assets/publication/preprint-v4/Table_S1c_curated_source_adjusted_edges_SUPPLEMENT_ONLY.tsv)

<a id="bulk"></a>
## 5 · Does the association translate to treatment response?

**Figure S1 · Bulk RNA**
No Tph marker met the specificity criterion in bulk RNA. In two held-out melanoma cohorts treated with anti-PD-1 (Liu 2019 and Gide 2019), the Treg × Tex score yielded a pooled response odds ratio of **1.34 (95% CI 0.68–2.65)**. The interval includes 1. These data do not establish a predictive biomarker.

[![Response odds ratios by cohort](assets/publication/preprint-v4/FigS1.png)](assets/publication/preprint-v4/FigS1.png)

<a id="data"></a>
## Data, code and project history

- [Figures and aggregate tables](assets/publication/preprint-v4/) · Cell-level objects, patient records and full fits are available from the corresponding authors on reasonable request.
- [Figure and table scripts](https://github.com/XX-114514/Pancancer_code/tree/1e2a2ee140bb22399fcc35c2144ab0701eaf36ef/preprint_v3) · [Analysis snapshot](https://github.com/XX-114514/Pancancer_log/tree/54b3003cfa120bf34185471a5b26862c0f041dff) · v4 cites the v3 plotting scripts. Reproduction requires the frozen inputs.
- [Follow-up UMAPs and integration benchmark](assets/publication/20261214_umap_integration/README.md) · [Status](STATUS.md) · [Roadmap](ROADMAP.md) · [Previous homepage](https://github.com/XX-114514/Pancancer_log/blob/16cdea22512d99565d57138c365242ef28a22ba9/README.md)
