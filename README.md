<a name="top"></a>

# Cellular modules in a pan-cancer atlas reveal T-cell partnerships and vascular gradients of malignant hypoxia

**Xin Xiong, Kun Wang and Haoyang Cai**　·　14 December 2026 · Revised working preprint　·　**English** / [简体中文](README.zh-CN.md)

[Abstract](#abstract) · [Atlas](#fig1) · [Spatial modules](#fig3) · [T-cell states](#fig5) · [Vasculature](#fig9) · [Discussion](#discussion) · [Future imaging](#validation) · [Methods](#methods) · [Data](#data) · [References](#references) · [Supplement](#supplement)

> **Can a single atlas recover the T-cell module?** In [579 sampling units](#atlas-only), unsupervised clustering grouped Tex, Treg and CXCL13⁺ CD4⁺ cells. Tex–Tph persisted across all three designs. The strength of Tex–Treg depended on how cell proportions were calculated. [Compare the two representations in Figure 5f–g](#fig5fg).

<a name="abstract"></a>

## Abstract

Which cell states vary together across tumours, and where do their associations appear in tissue? We assembled a harmonised atlas of 4,720,931 cells from 72 sources spanning 28 cancer labels. Across 1,196 sampling units, 44 microenvironmental identities formed 15 overlapping composition modules. A separate analysis of spatial neighbourhoods identified ten modules recurring across at least three cancer types. We followed two relationships from the atlas into tissue.

Exhausted CD8⁺ T cells (Tex) co-varied with regulatory (Treg) and CXCL13⁺ helper-like (Tph) CD4⁺ cells. Two held-out cohorts reproduced the three-state module, and so did the reference atlas on its own: unsupervised clustering of 12 T/NK identities across 579 sampling units from 50 sources and 22 cancer types grouped the three states together without external data. Within that reference, Tex–Tph was the edge that survived every control, whereas Tex–Treg fell to the level of a background CD8⁺ comparison once compositions were expressed free of a shared denominator. Among 72 colorectal cancer patients, malignant MHC-II expression tracked Tph more strongly than Treg conditional on Tex (difference in partial correlations 0.579, 95% interval 0.206–0.929). The excess of chemokine-positive neighbours around helper-like cells weakened after matching within tissue regions.

Endothelial and mural cells recurred together in tissue. Malignant and endothelial expression programmes co-varied within breast, kidney and melanoma sections. Malignant hypoxia scores increased with distance from endothelium in triple-negative breast cancer and melanoma, with no clear gradient in clear-cell renal cancer. Together these results distinguish recurrent cellular organisation from the tissue conditions under which particular states appear.

<a name="intro"></a>

## Introduction

Tumours with similar immune cell counts can differ in how immune, stromal and vascular cells are organised. Spatially organised immune hubs, cell-state ecosystems and cross-tissue cellular modules offer complementary views of this organisation [1–3]. One starts with location, another with repeated combinations of states. The connection between the two is an empirical question.

We used variation across tumours to identify candidate relationships, then asked which ones could be detected within tissue. Two observations motivated closer study. Exhausted CD8⁺ cells appeared alongside several CD4⁺ states, raising the question of whether those partners shared the same environment. Endothelial cells appeared alongside mural cells and malignant stress programmes, raising a second question about how vascular organisation relates to malignant cell state.

[↑ Contents](#top)

<a name="fig1"></a>

## 1 | A common reference for variation across tumours

[![1 | A common reference for variation across tumours](assets/publication/atlas-web-20261214/Fig1.png)](assets/publication/atlas-web-20261214/Fig1.png)

**Figure 1. Pan-cancer coverage and cellular identities.** The same 4,720,931 cells are coloured by compartment (a) and cancer label (b). A second embedding shows the non-malignant tumour microenvironment (TME) by lineage (c) and identity (d). The numbered key resolves 1,974,309 cells into 44 identities. Grey points retain the remaining TME cells as context.

The atlas comprises 1,258 sampling units from 1,014 patients. The non-malignant view contains 3,347,659 cells from 70 sources. We used the identity reference to ask how the balance of states within each lineage varies across samples.

<a name="fig2"></a>

## 2 | Fifteen modules organise recurrent combinations of cell states

We measured each cell state as a fraction of its parent lineage. This lets two samples with different overall T-cell content be compared for their balance of T-cell states. Applying CoVarNet [3] to 1,196 units identified 15 overlapping reference modules (RM01–RM15). Each module combines states whose proportions tend to vary together across samples.

[![2 | Fifteen modules organise recurrent combinations of cell states](assets/publication/preprint-v4/Fig4.png)](assets/publication/preprint-v4/Fig4.png)

**Figure 2. Reference modules.** Each row shows the lineages represented among network members, the breadth of high activity across sources and the non-lymphoid states that distinguish the module. Numbers beside coverage bars give the share from the largest contributing source. Dots mark modules containing all three T-cell states of interest. The original panel reference to the membership check corresponds to Figure S2c here.

High-activity units came from 12 to 48 sources per module. RM01 included ACKR1⁺ venous endothelium and PI16⁺ fibroblasts. RM04 included arterial endothelium and smooth muscle. RM11 and RM12 both contained ESM1⁺ tip-like endothelium and FOLR2⁺ macrophages, with RGS5⁺ pericytes also present in RM12. Several other modules contained mature regulatory dendritic cells.

The same T-cell states appeared in different settings. Seven modules included the CXCL13⁺ CD4⁺, FOXP3⁺ Treg and LAG3⁺ CD8⁺ nodes together. To distinguish their relationships, we examined the edges between states and the tissues in which they occurred. We used the endothelial–pericyte pair to ask whether the atlas could recover an anatomically expected association.

<a name="fig3"></a>

## 3 | Immune and vascular neighbourhoods recur in tissue

We identified neighbourhoods directly from cell positions in 11 Xenium cohorts. Ten cohorts spanning seven cancer types met the spatial stability criterion. Of 22 neighbourhood modules shared by at least two cohorts, ten occurred in at least three cancer types.

[![3 | Immune and vascular neighbourhoods recur in tissue](inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig3_maps.png)](inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig3_maps.png)

**Figure 3. Spatial module families in tissue.** Each point is coloured by the family assigned to its local neighbourhood. The maps show the section with the largest lymphoid-module fraction in each illustrated cohort. They illustrate the geometry of the neighbourhoods and cannot estimate their typical prevalence. The six family labels were assigned after matching.

Nine cell-class pairs met the proximity criterion in all seven cancer types. Endothelial and mural cells showed the strongest median enrichment within 50 µm (log2 observed to expected ratio 0.585). Enrichment persisted in the 15–50 µm annulus (0.439). The same directional consistency was seen for B and CD4⁺ cells, CD4⁺ and dendritic cells, CD8⁺ and dendritic cells, and plasma and CD4⁺ cells. These class-level relationships provided spatial support for recurring immune and vascular organisation. Finer state assignments required separate tests.

A stricter random matching control recovered a mean of 2.8 modules and a maximum of six. We therefore used the recurrent neighbourhoods to prioritise comparisons and tested specific relationships separately.

<a name="fig4"></a>

## 4 | Malignant states point to two tissue questions

To connect the microenvironment to malignant cell states, we added 25 malignant nodes to the 44 reference identities in 901 tumour units. Two sets of associations coincided with cell classes recurring in the spatial analysis. A malignant interferon and MHC-II programme tracked both LAG3⁺ CD8⁺ and CXCL13⁺ CD4⁺ cells. A malignant hypoxia programme tracked ESM1⁺ endothelium.

[![4 | Malignant states point to two tissue questions](assets/publication/atlas-web-20261214/Fig4.png)](assets/publication/atlas-web-20261214/Fig4.png)

**Figure 4. From cross-sample associations to spatial questions.** Panel a shows three selected relationships and their adjusted probabilities from two permutation tests. Panel b illustrates spatial modules (SM) derived from neighbourhood composition. The spatial analysis used broader cell classes. Spatial and reference modules have separate identifiers and no assumed one-to-one correspondence.

These associations were modest (r = 0.165–0.184) and sensitive to the multiplicity procedure. They passed minP correction, while none of the 1,100 pairs passed maxT. We treated the pairs as leads. For the immune branch, we asked whether two CD4⁺ partners of Tex differed in their association with malignant MHC-II. For the vascular branch, we asked whether malignant hypoxia varied with distance to endothelium or with a particular endothelial phenotype.

<a name="fig5"></a>

## 5 | Recovery of the T-cell module in one atlas and in held-out cohorts

To resolve the T-cell component, we curated 276,787 T cells from six sources and fitted modules to 12 CD4⁺ and CD8⁺ states. One module combined exhausted CD8⁺ T cells (Tex), FOXP3⁺ regulatory T cells (Treg) and CXCL13⁺ peripheral-helper-like CD4⁺ T cells (Tph). Removing any one source retained a closely matching module (cosine ≥ 0.956).

[![5 | Recovery of the T-cell module in one atlas and in held-out cohorts](assets/publication/preprint-v4/Fig6.png)](assets/publication/preprint-v4/Fig6.png)

**Figure 5. Recurrence of the T-cell module.** Patient or sample-unit correlations (a), module weight shares (b), source-adjusted edges (c) and the corresponding reference network (d). The paired treatment comparison (e) is exploratory. Designs A, B and R use original units, baseline units and replication cohorts, respectively. Panels a, c and d use compartment-internal fractions.

Treg/CD4⁺ and Tex/CD8⁺ were positively correlated in head and neck cancer (26 patients), renal cancer (13 patients) and triple-negative breast cancer (TNBC, 32 sampling units). In two cohorts held out from discovery, the correlations were 0.63 in TNBC (13 patients) and 0.43 in non-small-cell lung cancer (15 patients). The pooled estimate was **ρ = 0.53 (95% CI 0.17–0.76)**. Adjacent normal lung showed no clear relationship (ρ = −0.11, 12 patients).

Fitting the held-out cohorts from scratch recovered a module with weights of 0.43 for Tex, 0.36 for Tph and 0.21 for Treg. In the source-adjusted network, Tex connected to Tph and Treg, with little evidence of a direct Tph–Treg edge under these compartment-internal fractions.

<a name="atlas-only"></a>

### Recovery within the frozen reference atlas

We clustered the 12 T/NK identities in the 44-identity reference across **579 sampling units from 50 sources and 22 cancer types**. This analysis uses no external T-cell collection and adds no patients. We computed centred log-ratios (CLR) across the 12 identities, then centred each coordinate within source. With three, four or five clusters, Tex, Treg and the CXCL13⁺ CD4⁺ identity clustered together. Both control identities (GZMK⁺ CD8⁺ and IL7R⁺ CD4⁺ memory cells) remained outside. The cluster also included two proliferating states.

Across shared series, atlas and curated labels agreed at the sampling-unit level (Spearman ρ = 0.86 for Tex, 0.75 for Treg and 0.91 for Tph). The atlas Tex definition was broader. We use Tph as shorthand for the atlas CXCL13⁺ CD4⁺ proxy, which cannot reliably distinguish Tph from Tfh.

<a name="fig5fg"></a>

[![Figure 5f–g. Three pairwise correlations and cluster assignments of all 12 identities](assets/publication/atlas-web-20261214/Fig5fg.png)](assets/publication/atlas-web-20261214/Fig5fg.png)

**Figure 5f–g.** Panel f shows Pearson correlations before and after within-source centring. Panel g shows each cut separately. Teal marks the cluster containing CXCL13⁺ CD4⁺ cells. Orange marks Tex when it separates. Cluster numbers apply within each column. At k = 4, co-clustering frequencies across 1,000 source bootstraps ranged from 0.978 to 1.000 in the primary design.

With whole-tissue captures alone (268 units), GZMK⁺ CD8⁺ cells joined the cluster at k = 3. Tex grouped with those cells separately from Treg and Tph at k = 4 and 5. Doubling the cell thresholds (364 units) preserved the three-state grouping at k = 3 and 4. At k = 5, Tex grouped with the two proliferating states.

[5f · TSV](assets/publication/atlas-web-20261214/Fig5f.tsv) · [5g · JSON](assets/publication/atlas-web-20261214/Fig5g.json) · [Analysis record](runs/20261214_atlas_only_tex_module_discovery_v1.md) · [Label comparison](runs/20261214_r4_vs_manuscript_tex_labels_v1.md)

### How the denominator changes the correlations

| Within-source Pearson r | Tex–Tph | Tex–Treg | Treg–Tph |
|---|---:|---:|---:|
| Lineage fractions | 0.403 | 0.353 | 0.047 |
| CLR | 0.236 | 0.136 | 0.369 |

Treg and Tph together account for roughly one third of CD4⁺ cells. Dividing both counts by the same CD4⁺ total can introduce negative dependence. This denominator was chosen to avoid the constraint imposed by fractions of all T cells. Expressing the same samples relative to the geometric mean of all 12 T/NK identities changes the pattern.

**Tex–Tph passed the prespecified criteria in all three CLR designs** (r = 0.236, 0.233 and 0.269, respectively, with a primary permutation probability below 0.0001). Tex–Treg (0.136) was similar in magnitude to the background Tex–GZMK⁺ CD8⁺ comparison (0.148). The Treg–Tph partial correlation given Tex was **0.350** (95% source bootstrap interval 0.234–0.459). Thus Tex alone did not account for this association in the atlas. We report both representations. Their comparison was a post hoc diagnostic.

<a name="fig6"></a>

## 6 | The two CD4⁺ partners differ in their association with MHC-II

Among 72 colorectal cancer patients, Tph and Treg correlated marginally (r = 0.335). Their correlation conditional on Tex was −0.021 (−0.237 to 0.228). The two Tex associations persisted after conditioning on the other CD4⁺ state, at 0.580 for Tph and 0.456 for Treg (Fig. S4). The interval for Tph–Treg still permits modest residual association. This estimate and the pan-cancer one disagree: here Tex accounts for essentially all of the Tph–Treg correlation, whereas in the reference release the partial correlation given Tex was 0.350. The two analyses differ in cancer scope, in state definition — fine-state proxies here against reference identities there — and in parameterisation, and we cannot separate these explanations with the present data. We therefore treat the Tph–Treg relationship as unresolved and base the comparison below on each partner's association with MHC-II, which is estimated within the same patients and is conditional on Tex either way.

[![6 | The two CD4⁺ partners differ in their association with MHC-II](assets/publication/atlas-web-20261214/Fig6.png)](assets/publication/atlas-web-20261214/Fig6.png)

**Figure 6. Comparing the partners in the same patients.** Panel a shows partial correlations given Tex and their difference. Panel b shows standardised Tph minus Treg coefficients in separate models centred within source and known mismatch-repair strata. Bars show HC3 intervals in b. The smallest q was 0.080 across this series, with correction over two targets and six models per fit and source-omission setting.

Malignant MHC-II expression tracked Tph (partial r = 0.418) more closely than Treg (−0.161). The **difference of 0.579 (0.206–0.929)** remained positive after marker removal and after exclusion of a neoadjuvant trial. On the separate regression scale, the contrast was 0.602 at baseline, 0.608 with composition adjustment, 0.305 with interferon covariates and 0.240 (−0.263 to 0.744) in the joint model.

Only the CXCL13-containing helper proxy passed correction among the four CD4⁺ panels tested. In a broader screen of 19 tissue features, none passed correction, including hypoxia (Figs. S5–S6). These results prompted a spatial test of where the helper-like population was found.

<a name="fig7"></a>

## 7 | Helper-like cells share chemokine-rich regions

In colorectal Xenium sections, we compared CXCL13-positive, FOXP3-undetected CD4⁺ cells (A) with FOXP3-positive, CXCL13-undetected CD4⁺ cells (B). Only 18 centre A cells had detectable CXCR5. The panel could not reliably distinguish Tph from follicular helper cells.

[![7 | Helper-like cells share chemokine-rich regions](assets/publication/atlas-web-20261214/Fig7.png)](assets/publication/atlas-web-20261214/Fig7.png)

**Figure 7. Spatial scale of helper-like enrichment.** Differences compare A with B within patients. The fraction of CXCL9/10-positive neighbours was higher around A in all 11 evaluable centres at 30 µm. After matching within 200 µm grids, five of nine estimates were positive (q = 0.539). Patient eligibility varies by test. No matched-grid interval was available.

<a name="fig8"></a>

## 8 | Remodelling links the immune and vascular observations

The colorectal sections placed the helper-like state in a broader inflammatory region. The median neighbour difference fell from 5.90 percentage points to 3.41 after subtracting the distant ring and to 0.77 after grid matching. Tumour cells accounted for 49.8% of ligand-positive cells. A separate imaging mass cytometry analysis showed a similar direction for conventional CD4⁺ cells but lacked CXCL13 and weakened after array adjustment (Fig. S7).

We then asked what tracked the regulatory partner across the atlas. A multi-view expression analysis of 1,094 units from 64 sources identified a remodelling factor (F10) with myeloid SPP1, APOE and GPNMB, stromal CTHRC1 and FN1, and endothelial ESM1 and ANGPT2.

[![8 | Remodelling links the immune and vascular observations](assets/publication/atlas-web-20261214/Fig8.png)](assets/publication/atlas-web-20261214/Fig8.png)

**Figure 8. Tissue correlates of the two partners.** Panel a repeats the colorectal cohort comparison from Figure 6. Panels b–d show separate within-source rank analyses. F10′ excludes the T/NK view. The depth filter applies to F10. Compare the ordering within each analysis, since the scales, cohorts and covariates differ.

In the original fit, F10 was positively associated with Treg in 45 of 50 sources, Tex in 39 and Tph in 30. The Tph association lost support after excluding low-depth cells. In the T/NK-free fit, correlations were 0.41 for Treg, 0.31 for Tex and 0.14 for Tph (609 units, 48 sources). Conditioning on F10′ reduced Treg–Tex coupling from 0.41 to 0.32. Most coupling remained. Endothelial genes in this factor led us back to the vascular modules and to their relationship with malignant states.

<a name="fig9"></a>

## 9 | The endothelial–pericyte pair localises to vascular regions

RM12 contained ESM1⁺ tip-like endothelium and RGS5⁺ pericytes. The separate spatial catalogue also contained a mural–endothelial neighbourhood, SM04, in five cohorts across four cancer types. We tested the finer pairing using reference-informed spatial abundance and cell-resolved imaging.

[![9 | The endothelial–pericyte pair localises to vascular regions](assets/publication/preprint-v4/Fig5.png)](assets/publication/preprint-v4/Fig5.png)

**Figure 9. Vascular organisation across assays.** Breast and renal Visium maps (a) and partial correlations (b), melanoma spatial transcriptomics across density settings (c), within-parent sensitivity (d), and directional neighbour enrichment in cell-resolved imaging (e). Density settings reuse the same sections.

Across two breast and two clear-cell renal cancer sections, inferred abundances remained positively associated after adjusting for total and epithelial abundance (partial ρ = 0.443–0.569). All eight melanoma sections showed positive estimates at each density setting (0.197–0.635). At cell resolution, three of 13 directional comparisons passed joint correction. Neither lung comparison did.

This anatomical check supported vascular co-organisation more consistently at the regional scale. We next asked whether the malignant state also varied systematically across these regions.

<a name="fig10"></a>

## 10 | Malignant hypoxia varies with distance to endothelium

A joint fit including malignant cells identified a factor (F9) combining malignant hypoxia and partial epithelial–mesenchymal transition with inflammatory fibroblast, myeloid and angiogenic programmes. Projecting the malignant view alone yielded a score that tracked TME remodelling (F10) across 874 units from 59 sources (r = 0.314, 95% interval 0.233–0.393). Forty-eight sources showed positive correlations.

[![10 | Malignant hypoxia varies with distance to endothelium](assets/publication/atlas-web-20261214/Fig10.png)](assets/publication/atlas-web-20261214/Fig10.png)

**Figure 10. From sample co-variation to tissue gradients.** The malignant-only projection uses jointly learned weights (a). In b, means summarise depth-adjusted correlations across tissue grids within each specimen. Panel c shows descriptive mean Spearman correlations across distance bins. Counts refer to positive differences from the matched-gene null, using the primary null for each cohort. The open renal point indicates that the gradient criterion was unmet.

In TNBC, malignant and endothelial scores co-varied within sections. The malignant hypoxia score increased with distance to the nearest endothelial cell (mean ρ = 0.666). The gradient exceeded the median gene null in 42 of 44 patients. Melanoma showed a similar gradient (mean ρ = 0.727), but lacked stromal co-variation. Clear-cell renal cancer retained cross-lineage co-variation without a supported distance gradient. Only TNBC met both spatial criteria.

<a name="fig11"></a>

## 11 | Endothelial identity and vessel distance capture different features

An association with distance to any endothelial cell could reflect the overall vascular layout or a distinct environment around particular endothelial states. We compared two endothelial phenotypes with matched cells lacking both markers in the same TNBC specimens.

[![11 | Endothelial identity and vessel distance capture different features](assets/publication/atlas-web-20261214/Fig11.png)](assets/publication/atlas-web-20261214/Fig11.png)

**Figure 11. Matched endothelial phenotypes in TNBC.** ESM1-high, ACKR1-negative cells (a) and ACKR1-positive, ESM1-negative cells (b) were each compared with separate double-negative controls. Gene rows concern endothelial expression. Neighbourhood rows concern malignant hypoxia scores and CD8⁺ proportions within 50 µm. Numbers denote eligible patients. The two panels do not directly compare the subtypes.

ANGPT2 was higher in the tip-like group in all 28 eligible patients (median 2.02-fold). Venous endothelium showed higher SELP and SELE (2.41-fold and 2.38-fold) and lower KDR (0.56-fold). In contrast, matched neighbourhoods showed no clear difference in malignant hypoxia or CD8⁺ proportion at 50 or 100 µm after correction.

The distance gradient therefore describes how malignant states vary across tissue. The matched analysis distinguishes endothelial phenotypes but leaves their individual contributions to that gradient unresolved.

[↑ Contents](#top)

<a name="discussion"></a>

## Discussion | What carries from samples into tissue?

A cell module describes a relationship among samples. A spatial neighbourhood describes a relationship among cells in a section. We linked these levels by asking which components of a module recur across tumours, which occupy the same regions and which retain a local association when the tissue context is held approximately constant.

**The immune branch.** The recurring feature was the pairing of Tex with two CD4⁺ states, recoverable without leaving the reference release. The two pairings are not equally firm. Tex–Tph held in every design we examined; Tex–Treg met the criterion under compartment-internal fractions but not once compositions were expressed free of a shared denominator, where it was indistinguishable from a background CD8⁺ comparison. Whether Treg and Tph co-vary with each other is parameterisation-dependent and, between the atlas and the colorectal cohort, unresolved. A reader comparing this text with earlier versions of the work should note that the absence of a Treg–Tph edge was a property of the denominator rather than an established feature of the data. Within colorectal cancer, the two partners differed in how they tracked malignant MHC-II. The Tph association weakened when inflammatory covariates were included. Collinearity, shared exposure and adjustment for intermediate variables could all contribute. Spatially, the apparent preference for chemokine-positive neighbours weakened within shared grids, where fewer patients were evaluable. Together, these observations support regional enrichment. Direct antigen presentation by malignant cells remains unresolved.

**The vascular branch.** Endothelial–mural neighbourhoods recurred across cancer types. Malignant and endothelial expression programmes also co-varied within sections, even in renal cancer, where the hypoxia gradient criterion failed. Conversely, melanoma retained a gradient despite limited stromal co-variation. These comparisons separate local co-variation from the relationship between malignant state and vascular distance. The imaging data measure transcript abundance and proximity to endothelium. They do not directly measure perfusion or oxygen tension.

**The connection between branches.** The remodelling factor tracked Treg and Tex and was correlated with a projection constructed from malignant expression. Conditioning on remodelling left most Treg–Tex coupling intact. Hypoxia itself did not distinguish the two CD4⁺ partners in the colorectal screen. Thus the data suggest a shared tissue context while leaving open how much the two immune relationships depend on vascular organisation. A decisive comparison would measure both relationships within the same patients and regions.

**Generalisability.** Sources overlap between some reference and analysis collections. The held-out T-cell cohorts address recurrence of the module, not the malignant MHC-II contrast. The atlas-only analysis supplies no new patients: it shows that the module is recoverable within a single frozen release, which removes the dependence on stitching collections together, but it is not independent evidence that the module recurs. Some imaging datasets identify sections rather than patients. Repeated analyses of GSE348499 test different questions in the same specimens. None supplies an additional patient cohort. The Treg × Tex bulk RNA score showed no clear association with immunotherapy response in two held-out melanoma cohorts (pooled OR 1.34, 95% CI 0.68–2.65, Fig. S3). A treatment-selection claim would require separate evidence.

<a name="validation"></a>

## Prospective validation | Multiplex immunofluorescence

**Planned work.** We propose to test two predictions in independently collected tissue using multiplex immunofluorescence. No results from this proposed experiment are included in the present study. The marker sets below describe candidate measurements, subject to feasibility and assay validation.

**Immune organisation.** In colorectal tumours, we would distinguish epithelial from myeloid HLA-DR signal and map CD8⁺ cells with exhaustion-associated markers, FOXP3⁺ CD4⁺ cells and CXCL13⁺ helper-like CD4⁺ cells. The primary question is whether differences in the balance of the two CD4⁺ phenotypes persist between regions with similar CD8⁺ composition and inflammatory context. A comparison within the same region would assess the additional information provided by local proximity. A single marker would not establish exhaustion, tumour reactivity or helper function.

**Vascular organisation.** In TNBC, we would compare the spatial distribution of a malignant hypoxia-associated protein readout, such as CAIX, with the distance to endothelial structures. Endothelial and mural markers would define vessels and perivascular coverage. ESM1 and ACKR1 would help distinguish endothelial phenotypes. A separate analysis would ask whether phenotype adds information once vessel distance, vessel density and tumour content are accounted for. The two questions can yield different answers.

**Joint analysis.** Where the same specimens support both measurements, we would ask whether the balance of helper-like and regulatory cells varies along the vascular gradient. A common tissue mask, blinded region annotation and patient-level inference would distinguish variation between patients from repeated fields within a patient. Matched regions and composition-preserving spatial controls would test whether any association exceeds the expectation from local tissue composition. The primary endpoints, inclusion criteria and multiplicity families should be fixed before outcome review.

<a name="conclusion"></a>

## Conclusion

The atlas connects recurring cell-state combinations to the regions where they are expressed. Tex tracks two CD4⁺ partners with distinguishable tissue correlates, the helper-like partner more firmly than the regulatory one, and how firmly depends on how composition is expressed. Endothelial and mural cells form recurring vascular neighbourhoods, while the malignant hypoxia gradient varies by cancer type. Together, these findings identify which aspects of tumour organisation can be tested directly in independent tissue.

[↑ Contents](#top)

<a name="methods"></a>

## Methods | Atlas assembly and module discovery

**Linked resources.** The discovery collection comprised 4,676,787 cells, 1,322 samples and 54 GEO series. A separate ingestion of raw counts produced the harmonised atlas of 4,720,931 cells. Collections overlap and their counts cannot be added. The discovery processing used per-sample quality control, Scrublet, reference-assisted annotation and copy-number assessment. We tracked capture, source, sampling unit and patient identifiers separately. We excluded lineage-sorted captures from the harmonised whole-tissue analysis and retained viability-only sorting.

**Harmonisation and annotation.** We used per-unit decontX, log-transformed counts per 10,000, 4,000 variable genes, Harmony and UMAP [4–6]. Unit-level malignant calls combined scATOMIC and inferCNV with immune and stromal reference cells. The downstream TME embedding and identity reference use distinct inclusion rules (Tables S2–S3). In the 44-identity reference, 325,345 cells carried the lower-confidence C1 tier. Figure 1 uses the frozen UMAP coordinates and the corrected v5 identity numbering, without subsampling or refitting.

**Composition modules.** For each unit, we divided subtype counts by the corresponding parent total. Non-smooth non-negative matrix factorisation was evaluated at ranks 2–20 with 30 starts and up to 2,000 iterations. The cophenetic interior-peak rule selected 15 factors. We used the CoVarNet specificity filter, top 15 nodes and network edges with Pearson r > 0.2 and false discovery rate ≤ 0.05 [3]. RM labels refer only to the TME reference. Discovery, T-cell, spatial and multi-view fits have separate identifiers.

**Source and capture checks.** We estimated within-source Spearman associations in strata with at least 20 cells in each parent and at least ten observations. We resampled patient blocks 2,000 times. Of 34 within-cancer groups represented in multiple series, 14 descriptive intervals were above zero, two below and 18 spanned zero. A missing parent in an enriched capture can mimic absence of a state. We examined sensitivity to missing denominators and kept absent lineages unavailable in tissue models (Fig. S1).

**Scaling, rank and membership.** In ten simulations with 12 nodes, 200 samples and three sparse noise nodes, node-wise min–max scaling increased noise loading from zero to 2.7–5.4%. The rank rule gave K = 2 in curated T-cell panels. Five of seven TM2 network members had basis weights ≤ 0.007. Treg and Tex appeared in all 15 reference membership lists. We examined weights, edges, alternative ranks and source deletion alongside membership (Fig. S2). Seeds and parameter changes were sensitivity checks.

<a name="methods-comparison"></a>

## Methods | Cross-sample and spatial comparisons

**Malignant-state analysis.** We combined 25 malignant nodes with 44 TME nodes in 901 tumour units. For the 1,100 malignant–TME pairs, we compared permutation-based family-wise error procedures using the maximum absolute correlation or the minimum pairwise permutation probability. The latter used 50,000 permutations. Alternative malignant state definitions and source-block perturbations assessed dependence on node construction. The three pairs in Figure 4 were selected for follow-up. Their probabilities are reported together with the more conservative maxT results.

**Spatial modules.** We calculated local cell-class proportions within 50 µm and standardised within cohort. We evaluated k-means solutions with 5–15 clusters using repeated splits by sampling unit. Ten cohorts met the stability requirement (adjusted Rand index ≥ 0.50). We matched neighbourhoods by enrichment profile using cosine similarity ≥ 0.80. Presence required at least 1% and 200 cells. We counted recurrence at three or more cancer types. A post hoc null preserved the parenchymal category while randomising other class assignments. For pairwise proximity, we compared observed counts with label permutations within 200 µm blocks and repeated analyses in a 15–50 µm annulus.

**T-cell discovery and recurrence.** A separate immunotherapy compendium comprised 2,670,057 cells from nine collections. We kept capture scopes distinct and curated 12 CD4⁺ and CD8⁺ states after excluding stress and cell-cycle features. CoVarNet fits required at least 20 cells in each lineage. Patient-level correlations required at least 50 cells in each. We pooled held-out correlations using Fisher z transformation. The identity reference and immunotherapy compendium shared GSE256326, GSE294109 and GSE305078. We treated this reference as an annotation check. The bulk score used expression specificity criteria fixed without response data. No candidate Tph gene passed. The held-out cohorts were Liu and Gide [7,8].

**Atlas-only T-cell analysis and parameterisation.** We admitted units of the 44-identity reference with at least 200 T/NK, 100 CD4⁺ and 100 CD8⁺ cells, and sources with at least five such units. Each unit was expressed in two ways: as counts divided by the parent compartment total, and as centred log-ratios over all T/NK identities of that unit, so that CD4⁺ and CD8⁺ identities share one geometry. A pseudocount of 0.5 preceded both. Coordinates were centred within source. We clustered identities by average linkage on one minus the correlation, cut at three to five clusters, and resampled sources 1,000 times for co-clustering frequencies. Edges used within-source permutation with 10,000 permutations, 2,000 for source omission, and two background comparisons fixed in advance. Partial correlations used the same coordinates, with a 1,000-replicate source-level bootstrap interval. The admission rule, transform, clustering criterion, target and background edges, thresholds and the equivalence rule for the Treg–Tph claim were recorded before any correlation or clustering was computed; seeds were fixed in the same record. Only permutation probabilities and bootstrap intervals are interpreted. Sensitivity designs restricted to whole-tissue captures and doubled the cell thresholds. The comparison between the two parameterisations is a post hoc diagnostic.

**Colorectal comparisons.** Four sources contributed 72 patients (GSE132465, GSE166555, GSE178341 and GSE205506). GSE178341 overlaps Pelka et al. [1]. Removing GSE205506 left 59 patients. We centred within source, estimated partial correlations conditional on Tex and resampled patients within source 10,000 times, repeating centring. Coefficient contrasts used HC3 intervals. Composition included purity and immune content, ISG included interferon-stimulated genes, IFNG and MHC-I, and partner included CXCR3 ligands. Full combined the first two sets and joint included all three. We corrected 12 comparisons per dataset and omission setting by Benjamini–Hochberg. The separate 19-feature screen used its own family per model. Figures S9–S18 detail control models, source removal, regional pairing, field eligibility, marker panels and transfer checks.

<a name="methods-imaging"></a>

## Methods | Tissue programmes and imaging

**State transfer and expression factors.** Fine-state proxies weighted marker detection by parent probability. A transfer classifier trained on 276,787 cells used 4,574 genes. Optimisation did not fully converge within the specified 30 iterations. Leave-one-source validation showed better agreement in ranks than absolute fractions. Predicted Treg fractions were approximately half the curated values. We excluded overlapping reference sources from the held-out atlas association analysis.

We aggregated decontaminated expression by sample unit and lineage. The TME model used five views, 2,000 variable genes per view, within-source centring and ten factors. Rank associations used 10,000 within-source permutations. The T/NK-free fit retained 609 of the 649 eligible units. F10 missed the original criterion at a 50-cell threshold. The separate malignancy-inclusive model yielded F9. For its malignant-only projection we applied the malignant loading vector to centred expression and normalised by its squared norm. We used 5,000 source bootstrap resamples. The weights were trained jointly, so the projection is not an independent fit.

**Colorectal imaging.** We used the S-BIAD2208 archive and author polygons. Excluding duplicate tissue, requiring ≥15 transcripts and fewer than two control codewords, and excluding ambiguous cross-region barcodes retained 3,704,981 cells. Double-positive cells remained in the CD4⁺ denominator. Tex-like CD8⁺ cells expressed at least one of PDCD1, HAVCR2, LAG3 or ENTPD1. We compared 30 µm neighbours, a 60–100 µm ring and matched 200 µm grids using patient-level statistics. Centre–margin comparisons involved separate lesions. The protein analysis used 58 images, a 0.5 count offset and array-stratified ranks. No cross-platform pairing was assumed.

**Vascular analyses.** We used cell2location [9] in breast and renal Visium sections and assessed melanoma sections separately [10]. For F9, 100 µm grids required ≥5 cells and ≥300 transcripts per lineage, with at least 30 common grids. We adjusted for lineage-specific depth. We calculated a 16-gene malignant hypoxia score in five distance bands up to 25, 50, 100, 200 and beyond 200 µm, requiring ≥20 cells per eligible band. We used 200 matched gene sets and 10,000 sign flips. Replication used malignant-specific gene nulls. A post hoc TNBC control with malignant-specific genes reduced the estimated gradient, consistent with partial transcript spillover. Endothelial matching in GSE348499 accounted for local distance, depth, tumour fraction and endothelial density. We used paired Wilcoxon tests and within-table multiplicity correction.

[↑ Contents](#top)

<a name="data"></a>

## Data and code availability

The harmonised source registry and reference identity key are supplied as Tables S2 and S3. Table S1 contains reference module membership, T-cell factor weights and network edges. The colorectal imaging archive is S-BIAD2208 (doi:10.6019/S-BIAD2208). Breast and renal Visium data are available as GSE203612 and GSE273952. The TNBC spatial series is GSE348499. Cell-level objects, patient-level records and full fitted models remain in the controlled research environment under the original data access terms.

The analysis records and selected scripts are maintained in [Pancancer_log](https://github.com/XX-114514/Pancancer_log/tree/4f6593cb3382f8b64749439eafc87dfaa8b916bf) (revision 4f6593cb). Earlier atlas figure scripts are available in [Pancancer_code](https://github.com/XX-114514/Pancancer_code/tree/1e2a2ee140bb22399fcc35c2144ab0701eaf36ef/preprint_v3) (revision 1e2a2ee). The links below provide the supporting tables and analysis records.

- [S1a · Modules](assets/publication/preprint-v4/Table_S1a_reference_module_summary.tsv)

- [S1a · Membership](assets/publication/preprint-v4/Table_S1a_reference_module_members.tsv)

- [S1b · Factor weights](assets/publication/preprint-v4/Table_S1b_curated_CoVarNet_W_shares_SUPPLEMENT_ONLY.tsv)

- [S1c · Network edges](assets/publication/preprint-v4/Table_S1c_curated_source_adjusted_edges_SUPPLEMENT_ONLY.tsv)

- [S2 · Sources](assets/publication/preprint-v4/Table_S2_source_registry.tsv)

- [S3 · Identity key](assets/publication/preprint-v4/Table_S3_Figure1_identity_number_key.tsv)

[Spatial modules](runs/20261211_xenium_pancancer_modules_v1.md) · [Hypoxia gradient](runs/20261209_F9_spatial_TNBC_v1.md) · [Endothelial matching](inventories/analysis/2026-12-12/F9_F10_TNBC_bridge_v1/README.md) · [Atlas revision](docs/INTEGRATED_DRAFT_PARAMETERISATION_EDITS_20261214.md)

<a name="references"></a>

## Selected references

[1] Pelka K, et al. Spatially organized multicellular immune hubs in human colorectal cancer. Cell. 2021,184:4734–4752. [doi:10.1016/j.cell.2021.08.003](https://doi.org/10.1016/j.cell.2021.08.003).

[2] Luca BA, et al. Atlas of clinically distinct cell states and ecosystems across human solid tumors. Cell. 2021,184:5482–5496. [doi:10.1016/j.cell.2021.09.014](https://doi.org/10.1016/j.cell.2021.09.014).

[3] Shi Q, et al. Cross-tissue multicellular coordination and its rewiring in cancer. Nature. 2025,643:529–538. [doi:10.1038/s41586-025-09053-4](https://doi.org/10.1038/s41586-025-09053-4).

[4] Yang S, et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biol. 2020,21:57. [doi:10.1186/s13059-020-1950-6](https://doi.org/10.1186/s13059-020-1950-6).

[5] Nofech-Mozes I, et al. Pan-cancer classification of single cells in the tumour microenvironment. Nat Commun. 2023,14:1615. [doi:10.1038/s41467-023-37353-8](https://doi.org/10.1038/s41467-023-37353-8).

[6] Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019,16:1289–1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).

[7] Liu D, et al. Integrative molecular and clinical modeling of clinical outcomes to PD1 blockade in patients with metastatic melanoma. Nat Med. 2019,25:1916–1927. [doi:10.1038/s41591-019-0654-5](https://doi.org/10.1038/s41591-019-0654-5).

[8] Gide TN, et al. Distinct immune cell populations define response to anti-PD-1 monotherapy and anti-PD-1/anti-CTLA-4 combined therapy. Cancer Cell. 2019,35:238–255. [doi:10.1016/j.ccell.2019.01.003](https://doi.org/10.1016/j.ccell.2019.01.003).

[9] Kleshchevnikov V, et al. Cell2location maps fine-grained cell types in spatial transcriptomics. Nat Biotechnol. 2022,40:661–671. [doi:10.1038/s41587-021-01139-4](https://doi.org/10.1038/s41587-021-01139-4).

[10] Thrane K, et al. Spatially resolved transcriptomics enables dissection of genetic heterogeneity in stage III cutaneous malignant melanoma. Cancer Res. 2018,78:5970–5979. [doi:10.1158/0008-5472.CAN-18-0747](https://doi.org/10.1158/0008-5472.CAN-18-0747).

> **Working draft.** The author line follows the earlier manuscript. Authorship, affiliations, funding, ethics, disclosures, full references and final methods require confirmation for the integrated version. Prospective imaging is a study proposal.

<a name="supplement"></a>

## Supplementary figures

<details>
<summary>Figure S1 | Source dependence and missing parent lineages</summary>

[![Figure S1 | Source dependence and missing parent lineages](assets/publication/preprint-v4/Fig2.png)](assets/publication/preprint-v4/Fig2.png)

The nine discovery modules use a different input collection from RM01–RM15. Intervals describe within-cancer multi-source pairs. Repeated seeds quantify sensitivity.

</details>

<details>
<summary>Figure S2 | Scaling, rank selection and module membership</summary>

[![Figure S2 | Scaling, rank selection and module membership](assets/publication/preprint-v4/Fig3.png)](assets/publication/preprint-v4/Fig3.png)

Simulation and empirical fits illustrate why weights, network membership and annotation were assessed separately. Panels refer to the original immunotherapy and curated fits.

</details>

<details>
<summary>Figure S3 | Bulk readouts of the T-cell module</summary>

[![Figure S3 | Bulk readouts of the T-cell module](assets/publication/preprint-v4/FigS1.png)](assets/publication/preprint-v4/FigS1.png)

Liu and Gide were held out. The pooled odds ratio for response per standard deviation was 1.34 (95% interval 0.68–2.65). No Tph gene met the specificity criteria.

</details>

<details>
<summary>Figure S4 | Conditional and marginal T-cell relationships</summary>

[![Figure S4 | Conditional and marginal T-cell relationships](assets/publication/atlas-web-20261214/FigS4.png)](assets/publication/atlas-web-20261214/FigS4.png)

The third state is held fixed in each conditional estimate. The lower intervals use 10,000 within-source patient resamples.

</details>

<details>
<summary>Figure S5 | Fine-state proxies in the primary analysis</summary>

[![Figure S5 | Fine-state proxies in the primary analysis](assets/publication/atlas-web-20261214/FigS5.png)](assets/publication/atlas-web-20261214/FigS5.png)

The AUCs describe the parent classifier. The fine-state panels are non-exclusive proxies.

</details>

<details>
<summary>Figure S6 | Nineteen tissue indicators in colorectal cancer</summary>

[![Figure S6 | Nineteen tissue indicators in colorectal cancer](assets/publication/atlas-web-20261214/FigS6.png)](assets/publication/atlas-web-20261214/FigS6.png)

The 0.677 MHC-II coefficient difference belongs to the tissue screen. It is distinct from the primary partial correlation difference.

</details>

<details>
<summary>Figure S7 | Imaging mass cytometry and array sensitivity</summary>

[![Figure S7 | Imaging mass cytometry and array sensitivity](assets/publication/atlas-web-20261214/FigS7.png)](assets/publication/atlas-web-20261214/FigS7.png)

The strict gate retained malignant cells with high keratin and low CD45. Inferred array adjustment gave a rank association of 0.459 (permutation P = 0.080).

</details>

<details>
<summary>Figure S8 | Spatial replication and random matching</summary>

[![Figure S8 | Spatial replication and random matching](assets/publication/atlas-web-20261214/FigS8.png)](assets/publication/atlas-web-20261214/FigS8.png)

The random-control summary reports the mean and maximum. The hypoxia–lymphoid comparison was post hoc.

</details>

<details>
<summary>Figure S9 | Regression controls and marker removal</summary>

[![Figure S9 | Regression controls and marker removal](assets/publication/atlas-web-20261214/FigS9.png)](assets/publication/atlas-web-20261214/FigS9.png)

Models used the same strata and HC3 procedure as Figure 6. The within-family minimum q for the refit MHC-II series was 0.275. The CXCR3 ligand comparison used the primary fit.

</details>

<details>
<summary>Figure S10 | Influence of individual sources</summary>

[![Figure S10 | Influence of individual sources](assets/publication/atlas-web-20261214/FigS10.png)](assets/publication/atlas-web-20261214/FigS10.png)

Removing one source at a time retains the sign of the joint contrast. Each fit uses the remaining patients.

</details>

<details>
<summary>Figure S11 | Paired centre and margin comparisons</summary>

[![Figure S11 | Paired centre and margin comparisons](assets/publication/atlas-web-20261214/FigS11.png)](assets/publication/atlas-web-20261214/FigS11.png)

Sections may come from different lesions in one patient. These exploratory differences have no temporal interpretation.

</details>

<details>
<summary>Figure S12 | Within-parent proxies after classifier retraining</summary>

[![Figure S12 | Within-parent proxies after classifier retraining](assets/publication/atlas-web-20261214/FigS12.png)](assets/publication/atlas-web-20261214/FigS12.png)

The precursor–Tph result passed correction only in this refit, which reuses the same patient cohort.

</details>

<details>
<summary>Figure S13 | Spatial field eligibility</summary>

[![Figure S13 | Spatial field eligibility](assets/publication/atlas-web-20261214/FigS13.png)](assets/publication/atlas-web-20261214/FigS13.png)

This exploratory field analysis quantifies losses as the minimum number of cells increases. It is separate from the patient-level Xenium analysis.

</details>

<details>
<summary>Figure S14 | Source removal in the tissue screen</summary>

[![Figure S14 | Source removal in the tissue screen](assets/publication/atlas-web-20261214/FigS14.png)](assets/publication/atlas-web-20261214/FigS14.png)

Selected indicators from the broader tissue screen. These are sensitivity analyses of the primary CRC cohort.

</details>

<details>
<summary>Figure S15 | Direct measurements and depth sensitivity</summary>

[![Figure S15 | Direct measurements and depth sensitivity](assets/publication/atlas-web-20261214/FigS15.png)](assets/publication/atlas-web-20261214/FigS15.png)

The intervals compare direct scores under two depth specifications.

</details>

<details>
<summary>Figure S16 | Group-level profiles across tissue indicators</summary>

[![Figure S16 | Group-level profiles across tissue indicators](assets/publication/atlas-web-20261214/FigS16.png)](assets/publication/atlas-web-20261214/FigS16.png)

The coloured group means are descriptive. The main analyses used continuous variables.

</details>

<details>
<summary>Figure S17 | Marker panel definitions</summary>

[![Figure S17 | Marker panel definitions](assets/publication/atlas-web-20261214/FigS17.png)](assets/publication/atlas-web-20261214/FigS17.png)

Gene detection contributes to continuous proxy scores. Counts overlap across panels.

</details>

<details>
<summary>Figure S18 | Reference transfer by held-out source</summary>

[![Figure S18 | Reference transfer by held-out source](assets/publication/atlas-web-20261214/FigS18.png)](assets/publication/atlas-web-20261214/FigS18.png)

The classifier preserved within-source ranks in five of six strata at the specified threshold. Predicted Treg fractions were approximately half the curated values.

</details>

## Version history

The archived PDFs predate the single-atlas analysis and panels 5f–g. The current text and figures are on this page.

[English PDF](assets/publication/preprint-20261214/PanCancer-EN.pdf) · [中文 PDF](assets/publication/preprint-20261214/PanCancer-ZH.pdf) · [Previous homepage](https://github.com/XX-114514/Pancancer_log/blob/503697c8b7cbfdee2fe2b828413f5a110172dbd6/README.md) · [Project log](STATUS.md) · [↑ Contents](#top)
