<a name="top"></a>

# A pan-cancer atlas links T-cell partnerships and vascular organisation to distinct spatial patterns

**Xin Xiong, Kun Wang and Haoyang Cai**　·　14 December 2026 · Revised working preprint　·　**English** / [简体中文](README.zh-CN.md)

[PDF · English](assets/publication/six-figures/Atlas-EN-web.pdf) · [PDF · 中文](assets/publication/six-figures/Atlas-ZH-web.pdf)

[Atlas](#fig1) · [Modules](#fig2) · [Immune](#fig3) · [Vascular](#fig5) · [Discussion](#discussion) · [Methods](#methods) · [Extended data](#extended) · [Supplement](#supplement)

<a name="abstract"></a>

## Abstract

Which relationships between cell states recur across tumours, and at what scale do they appear in tissue? We analysed 4,720,931 cells across 28 cancer labels. Within the atlas, 44 microenvironmental identities formed 15 overlapping composition modules. An independent analysis of tissue coordinates identified ten neighbourhoods recurring across at least three cancer types.

Two patterns stood out. Exhausted CD8⁺ T cells clustered with CXCL13⁺ helper-like and FOXP3⁺ regulatory CD4⁺ cells. In colorectal cancer, the excess of chemokine-positive neighbours around helper-like cells diminished when we compared cells in the same region. Endothelial and mural cells, by contrast, were consistently close across seven cancer types. Malignant hypoxia scores rose with distance from endothelium in triple-negative breast cancer and melanoma. Clear-cell renal cancer retained local co-variation without a supported distance gradient. These observations distinguish regional immune organisation from a distance-dependent malignant state.

## Introduction

Single-cell atlases reveal which populations expand together, but dissociation erases the distances between them. Two states can co-vary because their cells touch, because they share an inflammatory region, or because they respond to a gradient extending beyond their immediate neighbours. Previous descriptions of immune hubs and tumour ecosystems [1–3] motivate a direct comparison of these scales.

We first identified recurrent combinations of cell states across sampling units. We then derived neighbourhoods from spatial coordinates without projecting the composition modules into tissue. This design lets us ask two separate questions. Does an immune association persist within the same region? Does a malignant programme change progressively with distance from a vascular landmark?

<a name="fig1"></a>

## 1 · A common reference for comparing tumours

The harmonised atlas contains **4,720,931 cells from 1,258 sampling units and 1,014 patients**, contributed by 72 sources. The sampling unit preserves the specimen context. Multiple specimens can belong to the same patient. For comparisons of cell composition, we resolved 1,974,309 cells into 44 microenvironmental identities across 1,196 units. These identities distinguish, for example, tip-like from venous endothelium and exhausted from memory CD8⁺ T cells.

[![Figure 1 · A common reference for comparing tumours](assets/publication/six-figures/Fig1.png)](assets/publication/six-figures/Fig1.png)

**Figure 1 | Atlas composition and analysis populations.** Ribbon width represents cell counts from each source to each cancer label. The four maps show compartment, cancer, lineage and reference identity. Grey cells provide context. Spatial cohorts contribute tissue measurements only.

<a name="fig2"></a>

## 2 · Fifteen composition modules and ten recurrent neighbourhoods

We compared the abundance of each identity relative to its parent lineage. Seven of the 15 reference modules (RM) included LAG3⁺ exhausted-like CD8⁺ cells (Tex), CXCL13⁺ CD4⁺ cells and FOXP3⁺ regulatory T cells (Treg). RM12 included ESM1⁺ tip-like endothelial cells and RGS5⁺ pericytes. Together these observations identified an immune grouping to resolve and an anatomical association to locate.

Of 11 Xenium cohorts, ten spanning seven cancer types met the stability criterion. Of 22 spatial modules (SM) found in multiple cohorts, ten recurred in at least three cancer types. SM02 and SM03 contained both CD4⁺ and CD8⁺ cells. SM04 contained endothelial and mural cells in four cancers. These broad classes locate candidate environments but cannot by themselves establish fine-state contacts.

[![Figure 2 · Fifteen composition modules and ten recurrent neighbourhoods](assets/publication/six-figures/Fig2.png)](assets/publication/six-figures/Fig2.png)

**Figure 2 | Two views of tissue organisation.** Clustered module weights (a), mean relative activity in the 27 cancer labels represented in the reference (b), positive spatial enrichment (c) and the 44-identity network (d). Highlighted edges are lineage-fraction correlations. [Explore the tissue maps](#extended).

<a name="fig3"></a>

## 3 · Immune organisation | Two partners of Tex

We clustered the 12 T/NK identities of 889,101 cells in **579 atlas units from 50 sources and 22 cancer types**. Tex, Treg and CXCL13⁺ CD4⁺ cells grouped together at three, four and five clusters, along with two proliferating states. We call the CXCL13⁺ population Tph-like because the available markers cannot reliably separate peripheral from follicular helper cells.

The Tex–Tph-like relationship persisted across all three sampling designs. Tex–Treg was more sensitive to how proportions were defined. Even after conditioning on Tex, the two CD4⁺ populations remained correlated in the atlas (partial r = 0.350). This pattern leaves room for a shared environment in addition to their respective relationships with Tex.

We next paired the same atlas identities with malignant expression. After accounting for Tex, malignant MHC-II tracked Tph-like cells weakly (r = 0.130) and Treg less closely (0.031). The difference was also small in the colorectal subset. A remodelling programme derived without T/NK expression showed the reverse ordering, with stronger correlation for Treg (0.346) than for Tph-like cells (0.199). These descriptive contrasts motivated a spatial test.

[![Figure 3 · Immune organisation | Two partners of Tex](assets/publication/six-figures/Fig3.png)](assets/publication/six-figures/Fig3.png)

**Figure 3 | Associations using atlas identities throughout.** a, source-centred correlations. b, partial correlations with malignant MHC-II in 468 units and 49 colorectal units. c, correlations with the T/NK-free remodelling factor in 556 units. The analyses use different eligible subsets.

<a name="fig4"></a>

## 4 · Shared inflammatory regions explain much of the local contrast

In colorectal Xenium tissue, we compared CD4⁺ cells with detectable CXCL13 alone or FOXP3 alone among these two markers. Within 30 µm, the fraction of CXCL9/10-positive neighbours was higher around the helper-like population in all 11 evaluable tumour centres. The median difference fell from 5.90 percentage points to 3.41 after subtracting a distant ring and to 0.77 within matched grids. Only five of nine matched comparisons were positive.

Tumour cells accounted for 49.8% of ligand-positive cells. The regional signal therefore involves both malignant and non-malignant cells. Local antigen presentation and preferential contact with Tex remain open questions.

[![Figure 4 · Shared inflammatory regions explain much of the local contrast](assets/publication/six-figures/Fig4.png)](assets/publication/six-figures/Fig4.png)

**Figure 4 | A 200 µm colorectal field and the cohort-level contrast.** The same field shows cancer-cell CD74 RNA and CXCL9/10 RNA with T-cell overlays. Selection favoured joint marker detection. The field illustrates possible arrangements. Patient-level comparisons quantify enrichment. Across 700 atlas units, malignant CXCL9 and CXCL10 tracked T/NK CXCR3 (r = 0.193 and 0.244). HLA-DRA tracked LAG3 weakly (0.171). Its CD4 interval spanned zero.

**CRC multiplex immunofluorescence (planned).** In 15–20 cases, delineate epithelial tumour regions by pathology and PanCK, then score HLA-DR, CD8, PD-1 or LAG3, CD4, FOXP3 and CXCL13. Compare the helper-like/Treg ratio in tumour HLA-DR-positive and negative regions within each case. Compare the two populations’ distances to Tex-like cells and HLA-DR-positive tumour cells, matching local density.

<a name="fig5"></a>

## 5 · Vascular organisation | Endothelium and mural cells share a niche

We returned to RM12 to ask whether states that co-vary across tumours also occupy a common anatomical structure. The reference correlation between tip-like endothelium and pericytes was 0.393. Across all seven cancer types, endothelial and mural cells showed the highest median proximity enrichment among the nine consistently enriched pairs. Enrichment persisted when the nearest 15 µm were excluded.

Regional abundance estimates were positively associated across breast, renal and melanoma sections. Fine-state contacts varied more across tissues. Malignant VEGFA and endothelial KDR expression showed weak positive co-variation (r = 0.160). Endothelial ANGPT2 and TEK were negatively correlated (−0.377). These observations localise a vascular niche without identifying a signalling mechanism.

[![Figure 5 · Vascular organisation | Endothelium and mural cells share a niche](assets/publication/six-figures/Fig5.png)](assets/publication/six-figures/Fig5.png)

**Figure 5 | Vascular organisation across scales.** a, median proximity enrichment. b, endothelial and mural enrichment in three spatial modules. c, ranges across regional abundance estimates. d, candidate ligand–receptor expression correlations and source intervals. Point size denotes sampling units.

<a name="fig6"></a>

## 6 · Malignant hypoxia rises with distance from endothelium in two tumour types

In triple-negative breast cancer (TNBC), malignant hypoxia increased with distance to the nearest endothelial cell (mean Spearman ρ = 0.666). The gradient exceeded the matched-gene median in 42 of 44 patients. Melanoma showed a similar pattern (ρ = 0.727 across 15 sections). In TNBC, matching endothelial phenotypes at comparable distances did not identify an additional hypoxia difference after correction.

Clear-cell renal cell carcinoma (ccRCC) separated two properties of the vascular niche. Malignant and endothelial expression programmes co-varied locally, yet the distance gradient was weaker (mean section ρ = 0.288 across 42 sections from ten patients) and did not meet the patient-level criterion. In exploratory smoothed profiles, the score changed by approximately +0.55 in TNBC, +0.66 in melanoma and +0.11 in ccRCC between 5 and 195 µm.

[![Figure 6 · Malignant hypoxia rises with distance from endothelium in two tumour types](assets/publication/six-figures/Fig6.png)](assets/publication/six-figures/Fig6.png)

**Figure 6 | Distance profiles and tissue fields.** a, local linear fits with pointwise 95% bootstrap bands. b, change relative to the fitted value at 5 µm. c–e, 200 µm fields with 10 µm tiles. Cyan marks endothelial cells. Colours show tumour RNA scores, not oxygen concentration. [Curve data](assets/publication/six-figures/profiles.tsv).

**TNBC and ccRCC multiplex immunofluorescence (planned).** Match sections across tumour types for processing and tumour area, and stain adjacent sections for PanCK, CD31, αSMA and CAIX. Compare patient-level CAIX profiles in rings around CD31⁺ vessels, recording near-vessel intensity and the tumour-type-by-distance interaction. Examine VHL status where available. The two tumour groups comprise different patients.

<a name="discussion"></a>

## Discussion

The two branches show why the spatial scale of an association matters. For the immune grouping, accounting for a shared region substantially reduced the neighbourhood contrast. For the vascular niche, the distance to endothelium carried information beyond the presence of vessels in two cancers. Neither observation requires the immune grouping to cause vascular remodelling.

The TNBC and melanoma profiles are compatible with diffusion-limited oxygen supply. The flatter renal profile suggests a testable alternative. Loss of functional pVHL can disrupt oxygen-dependent HIF degradation [9], potentially maintaining a hypoxia-like programme near vessels. However, clinical CAIX expression does not uniquely identify VHL alterations [10]. The cohorts lack matched genotype, perfusion and tissue oxygen measurements. Thus ccRCC provides a biological comparison for pseudohypoxia, with genetic validation still required.

Absolute RNA scores also depend on the assay. Restricting the null genes to malignant-specific transcripts attenuated the TNBC effect, suggesting some contribution from transcript spillover. Likewise, the CD4 contrasts depend on how cell states are defined. The strongest evidence concerns recurring neighbourhoods and within-cohort spatial patterns. Receptor engagement, antigen presentation and causal mechanisms remain unresolved.

<a name="methods"></a>

## Methods

**Atlas provenance.** We matched unique cell identifiers from the 3,347,659-cell TME view to the harmonised atlas, and unit identifiers from the reference matrix to the atlas registry. We applied the refined plasma labels and retained tiers A, B, B2 and C1. The 44 identities supply the state labels for composition and T/NK discovery. We analysed the spatial cohorts separately.

**Harmonisation and annotation.** We used per-unit decontX, log-transformed counts per 10,000, 4,000 variable genes, Harmony and UMAP [4–6]. Unit-level malignant calls combined scATOMIC and inferCNV with immune and stromal reference cells. The downstream TME embedding and identity reference use distinct inclusion rules (Tables S2–S3). In the 44-identity reference, 323,346 cells carried the lower-confidence C1 tier. Figure 1 uses the frozen UMAP coordinates and the corrected v5 identity numbering, without subsampling or refitting.

**Composition modules.** For each unit, we divided subtype counts by the corresponding parent total. Non-smooth non-negative matrix factorisation was evaluated at ranks 2–20 with 30 starts and up to 2,000 iterations. The cophenetic interior-peak rule selected 15 factors. We used the CoVarNet specificity filter, top 15 nodes and network edges with Pearson r > 0.2 and false discovery rate ≤ 0.05 [3]. RM labels refer only to the TME reference.

We normalised the loading matrix by module and the activity matrix by sampling unit. Figure 2 shows the mean of those activity shares within each cancer label. We used average linkage on Euclidean distances for the loading heatmap.

**T/NK clustering and association tests.** We admitted units of the 44-identity reference with at least 200 T/NK, 100 CD4⁺ and 100 CD8⁺ cells, and sources with at least five such units. Each unit was expressed in two ways: as counts divided by the parent compartment total, and as centred log-ratios over all T/NK identities of that unit, so that CD4⁺ and CD8⁺ identities share one geometry. A pseudocount of 0.5 preceded both. Coordinates were centred within source. We clustered identities by average linkage on one minus the correlation, cut at three to five clusters, and resampled sources 1,000 times for co-clustering frequencies. Edges used within-source permutation with 10,000 permutations, 2,000 for source omission, and two background comparisons fixed in advance. Partial correlations used the same coordinates, with a 1,000-replicate source-level bootstrap interval. The admission rule, transform, clustering criterion, target and background edges, thresholds and the equivalence rule for the Treg–Tph claim were recorded before any correlation or clustering was computed; seeds were fixed in the same record. Only permutation probabilities and bootstrap intervals are interpreted. Sensitivity designs restricted to whole-tissue captures and doubled the cell thresholds. The comparison between the two parameterisations is a post hoc diagnostic.

**Expression comparisons.** We intersected the T/NK analysis with malignant pseudobulk profiles by unit and retained sources with at least five complete units. We averaged malignant expression across HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1, HLA-DQA1, HLA-DQB1 and CD74. Within-source centring preceded regression of each variable on Tex. Pearson correlations of residuals used 468 units from 45 sources, including 49 from four colorectal sources. For the independently defined T/NK-free remodelling factor we used within-source Pearson correlations in 556 units from 49 sources without Tex adjustment. These post hoc analyses use sampling units, not patient averages.

**Candidate signalling axes.** For each lineage pair, we retained reference units with at least 50 cells per lineage and at least five units per source. We normalised decontaminated pseudobulk counts as log₂(1 + counts per 10,000), centred within source and computed Pearson correlations with 2,000 source bootstrap replicates for 95% intervals. The immune analysis uses the entire T/NK compartment. The six pairs are exploratory and were not corrected for multiplicity.

**Spatial modules.** We calculated local cell-class proportions within 50 µm and standardised within cohort. We evaluated k-means solutions with 5–15 clusters using repeated splits by sampling unit. Ten cohorts met the stability requirement (adjusted Rand index ≥ 0.50). We matched neighbourhoods by enrichment profile using cosine similarity ≥ 0.80. Presence required at least 1% and 200 cells. We counted recurrence at three or more cancer types. A post hoc null preserved the parenchymal category while randomising other class assignments. For pairwise proximity, we compared observed counts with label permutations within 200 µm blocks and repeated analyses in a 15–50 µm annulus.

**Colorectal imaging.** We used the S-BIAD2208 archive and author polygons. Excluding duplicate tissue, requiring ≥15 transcripts and fewer than two control codewords, and excluding ambiguous cross-region barcodes retained 3,704,981 cells. Double-positive cells remained in the CD4⁺ denominator. Tex-like CD8⁺ cells expressed at least one of PDCD1, HAVCR2, LAG3 or ENTPD1. We compared 30 µm neighbours, a 60–100 µm ring and matched 200 µm grids using patient-level statistics. Centre–margin comparisons involved separate lesions. The protein analysis used 58 images, a 0.5 count offset and array-stratified ranks. No cross-platform pairing was assumed.

**Local fields.** We divided eligible tissue into 200 µm squares. In CRC we maximised the smallest count among five marker groups across fields with both CD4 populations. The CD8 overlay uses LAG3 alone. For each vascular specimen, we maximised the product of malignant and endothelial counts capped at 250 and 15 respectively, then selected the middle field by malignant count across specimens. Scores were excluded from selection. Tiles aggregate cells over 10 µm squares.

**Vascular analyses.** We used cell2location [7] in breast and renal Visium sections and assessed melanoma sections separately [8]. For F9, 100 µm grids required ≥5 cells and ≥300 transcripts per lineage, with at least 30 common grids. We adjusted for lineage-specific depth. We calculated a 16-gene malignant hypoxia score in five distance bands up to 25, 50, 100, 200 and beyond 200 µm, requiring ≥20 cells per eligible band. We used 200 matched gene sets and 10,000 sign flips. Replication used malignant-specific gene nulls. A post hoc TNBC control with malignant-specific genes reduced the estimated gradient, consistent with partial transcript spillover. Endothelial matching in GSE348499 accounted for local distance, depth, tumour fraction and endothelial density. We used paired Wilcoxon tests and within-table multiplicity correction.

**Exploratory curves.** Within 0–200 µm we aggregated malignant counts in 10 µm bins with at least 20 cells and averaged log₂(1 + counts per 10,000) over the 16 measured genes. Specimens required five eligible bins. We averaged renal sections within patient, then averaged equally across available units. Bins needed at least four units and half the cohort rounded down. We fitted local linear regressions with a 50 µm tricube window and at least three supported bins. Pointwise percentile intervals used 1,000 resamples of patients for TNBC and ccRCC or sections for melanoma. The original five-band test remains primary.

<a name="extended"></a>

## Extended data and sensitivity analyses

**Atlas checks.** All 1,974,309 unique reference cell IDs matched the core atlas. Reconstructing the 1,196 × 44 matrix after plasma refinement gave zero mismatches. The T/NK analysis included 889,101 cells. The earlier fine-state reference was used for historical comparisons only. [Analysis record](runs/20261214_atlas_only_tex_module_discovery_v1.md) · [Label provenance](runs/20261214_r4_vs_manuscript_tex_labels_v1.md).

<details>
<summary>Extended Data 1 · Spatial families</summary>

[![Extended Data 1 · Spatial families](inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig3_maps.png)](inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig3_maps.png)

Each point is coloured by the family assigned to its local neighbourhood. The maps show the section with the largest lymphoid-module fraction in each illustrated cohort. They illustrate the geometry of the neighbourhoods and cannot estimate their typical prevalence. The six family labels were assigned after matching.

A stricter random matching control recovered a mean of 2.8 modules and a maximum of six. We therefore used the recurrent neighbourhoods to prioritise comparisons and tested specific relationships separately.

</details>

<details>
<summary>Extended Data 2 · Cluster stability and denominator choice</summary>

[![Extended Data 2 · Cluster stability and denominator choice](assets/publication/atlas-web-20261214/Fig5fg.png)](assets/publication/atlas-web-20261214/Fig5fg.png)

With whole-tissue captures alone (268 units), GZMK⁺ CD8⁺ cells joined the cluster at k = 3. Tex grouped with those cells separately from Treg and Tph at k = 4 and 5. Doubling the cell thresholds (364 units) preserved the three-state grouping at k = 3 and 4. At k = 5, Tex grouped with the two proliferating states.

**Tex–Tph passed the prespecified criteria in all three CLR designs** (r = 0.236, 0.233 and 0.269, respectively, with a primary permutation probability below 0.0001). Tex–Treg (0.136) was similar in magnitude to the background Tex–GZMK⁺ CD8⁺ comparison (0.148). The Treg–Tph partial correlation given Tex was **0.350** (95% source bootstrap interval 0.234–0.459). Thus Tex alone did not account for this association in the atlas. We report both representations. Their comparison was a post hoc diagnostic.

[TSV](assets/publication/atlas-web-20261214/Fig5f.tsv) · [JSON](assets/publication/atlas-web-20261214/Fig5g.json)

</details>

<details>
<summary>Extended Data 3 · Permutation tests across 1,100 pairs</summary>

[![Extended Data 3 · Permutation tests across 1,100 pairs](assets/publication/atlas-web-20261214/Fig4.png)](assets/publication/atlas-web-20261214/Fig4.png)

In 901 units, three selected associations passed minP (50,000 permutations), but none passed maxT. These exploratory pairs did not define the two branches.

</details>

<details>
<summary>Extended Data 4 · Alternative CRC proxies and HC3 models</summary>

[![Extended Data 4 · Alternative CRC proxies and HC3 models](assets/publication/atlas-web-20261214/Fig6.png)](assets/publication/atlas-web-20261214/Fig6.png)

This separate patient-level analysis used marker detection weighted by parent probability. Its Tph-like and Treg partial correlations with malignant MHC-II were 0.418 and −0.161. The joint regression contrast was 0.240 (−0.263 to 0.744). The four sources overlap the atlas. These are alternative estimates, not independent replication.

**Colorectal comparisons.** Four sources contributed 72 patients (GSE132465, GSE166555, GSE178341 and GSE205506). GSE178341 overlaps Pelka et al. [1]. Removing GSE205506 left 59 patients. We centred within source, estimated partial correlations conditional on Tex and resampled patients within source 10,000 times, repeating centring. Coefficient contrasts used HC3 intervals. Composition included purity and immune content, ISG included interferon-stimulated genes, IFNG and MHC-I, and partner included CXCR3 ligands. Full combined the first two sets and joint included all three. We corrected 12 comparisons per dataset and omission setting by Benjamini–Hochberg. The separate 19-feature screen used its own family per model. Figures S9–S17 detail control models, source removal, regional pairing, field eligibility and marker panels.

</details>

<details>
<summary>Extended Data 5 · Spatial matching</summary>

[![Extended Data 5 · Spatial matching](assets/publication/atlas-web-20261214/Fig7.png)](assets/publication/atlas-web-20261214/Fig7.png)

Differences compare A with B within patients. The fraction of CXCL9/10-positive neighbours was higher around A in all 11 evaluable centres at 30 µm. After matching within 200 µm grids, five of nine estimates were positive (q = 0.539). Patient eligibility varies by test. No matched-grid interval was available.

</details>

<details>
<summary>Extended Data 6 · Regional maps and density settings</summary>

[![Extended Data 6 · Regional maps and density settings](assets/publication/preprint-v4/Fig5.png)](assets/publication/preprint-v4/Fig5.png)

N = 5, 30 and 60 reuse melanoma sections. Three of 13 directional comparisons passed joint correction.

</details>

<details>
<summary>Extended Data 7 · Local expression and five distance bands</summary>

[![Extended Data 7 · Local expression and five distance bands](assets/publication/atlas-web-20261214/Fig10.png)](assets/publication/atlas-web-20261214/Fig10.png)

The malignant projection uses jointly fitted weights. The three mean correlations summarise the original five-band tests.

We aggregated decontaminated expression by sample unit and lineage. The TME model used five views, 2,000 variable genes per view, within-source centring and ten factors. Rank associations used 10,000 within-source permutations. F10 missed the original criterion at a 50-cell threshold. The separate malignancy-inclusive model yielded F9. For its malignant-only projection we applied the malignant loading vector to centred expression and normalised by its squared norm. We used 5,000 source bootstrap resamples. The weights were trained jointly, so the projection is not an independent fit.

</details>

<details>
<summary>Extended Data 8 · Matched endothelium</summary>

[![Extended Data 8 · Matched endothelium](assets/publication/atlas-web-20261214/Fig11.png)](assets/publication/atlas-web-20261214/Fig11.png)

ANGPT2 was higher in the tip-like group in all 28 eligible patients (median 2.02-fold). Venous endothelium showed higher SELP and SELE (2.41-fold and 2.38-fold) and lower KDR (0.56-fold). In contrast, matched neighbourhoods showed no clear difference in malignant hypoxia or CD8⁺ proportion at 50 or 100 µm after correction.

</details>

<a name="references"></a>

## Selected references

[1] Pelka K, et al. Spatially organized multicellular immune hubs in human colorectal cancer. Cell. 2021,184:4734–4752. [doi:10.1016/j.cell.2021.08.003](https://doi.org/10.1016/j.cell.2021.08.003).

[2] Luca BA, et al. Atlas of clinically distinct cell states and ecosystems across human solid tumors. Cell. 2021,184:5482–5496. [doi:10.1016/j.cell.2021.09.014](https://doi.org/10.1016/j.cell.2021.09.014).

[3] Shi Q, et al. Cross-tissue multicellular coordination and its rewiring in cancer. Nature. 2025,643:529–538. [doi:10.1038/s41586-025-09053-4](https://doi.org/10.1038/s41586-025-09053-4).

[4] Yang S, et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biol. 2020,21:57. [doi:10.1186/s13059-020-1950-6](https://doi.org/10.1186/s13059-020-1950-6).

[5] Nofech-Mozes I, et al. Pan-cancer classification of single cells in the tumour microenvironment. Nat Commun. 2023,14:1615. [doi:10.1038/s41467-023-37353-8](https://doi.org/10.1038/s41467-023-37353-8).

[6] Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019,16:1289–1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).

[7] Kleshchevnikov V, et al. Cell2location maps fine-grained cell types in spatial transcriptomics. Nat Biotechnol. 2022,40:661–671. [doi:10.1038/s41587-021-01139-4](https://doi.org/10.1038/s41587-021-01139-4).

[8] Thrane K, et al. Spatially resolved transcriptomics enables dissection of genetic heterogeneity in stage III cutaneous malignant melanoma. Cancer Res. 2018,78:5970–5979. [doi:10.1158/0008-5472.CAN-18-0747](https://doi.org/10.1158/0008-5472.CAN-18-0747).

[9] Maxwell PH et al. [Oxygen-dependent regulation of HIF by VHL](https://pubmed.ncbi.nlm.nih.gov/10353251/). Nature (1999).

[10] [VHL alterations, HIF and CAIX in renal tumours](https://pubmed.ncbi.nlm.nih.gov/21547579/).

> **Working draft.** The author line follows the earlier manuscript. Authorship, affiliations, funding, ethics, disclosures, full references and final methods require confirmation for the integrated version. Prospective imaging is a study proposal.

<a name="supplement"></a>

## Supplementary figures

Original numbering is retained for traceability. S1–S3 belong to the earlier analyses and are archived below. S4–S18 document additional comparisons and technical controls.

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

Models used the same strata and HC3 procedure as Extended Data 4. The within-family minimum q for the refit MHC-II series was 0.275. The CXCR3 ligand comparison used the primary fit.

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
<summary>Figure S18 | Transfer accuracy after convergence</summary>

[![Figure S18 | Transfer accuracy after convergence](assets/publication/six-figures/FigS18.png)](assets/publication/six-figures/FigS18.png)

We refitted the historical logistic SGD classifier with 4,574 features, unchanged tolerance, seed 20261210 and an iteration cap of 1,500. The full fit converged in 631 iterations and all six leave-one-source-out fits converged in 515–863 iterations. Spearman ρ reached 0.70 in five of six strata for Tex and Treg and all six for Tph-like cells. Median Treg fractions were underestimated in every stratum. No transferred predictions entered the main figures. [CSV](assets/publication/six-figures/transfer.csv)

</details>

<a name="data"></a>

## Data and code availability

- [S1a · Modules](assets/publication/preprint-v4/Table_S1a_reference_module_summary.tsv)

- [S1a · Membership](assets/publication/preprint-v4/Table_S1a_reference_module_members.tsv)

- [S2 · Sources](assets/publication/preprint-v4/Table_S2_source_registry.tsv)

- [S3 · Identity key](assets/publication/preprint-v4/Table_S3_Figure1_identity_number_key.tsv)

[Spatial modules](runs/20261211_xenium_pancancer_modules_v1.md) · [Hypoxia gradient](runs/20261209_F9_spatial_TNBC_v1.md) · [Endothelial matching](inventories/analysis/2026-12-12/F9_F10_TNBC_bridge_v1/README.md) · [Atlas revision](docs/INTEGRATED_DRAFT_PARAMETERISATION_EDITS_20261214.md)

[Figure data](assets/publication/six-figures/README.md) · [Spatial replication](runs/20261209_F9_spatial_replication_RCC_MEL_v1.md) · [CRC imaging](runs/20261213_T417.md)

Individual records and fitted objects remain in the controlled research environment. Both imaging experiments are planned.

## Version history

The transfer benchmark in Figure S18 is separate from atlas discovery. The earlier analyses and PDFs are available in the [11-figure archive](https://github.com/XX-114514/Pancancer_log/blob/89c77c347d0a87dfdbc32b474616b2e3910b7216/README.md).

[↑ Contents](#top)
