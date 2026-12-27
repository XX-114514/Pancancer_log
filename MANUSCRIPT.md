# Interferon-associated states in human tumours across patients and within tissue neighbourhoods

**Research article draft** · [Atlas31](README.md) · [Validation priorities](VALIDATION.zh-CN.md) · [Source inventory](docs/homepage/DATA_AND_FIGURES_20261227.md)

## Abstract

Do the myeloid states that track CD8 T-cell state fractions across tumours also mark local immune neighbourhoods? We examined lineage-specific state fractions in Atlas31, measured interferon-associated neighbourhoods in three spatial cohorts and evaluated related transcriptional changes during immunotherapy. Among 566 patient keys across 14 cancer codes, the fraction of IFIT1-labelled CD8 T cells correlated more closely with the IFIT1-labelled than the CXCL9-labelled myeloid fraction (mean within-code Spearman ρ, 0.542 versus 0.218). In breast, melanoma and renal tissue, 16 of 18 tests of cross-lineage enrichment within 30 µm met prespecified criteria. Type II-biased signatures yielded higher median enrichment than type I-biased signatures in all nine cohort–lineage comparisons. The signatures and eligible specimens differed across assays. In two further treatment cohorts, changes in exhausted CD8 and CXCL9 myeloid scores correlated across 42 patients (r = 0.608, 95% CI 0.322–0.786). An adjusted analysis remained inconclusive. These observations motivate paired measurements of interferon-associated abundance and proximity in the same tumours. Their value for treatment selection remains unknown.

## Introduction

Tumours with similar immune infiltration can differ in how immune cells occupy tissue. EcoTyper and subsequent pan-cancer studies resolved recurrent cellular ecosystems [1,2]. DIALOGUE linked transcriptional variation across cell types [3]. Spatial maps have identified multicellular immune hubs and organised lymphoid structures [4,5], while macrophage CXCL9 and SPP1 expression marks broader cellular programmes [6]. These findings make a generic claim of multicellular coordination insufficient to distinguish the biology of individual states.

A patient can have many interferon-responsive cells in two lineages even if they occupy separate territories. Conversely, a rare population may concentrate near another lineage. We therefore asked which myeloid states track a fixed CD8 T-cell state across patients, then measured local enrichment of related interferon signatures in intact tissue. A separate longitudinal analysis examined whether a CXCL9-associated myeloid programme changes alongside exhausted CD8 T cells. Each analysis estimates a different association.

## Results

### A pan-cancer screen resolves two myeloid correlates of an IFIT1-labelled CD8 state

[Atlas31 L4 v1.4](releases/atlas31_L4_v1.4/README.md) contains 2,375,295 cells in 159 clusters. Filtering retained 136 clusters comprising 2,333,627 cells before pair-specific eligibility. Among ten selected comparisons, cycling CD4 and CD8 fractions correlated positively in 14 of 14 cancer codes (592 patient keys, mean ρ = 0.627). Hypoxia-associated myeloid and fibroblast/mural fractions correlated positively in 12 of 12 (375 keys, ρ = 0.511). The myeloid and CD8 interferon-stimulated gene (ISG) fractions tracked each other in 13 of 14 (566 keys, ρ = 0.485). Positive direction does not imply significance in each cancer.

![Atlas reference](assets/publication/20261227_progress/P1_atlas31_v14_overview.png)

**Figure 1. Reference annotation.** The overview displays 500,000 sampled cells. Eligibility was determined from the full release.

![Ten comparisons](assets/publication/20261227_progress/P2_pancancer_state_pairs.png)

**Figure 2. State fractions across cancer codes.** Each cell represents a within-code association aggregated across qualifying sources. The full [ten-pair analysis](runs/20261223_atlas31_panpairs.md) includes sensitivity analyses and coverage.

Holding the CD8 IFIT1 label fixed separated two myeloid correlates. Both correlations were positive in 13 of 14 codes, but their magnitude differed. The [paired audit](runs/20261223_atlas31_ws1_audit.md) estimated a difference of 0.325 favouring myeloid IFIT1 over CXCL9 (Holm-adjusted P = 0.0003). Leaving out one code at a time yielded means of 0.525–0.592 and 0.196–0.259, respectively. Among observations with both states detected, the respective estimates were 0.619 and 0.097 in different subsets (314 and 320 keys). The difference was specific to the comparison tested. For CXCL10-labelled endothelial and fibroblast states, there was little evidence of a difference between myeloid correlates (adjusted P = 0.901 for each).

### Local enrichment spans three partner lineages

We asked whether myeloid cells expressing an interferon-associated signature had nearby cells from another lineage expressing the same signature. At 30 µm, 16 of 18 tests passed four criteria in triple-negative breast cancer (TNBC), melanoma (MEL) and renal cell carcinoma (RCC). The exceptions involved the type I-biased programme in TNBC with CD8 T cells and in RCC with endothelium (maxT P = 0.114 and 0.147). Colorectal CosMx data lacked sufficient evaluable units at this radius. Spatial support is therefore partial under the two-platform rule.

![Local enrichment](assets/publication/20261227_progress/P5_interferon_neighbourhoods.png)

**Figure 3. Neighbourhood enrichment around programme-positive monocytes and macrophages.** Open symbols indicate unmet criteria. Vertical marks denote the matched-gene threshold. The following table gives median log₂ enrichment with unit counts in parentheses. Units are patients in TNBC and RCC and regions in MEL. EC denotes endothelial cells and Fib denotes fibroblasts.

| Cohort | Partner | Type I (n) | Type II (n) | II minus I |
|---|---|---:|---:|---:|
| TNBC | CD8T | 0.334 (11) | 0.836 (15) | +0.502 |
| TNBC | EC | 0.830 (39) | 1.167 (31) | +0.337 |
| TNBC | Fib | 0.633 (43) | 0.987 (41) | +0.354 |
| MEL | CD8T | 0.792 (8) | 1.129 (9) | +0.337 |
| MEL | EC | 1.201 (11) | 1.759 (11) | +0.558 |
| MEL | Fib | 1.094 (13) | 1.782 (12) | +0.688 |
| RCC | CD8T | 0.442 (8) | 1.142 (8) | +0.701 |
| RCC | EC | 0.302 (10) | 1.190 (9) | +0.889 |
| RCC | Fib | 1.024 (10) | 2.956 (10) | +1.932 |

All nine differences were positive. Seven comparisons had unequal unit counts. Even equal counts do not establish identical membership. Differences use unrounded [panel summaries](runs/snapshots/20261224_ws2_spatial/) and are descriptive differences of medians. The nine rows share cohorts and cell populations. No paired test of type II superiority follows from their signs.

The hypoxia comparison illustrates a further limit of transferring cluster labels to tissue. Removing joint non-detections reduced mean ρ to 0.294 across six eligible codes. In tissue, none of seven evaluable gradient comparisons met the joint criterion because the fibroblast proxy never exceeded its matched-gene baseline. Only seven of 18 residual neighbourhood combinations were measurable and none passed. The failed gradient prerequisite precludes separate interpretation of this second step. Malignant-cell distance to vessels is a [separate question](PREPRINT_20261214.md#fig5).

### A related myeloid programme tracks CD8 changes during treatment

The [immunotherapy atlas](runs/20261223_ici_atlas_v2_p0_p2_recheck_L4_v1.md) includes 4,757,021 cells from 400 patients across 16 cohorts. No global module satisfied all stability and holdout requirements (CoVarNet 0/92, DIALOGUE 0/35). We examined predefined programmes for exhausted CD8 T cells (Tex), CXCL13-expressing helper-like CD4 T cells and CXCL9-associated myeloid cells. Tex differs from the IFIT1-labelled CD8 state in Figure 2.

| Programme changes | Discovery r (pairs) | Additional cohorts r [95% CI] | Patient Holm P | Gene Holm P |
|---|---:|---|---:|---:|
| Tex and CXCL13 CD4 | 0.628 (134) | 0.537 [0.295, 0.726] | 0.0017 | 0.276 |
| Tex and CXCL9 myeloid | 0.575 (100) | 0.608 [0.322, 0.786] | 0.00015 | 0.009 |
| CXCL13 CD4 and CXCL9 myeloid | 0.621 (101) | 0.305 [−0.011, 0.534] | 0.053 | 0.276 |

![Paired changes](assets/publication/20261227_progress/P3_ici_paired_change.png)

**Figure 4. Changes in programme scores during treatment.** The primary analysis used source-wise rank-normal scores. The exploratory analysis changed the scale, removed overlapping genes and controlled for ISG changes. Discovery sample sizes vary by pair.

Only the Tex–CXCL9 pair passed both external tests. Source estimates were 0.699 in oesophageal squamous cancer and 0.401 in head and neck cancer. The latter interval included zero. The full three-pair hypothesis failed. For Tex–CXCL9, the exploratory adjusted estimate was 0.339 (95% CI −0.054 to 0.608). Several modelling changes preclude attributing attenuation to interferon alone. No discovery response association survived q < 0.05.

An [exploratory regional analysis](runs/20261227_ici_triad_grid_autocorr_v1.md) instead identified CXCL13 CD4 and CXCL9 myeloid co-enrichment in 200 µm squares in TNBC and MEL. LAMP3-labelled dendritic cells showed similar associations. Residual false-positive inflation makes RCC borderline. These findings do not establish a specific three-cell niche or direct contact.

## Discussion

The most reproducible abundance contrast involved a fixed IFIT1-labelled CD8 state. In tissue, enrichment was consistently larger for the type II-biased marker set. One explanation is that widespread interferon responses and focal chemokine-rich regions contribute differently to an inflamed tumour. An alternative is that thresholds, marker prevalence, transcript detection and specimen selection account for the ordering. The spatial analysis changes both partner labels, whereas the atlas comparison holds the CD8 label fixed. A direct test must hold the partner definition and the tissue units constant.

The clinical question is whether tissue organisation adds information beyond inflammation measured in bulk. Existing immune hubs, dendritic cell–helper niches and inflamed expression profiles already provide strong comparators [4,7,8]. The present observations support examining a tissue readout of immune activity. They do not establish a prognostic assay, a treatment interaction or an indication for checkpoint blockade. Treatment combinations, sampling site and biopsy versus surgery could all influence paired measurements.

Taken together, these data nominate a specific comparison for independent testing. In tumours with similar CD8 and myeloid state fractions, does the location of CXCL9-associated cells explain additional variation in local CD8 organisation?

## Methods

**Reference and sampling.** We used the released group–cluster mapping, excluding quality grade Q and clusters with at least half their cells from one source. For the ten-pair screen both lineages required at least 20 cells in the same sampling unit. We averaged valid fractions within source, cancer code and patient key. Source–code strata required five keys and variation on both sides. Codes required 15 eligible keys. Within-stratum Spearman correlations were weighted by n−1 within code, then averaged equally across codes. We permuted partner ranks 9,999 times within strata and applied Holm correction across ten pairs. Upstream selection used the same atlas. The later IFIT1/CXCL9 comparison belongs to the separate [audit family](runs/20261223_atlas31_ws1_audit.md).

**Spatial analysis.** The [protocol](docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md) required detection of at least two panel genes per signature. Xenium sets comprised IFIT1, IFIT2, IFIT3, MX1, RSAD2 and OAS1, or CXCL9, CXCL10, CXCL11, GBP1 and IDO1. These sets indicate response patterns and cannot identify the cytokine source. For each section we compared the fraction of positive myeloid cells with at least one positive partner within radius to its mean under 1,000 within-section, within-lineage label permutations. A pass required positive median log₂ enrichment, maxT P < 0.05 across the radius and pair family, enrichment above the 95th percentile of 30 prevalence-matched gene controls and positive direction in at least 60% of units with at least three positive units. The [report](runs/20261224_atlas31_ws2_spatial.md) details proxy and coverage limitations. The 200 µm analysis used a separate grid-shift null.

**Longitudinal analysis.** We correlated within-patient score changes across individuals using the [discovery specification](runs/20261225_ici_atlas_v2_L4_niche_v1.md). The [external analysis](runs/20261226_ici_triad_external_validation_v1.md) included 27 pairs from GSE314906 and 15 from GSE232240. We centred changes within source, pooled correlations and resampled patients within source 10,000 times. Patient permutations and matched-gene tests used separate Holm families. Accession checks found no exact overlap with discovery, although earlier analyses had accessed both cohorts and patient overlap across archives cannot be excluded. There was no untreated comparator.

## Data availability and declarations

[Aggregate results and figure sources](docs/homepage/DATA_AND_FIGURES_20261227.md) and [figure code](assets/publication/20261227_progress/code/) accompany this article. The reference overview is a released image. Individual-level records are excluded. Before submission the authors must verify source permissions, ethics and consent statements, cohort overlap, authorship, affiliations, contributions, funding and competing interests.

## References

1. Luca BA et al. [Atlas of clinically distinct cell states and ecosystems across human solid tumors](https://doi.org/10.1016/j.cell.2021.09.014). Cell (2021).
2. Yang X et al. [Single-cell profiling defines cellular ecosystems and malignant cell state coupling across pan-cancer tumor microenvironments](https://doi.org/10.1186/s12943-026-02741-3). Molecular Cancer (2026).
3. Jerby-Arnon L, Regev A. [DIALOGUE maps multicellular programs in tissue from single-cell or spatial transcriptomics data](https://doi.org/10.1038/s41587-022-01288-0). Nature Biotechnology (2022).
4. Pelka K et al. [Spatially organized multicellular immune hubs in human colorectal cancer](https://doi.org/10.1016/j.cell.2021.08.003). Cell (2021).
5. Cho KS et al. [Pan-cancer spatial atlas of tertiary lymphoid structures](https://doi.org/10.1126/science.adz2742). Science (2026).
6. Bill R et al. [CXCL9:SPP1 macrophage polarity identifies a network of cellular programs that control human cancers](https://doi.org/10.1126/science.ade2292). Science (2023).
7. Magen A et al. [Intratumoral dendritic cell–CD4⁺ T helper cell niches enable CD8⁺ T cell differentiation following PD-1 blockade in hepatocellular carcinoma](https://doi.org/10.1038/s41591-023-02345-0). Nature Medicine (2023).
8. Ott PA et al. [T-cell-inflamed gene-expression profile, programmed death ligand 1 expression, and tumor mutational burden predict efficacy in patients treated with pembrolizumab across 20 cancers](https://doi.org/10.1200/JCO.2018.78.2276). Journal of Clinical Oncology (2019).
