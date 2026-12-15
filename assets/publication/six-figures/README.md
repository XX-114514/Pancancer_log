# Figure data · 15 December 2026

[English paper](../../../README.md) · [中文论文](../../../README.zh-CN.md)

| Figure | Input or summary | Interpretation |
|---|---|---|
| 1 | [Sources](../preprint-v4/Table_S2_source_registry.tsv) · [Identities](../preprint-v4/Table_S3_Figure1_identity_number_key.tsv) | The harmonised atlas contains the TME view. Of 52,440 candidate plasma cells, 49,430 have resolved isotypes and enter the 44-identity matrix. |
| 2 | [W](W.csv) · [Activity](enrich.csv) · [Edges](edges.csv) · [Neighbourhoods](modules.tsv) | CM01–CM15 in the export map in order to RM01–RM15. W columns sum to one. Activity rows are mean within-unit shares by cancer. The first ten SM rows meet the three-cancer criterion. |
| 3 | [T/NK correlations](corr.csv) · [Remodelling](remodel.csv) · [Expression contrasts](partners.tsv) | Source-centred atlas log-ratios. The remodelling fit excludes T/NK. The MHC-II comparisons condition on Tex. |
| 4–5 | [Candidate axes](axes.csv) · [Proximity](adjacency.tsv) | Unit-level expression correlations and pointwise source bootstrap intervals. Endothelial ANGPT2 and TEK come from the same compartment. |
| 6 | [Profiles](profiles.tsv) | Scores on a 2 µm evaluation grid from 10 µm bins. Pointwise percentiles omit bootstrap draws lacking three supported bins. No between-assay calibration. |

The 72-patient colorectal proxy analysis in Extended Data 4 reuses atlas sources. Its labels and denominator differ from those in Figure 3. The earlier six-source transfer model supplies no labels to these figures.

## Reproduction notes

The controlled run is 20261214_atlas_web_refit_v1. Raw counts, coordinates, identifiers, spatial tiles and fitted estimators remain private. All new exploratory bootstraps use seed 20261214.

- Reconstruct the count matrix with the R4 plasma overlay, tiers A/B/B2/C1, accepted identities and eligible units. Compare the 52,624 entries, including zeros. The reference has 70 sources and 27 cancer labels.
- Use the [atlas clustering design](../../../runs/20261214_atlas_only_tex_module_discovery_v1.md) and the no-T/NK factor with its original sign alignment. Intersect by sampling unit before requiring five units per source. Obtain malignant mean expression from the [malignant pseudobulk analysis](../../../runs/20261209_T4_ifn_mhc2_tex_adjustment_v1.md).
- For signalling, join the decontaminated malignant, T/NK and endothelial lineage pseudobulks from the [multi-view fit](../../../runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md). Recompute each correlation from resampled, within-source-centred cross-products.
- Reuse the [CRC masks](../../../runs/20261213_T417.md), [TNBC](../../../runs/20261209_F9_spatial_TNBC_v1.md) and [renal and melanoma](../../../runs/20261209_F9_spatial_replication_RCC_MEL_v1.md) distance definitions. The new curves give equal weight to patients in TNBC and ccRCC and sections in melanoma. The primary five-band tests are unchanged.

The independently recomputed Figure 3 matrix agrees with the [frozen T/NK export and cluster assignments](../../../inventories/analysis/2026-12-14/atlas_only_tex_module_v1/README.md) to floating-point precision across all 144 entries.

[Figure S18](transfer.csv) reports the separate transfer benchmark. The full model and all six held-out fits converged. Rank agreement does not resolve the downward bias in Treg fractions.

## Rendering · 15 December 2026

`code/` holds the scripts that draw the six main figures. `style.py` carries the
shared visual system (two-colour semantic axis, the contact / region / gradient
scale ribbon, five type sizes, one outer margin); `cluster.py` is the
average-linkage routine used for the Figure 3 dendrogram. Each script reads only
the tables in this directory and writes one PNG:

```
cd assets/publication/six-figures/code && python3 fig3.py
```

Three panel groups could not be redrawn here, because the cell-level embeddings
and the Xenium tiles are not in this repository. They are the published renders,
reused at their original resolution and stored in `panels/`:

| Panel group | File |
|---|---|
| Figure 1 c–f, the four maps and the identity key | `panels/Fig1_cf_umaps.png` |
| Figure 4 a–b, the 200 µm colorectal field | `panels/Fig4_ab_field_maps.png` |
| Figure 6 c–e, the 200 µm tile fields | `panels/Fig6_cde_tile_fields.png` |

The two web PDFs are typeset from the two READMEs by
`scripts/build_preprint_pdf.py`, which needs XeLaTeX and the Arial Unicode MS
font:

```
python3 scripts/build_preprint_pdf.py
```

Every heading, paragraph, figure and caption in a PDF is read from the
Markdown, so the PDFs cannot drift from the paper. Figures are downsampled and
palette-encoded for embedding, at about 280 ppi for a main figure and 210 ppi
for a plate.

Figure 1's panel letters were re-lettered over the reused raster; Figure 4's
legend was redrawn so that it reads Tph-like CD4. No value, model, annotation or
test family changed in this pass. The dendrogram in Figure 3a is computed by
`cluster.py` from `corr.csv` and is not an output of the clustering run reported
in the text.
