# Figure 1C lineage UMAPs: QC report (2026-12-31)

## Scope
- Atlas: the 10 stored group UMAPs, one figure each, filed under the five lineages (user decision, 2026-12-31). They are separate embeddings, so distances between groups (e.g. CD4 T vs CD8 T) cannot be read.
- Atlas merged versions (`*_merged_*`): one newly fitted UMAP each for T & NK, Myeloid, and B & Plasma, holding all admitted cells of the lineage. Endothelial and mesenchymal cells are one group each, so they need no merged version.
- ICI: the 5 stored lineage UMAPs, plus a second T & NK version (`T_NK_matched_*`) for comparison. Its UMAP was newly fitted in the latent in which the released T/NK labels were called.
- The 15 stored UMAPs were not refitted, rotated, rescaled or edited. No reclustering. Released labels are only grouped for display.

## Inputs
| | Atlas | ICI |
|---|---|---|
| Annotation | atlas31 L4 v1.4 (`l4_main_analysis=1`: 136 clusters, 2,333,627 cells), shown as `cluster_node` (133 states) | ICI atlas v2 L4 v1 (`l4_main_analysis=1`), epithelial cells left out; shown as 56 states |
| Coordinates | `atlas31_v14_figdata_20261223/out/umap_<group>.tsv.gz` | `stage6_fine/v4_<lineage>/clusters/umap_subsample_private.tsv.gz` |
| Latent | Harmony, 35 dims, HGNC gene space (the space the clusters were called in) | label-free scVI, 30 dims |
| UMAP | k 30, min_dist 0.3, spread 1, spectral init, seed 20261220, max 150,000 cells per group | scanpy, min_dist 0.3; subsample above about 250,000-400,000 cells |

Full paths and SHA256 of each coordinate file are in `source_data/receipt_*.json`. The input annotation tables were read only.

## Cells
| Panel | States | Plotted | In release | Same-state neighbours (random) |
|---|---:|---:|---:|---:|
| Atlas EC | 13 | 104,075 | 104,075 | 0.76 (0.11) |
| Atlas FibMural | 20 | 147,627 | 200,111 | 0.78 (0.07) |
| Atlas B | 11 | 145,298 | 189,848 | 0.83 (0.15) |
| Atlas Plasma | 5 | 113,518 | 113,518 | 0.91 (0.26) |
| Atlas CD4T | 17 | 147,027 | 485,287 | 0.64 (0.08) |
| Atlas CD8T | 19 | 148,741 | 558,638 | 0.55 (0.06) |
| Atlas NKILC | 10 | 121,445 | 121,445 | 0.85 (0.16) |
| Atlas MonoMac | 22 | 149,806 | 434,139 | 0.56 (0.06) |
| Atlas DC | 12 | 51,429 | 51,429 | 0.85 (0.12) |
| Atlas Gran | 4 | 75,137 | 75,137 | 0.98 (0.35) |
| Atlas B & Plasma, merged | 16 | 303,366 | 303,366 | 0.68 (0.09) |
| Atlas T & NK, merged | 46 | 1,165,370 | 1,165,370 | 0.45 (0.03) |
| Atlas Myeloid, merged | 38 | 560,705 | 560,705 | 0.58 (0.04) |
| ICI Endothelial | 6 | 25,589 | 25,589 | 0.74 (0.27) |
| ICI Mesenchymal | 7 | 47,427 | 47,427 | 0.78 (0.24) |
| ICI B & Plasma | 9 | 211,625 | 390,524 | 0.80 (0.27) |
| ICI Myeloid | 15 | 229,059 | 466,530 | 0.64 (0.16) |
| ICI T & NK, stored Stage-6 UMAP | 18 | 375,723 | 3,069,079 | **0.42 (0.08)** |
| ICI T & NK, matching latent | 18 | 600,000 | 3,069,079 | 0.60 (0.08) |

"Same-state neighbours" is the share of the 15 nearest cells on the UMAP that carry the same label. Where plotted is lower than release, the stored UMAP is a subsample. `n_cells`, `n_patients` and `n_datasets` in the mapping table always refer to all admitted cells.

## Needs attention
1. **ICI T & NK looks mixed, and this is not a drawing fault.** The release labels were called in a later, state-purified latent; the stored UMAP is from the earlier Stage-6 latent. The version in the matching latent is drawn as `T_NK_matched_*` (0.60 against 0.42; mean over states 0.49 against 0.33). Labels, numbers and colours are the same in both. A higher value is expected, because the labels were called in that latent, so it is not independent support for the labels.
2. **ICI mast cells (19,508) are not on any ICI figure.** The release keeps them as a separate lineage and they have no stored lineage UMAP. They stay in the mapping table with number 47, the Atlas mast-cell number.
3. **Excluded clusters are not drawn**, following the releases: Atlas 23 clusters, 41,668 cells; ICI 96 clusters, 442,880 cells. Reasons are quality class Q or one source holding at least half of the cells. This removes, for example, all ICI SMC, capillary and lymphatic EC clusters. List: `source_data/not_drawn_release_excluded.tsv`.
4. **Few states have validated Atlas-ICI equivalence.** 11 numbers are shared from the 2026-12-26 label transfer (reciprocal best match, at least 0.60 of transferred cells in the node, at least 0.40 of the node covered, compatible identity), plus mast cells by identity. These cut-offs were set for this figure after seeing the transfer table. No T/NK state qualifies; that transfer failed its own acceptance test. Unshared ICI states have their own numbers and colours, which leaves numbering gaps in both cohorts.
5. **Two shared names compress a difference:** `Plasma_05_Cycling_MKI67` is "Plasmablast" in the ICI release, and `B_14_GCLike_MKI67` is "B_prolif".

## Names and markers
- "Like" and "prog" are kept from the releases and mark unconfirmed identity. "MacLike" is shortened to the prefix `Mph`, and "Unresolved" is dropped when a gene is present. The full released name is in `cell_state`.
- Marker columns give the share of cells detecting the gene in the state and in the other admitted cells of its evidence panel.
- Weak support (kept, read with care): `EC_05_CapVenous_COL15A1` 0.72 vs 0.61; `Mo_02_Nonclassical_FCGR3A` 0.88 vs 0.71 in Atlas (0.94 vs 0.48 in ICI). `CD8T_12_TexLike_ENTPD1` 0.18 vs 0.12, only sixth of 19 CD8 clusters.
- Gene left out because it did not separate the state: `B_15_Unresolved` (ABCA1 0.04 vs 0.04), `Plasma_06_IEG` (NR4A1 0.40 vs 0.40; not evidence of activation, guardrail G-48).
- `Plasma_07_Unresolved` and `T_03_Unresolved` have no supported gene.
- Genes chosen for this figure in place of the released gene: FCGR3B (neutrophils), FCGR3A (nonclassical monocytes), TPSAB1 (mast cells). ICI releases often name no gene; the genes shown there come from the ICI detection tables.
- The four CD8 TexLike clusters are cluster identities from one partition, not independently validated states (G-57).
- ICI T/NK clusters are grouped by the phenotype written in the release rationale. `CD8T_27_Minor_CD8A` pools four tiny clusters (264 cells).

## Checks on the written files
All 19 panels pass 12 checks read from the SVG, PDF and PNG files (`source_data/output_checks.tsv`): legend names and numbers, colours present in the legend, every number on the UMAP, unique numbers and colours, every state plotted, no overlapping or clipped numbers, title-free version, all files present, TrueType PDF text, 600 dpi. Shared states have the same name, number and colour in both cohorts.

## Drawing
- Square window with equal units on both axes; random draw order, seed 20261231. States with fewer than 500 plotted cells are drawn last so they stay visible. Point size depends on cell number (0.12-1.2 pt²), alpha 0.85.
- Numbers sit at the density peak of their state, moved to the next free dense spot on collision. No leader lines were needed.
- Arial is not installed on the server. PDF and PNG use Liberation Sans (same metrics). SVG text asks for Arial first.
- Atlas cells without unit metadata have no patient ID; see `n_cells_without_patient`.

## ICI T & NK in the matching latent
- Input: label-free, state-purified scVI identity latent, 25 dims; all 3,069,079 admitted cells are covered.
- 600,000 cells were fitted: every cell of clusters with fewer than 2,000 cells, the rest at random. Small clusters are therefore over-represented on the map; cell numbers in the tables refer to all admitted cells.
- UMAP: Euclidean, k 15, min_dist 0.3, spread 1, spectral init, seed 20261231, umap-learn 0.6.0. One seed was run. Method: `scripts/01_fit_umap.py`.
- Side-by-side view: `ICI/04_T_NK/T_NK_comparison.png` (raster only; the numbers in its headings are the same-state neighbour shares).
- The two versions use different cell subsamples, so the comparison is between maps, not between identical cells.

## Atlas merged lineages
- Input: compartment-level Harmony, 35 dims. No subsampling: every admitted cell is fitted and plotted.
- UMAP: Euclidean, k 30, min_dist 0.3, spread 1, spectral init, seed 20261231, umap-learn 0.6.0. One seed was run. Method: `scripts/01_fit_umap.py`.
- The labels were called inside each group, not in this compartment-level space. Fine states therefore mix more than on the group maps (T & NK 0.45, against 0.55-0.85 on the three group maps). Use the group maps to show fine states and the merged maps to show how the groups relate.
- Share of the 15 nearest neighbours from the same group: B 1.00, Plasma 1.00; CD4T 0.92, CD8T 0.92, NKILC 0.91; DC 0.95, Gran 1.00, MonoMac 0.99.
- Numbers and colours are those of the group maps. Colours were chosen mainly to differ within a group map, so some pairs are close on the merged maps (smallest CIELAB distance 12 for T & NK: 9 and 33; 15 for Myeloid: 11 and 25; 17 for B & Plasma: 13 and 21). Read states by number.
- Panels with more than 24 states use a 78 mm map instead of 58 mm and a three-column legend.
