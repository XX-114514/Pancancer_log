# 20261218_ici_atlas_v2_stage6_fine_annotation_v1

- **Date**: 2026-12-18
- **Upstream Base**: [20261217_ici_atlas_v2_upstream_remediation_v1.md](20261217_ici_atlas_v2_upstream_remediation_v1.md) (`4,757,021` admitted cells across 16 ICI cohorts)
- **Plan & Review Compliance**: [ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md](../docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md), Codex T/NK review (`logs/codex/2026/2026-12-17_tnk-review.md`, cloud session)
- **Scripts**:
  - Orchestrator: [scripts/ici_atlas_v2_upstream_remediation_v1/submit_stage6_lineages.sh](../scripts/ici_atlas_v2_upstream_remediation_v1/submit_stage6_lineages.sh)
  - Hardened pipeline (`60`–`67` + `lineage_specs.json`): [scripts/ici_atlas_v2_full_integration_prep_v1/](../scripts/ici_atlas_v2_full_integration_prep_v1/)
- **Curated Label Inventories (Sanitized, Zero Patient Data)**: [inventories/analysis/2026-12-18/stage6_fine_v1/](../inventories/analysis/2026-12-18/stage6_fine_v1/)
  - `endothelial_cluster_labels_r2.5.tsv`
  - `stromal_cluster_labels_r2.5.tsv`
  - `b_plasma_cluster_labels_r2.5.tsv`
  - `myeloid_cluster_labels_r2.5.tsv`
  - `t_nk_cluster_labels_r2.tsv` + `t_nk_sub_labels_r2.tsv`
- **Server Run Root (logical)**: `${SCRATCH_STAGE6_ROOT}/20261217_ici_atlas_v2_upstream_remediation_v1/stage6_fine` (**9.9 GB**; historical primary project runs untouched read-only)
- **Annotation Version**: `ici_v2_remediated_20261217`

## 1. Execution & SLURM Provenance

All 32 Stage 6 SLURM jobs across Phase 1 (25 jobs), Level-2 subclustering (1 job), per-lineage finalization (5 jobs), and full atlas merge (1 job) completed cleanly (`0:0`, zero failures).

| Stage / Lineage | SLURM JobIDs | Key Verified Result |
|---|---|---|
| Synthetic end-to-end test (`60`–`67`) | interactive (`scanpy`) | `SYNTHETIC_END_TO_END_PASSED` (exit `0`), incl. Codex P0-1/P0-2/P0-3 assertions |
| **Phase 1** (`60`+`32r4`+`61h`+`61vi`+`62cl`, 5 lineages) | `28646`–`28670` (25 jobs) | `0` HVG–marker overlaps, `0` HVG–program overlaps, `0` missing genes; all 5 GPU scVI 200-ep models converged (`-0.060%` to `-0.288%` last-10-ep drift) |
| **`endothelial` finalize** (`64`+`65`+`66`) | `28685` | `57,968` cells, 15 labels (`5` stable, `4` gradient, `6` qc_flag); **9/9** bio LOSO pass; 230 tumour units (9 sources) |
| **`stromal` finalize** (`64`+`65`+`66`) | `28694` | `131,480` cells, 16 labels (`3` stable, `6` gradient, `7` qc_flag); **8/9** bio LOSO pass (`Fib_subepithelial` CRC-enriched); 261 tumour units (9 sources) |
| **`b_plasma` finalize** (`64`+`65`+`66`) | `28696` | `460,884` cells, 12 labels (`4` stable, `6` gradient, `2` qc_flag); **10/10** bio LOSO pass; 349 tumour units (14 sources) |
| **`myeloid` finalize** (`64`+`65`+`66`) | `28697` | `509,876` cells, 18 labels (`6` stable, `8` gradient, `4` qc_flag); **14/14** bio LOSO pass; 406 tumour units (14 sources) |
| **`t_nk` Level-2 subcluster** (`63`) | `28715` (`6m16s`) | 8 composite `leiden_r2` parents (`0,3,5,6,11,17,20,23`) → 75 subclusters |
| **`t_nk` finalize** (`64`+`65`+`66`) | `28720` (`9m42s`) | `3,258,692` cells, 33 labels (`3` stable, `18` gradient, `12` qc_flag); **21/21** bio LOSO pass (`r=0.9425–0.9992`); 525 tumour units (15 sources) |
| **Stage 6E Full Atlas Merge** (`67`) | `28721` (`2m11s`) | `4,757,021` cells merged (`4,418,900` = `92.89%` fine-annotated); `0` overlaps, `0` dropped, `0` unmapped |
| **Publication UMAP & Dotplot Suite** (`68`) | `28774`, `28776` (`0:0`, zero warnings) | 7 publication figures (`Fig1`–`Fig6` + `FigS1`, 300-DPI PNG + editable Vector PDF) + full-cell dotplot summary TSVs under `$RUN/stage6_fine/figures_v1/` |
| **Downstream Readiness Audit** (`69`) | `28775` (`1m48s`, `0:0`) | Design-only audit (zero p-values): `589` verified tumour units (`350` patients), `7` paired cohorts (`136` patients), `4` imaging + `2` pathological response cohorts, `249`/`232`/`194` backbone units for 4/5/6-view DIALOGUE & CoVarNet |

## 2. Per-Lineage Convergence, Unconfounded ARI & Reference Concordance

| Lineage | Cells | HVG / Mk | scVI `val_elbo` (ep 1 → 200, last-10 drift) | Ref Key (`#cl`) | Raw Seed ARI | Pre→Post Vote Agree (ARI) | Indep Sub Post-Vote ARI | Agree CT-Low | Agree R4 | Harmony `alt` Agree (High-Conf) |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| `endothelial` | 57,968 | 2000 / 49 | `855.42 → 616.08` (`-0.130%`) | `leiden_r2.5` (43) | `0.5208` | `1.0000` (`1.0000`) | n/a (full) | n/a | `0.7182` | `0.7206` (`0.7776`) |
| `stromal` | 131,480 | 2000 / 58 | `1075.02 → 766.42` (`-0.082%`) | `leiden_r2.5` (48) | `0.7213` | `1.0000` (`1.0000`) | n/a (full) | n/a | `0.5649` | `0.6644` (`0.6849`) |
| `b_plasma` | 460,884 | 3000 / 56 | `847.19 → 661.19` (`-0.067%`) | `leiden_r2.5` (41) | `0.5328` | `0.8923` (`0.7962`) | `0.4411` | `0.8515` | `0.7371` | `0.7169` (`0.7390`) |
| `myeloid` | 509,876 | 3000 / 99 | `1203.35 → 864.23` (`-0.060%`) | `leiden_r2.5` (50) | `0.5678` | `0.9033` (`0.8037`) | `0.5709` | `0.7263` | `0.6208` | `0.6214` (`0.6601`) |
| `t_nk` | 3,258,692 | 3000 / 110 | `577.67 → 451.98` (`-0.288%`) | `leiden_r2` (38 + 75 sub) | `0.5608` | `0.8547` (`0.7339`) | `0.4420` | `0.5935` | `0.5880` | `0.4630` (`0.5225`) |

## 3. Merged Atlas Summary (`merged_atlas_v1/receipt.json`)

- **Total cells**: `4,757,021`
- **Fine-annotated (`fine_assigned_cells`)**: `4,418,900` (`92.89%`)
  - `fine_t_nk`: `3,258,692` (33 labels; rescued `255,088` NK/ILC cells broadly bucketed as `T`)
  - `fine_myeloid`: `509,876` (18 labels)
  - `fine_b_plasma`: `460,884` (12 labels)
  - `fine_stromal`: `131,480` (16 labels)
  - `fine_endothelial`: `57,968` (15 labels)
- **Broad-tier retained**:
  - `v3_broad_pending` (`Broad_Epithelial_malignant_pending`): `295,671` (`6.22%`)
  - `v3_broad_mast` (`Mast_TPSAB1`): `19,508` (`0.41%`)
  - `v3_broad_ambiguous` (`Unresolved_broad_ambiguous`): `22,942` (`0.48%`)
- **By `stability_tier`**:
  - `stable_discrete` (21 states): `1,112,237` (`23.38%`)
  - `gradient_or_embedding_sensitive` (42 states): `3,081,152` (`64.77%`)
  - `pending`: `295,671` (`6.22%`)
  - `qc_flag` (lineage contam `85,916` + lineage unresolved `139,595` + broad ambiguous `22,942`): `248,453` (`5.22%`)
  - `broad_consensus`: `19,508` (`0.41%`)

### 3.1 `stable_discrete` Biological States Across the Atlas (21 States; Passed Resolution, Harmony >= 0.70, and LOSO)

- **Endothelial (5)**: `EC_venous` (21,010), `EC_capillary` (8,461), `EC_arterial` (5,987), `EC_lymphatic` (2,407), `EC_sinusoidal_LYVE1` (940)
- **Stromal (3)**: `CAF_matrix` (42,826), `SMC` (12,850), `Pericyte` (11,980)
- **B/Plasma (4)**: `B_mem` (149,928), `B_naive` (120,101), `Plasma_other` (76,863), `B_GC` (7,662)
- **Myeloid (6)**: `Mono_CD14` (151,121), `cDC2` (39,368), `Mono_CD16` (38,649), `pDC` (13,917), `cDC1` (9,726), `mregDC_LAMP3` (7,878)
- **T/NK (3)**: `CD4_Treg` (233,684), `NK_CD56bright` (102,195), `CD8_prolif` (54,684)

### 3.2 `gradient_or_embedding_sensitive` States & Continuous Programs (42 States; 41/42 Passed LOSO)

- **T/NK (18; all 18 passed LOSO `r = 0.9643–0.9992`)**: `CD4_Tcm_Tm` (437,343), `CD8_Tem_GZMK` (397,725), `CD4_Tn` (296,991), `CD8_Tex` (265,385), `CD8_MAIT` (213,490), `NK_CD56dim` (209,730, Harmony `0.6876`), `CD8_Tex_GZMK` (205,006), `CD8_Temra` (194,577), `CD4_Tph_CXCL13` (178,833), `CD8_Tn` (101,983), `CD8_Trm` (69,502), `T_memory_mixed` (65,466), `CD8_NKlike` (17,315), `CD4_Treg_prolif` (11,020), `TNK_ISG` (10,734), `ILC` (5,303), `TNK_prolif` (4,731), `NK_prolif` (3,970).
- **Myeloid (8; all 8 passed LOSO `r = 0.9746–0.9967`)**: `Mac_SPP1_TREM2` (84,464), `Mac_C1Q_FOLR2` (47,710), `Mac_CXCL9_IFN` (23,879), `Mac_IL1B_inflam` (22,086), `Mac_MARCO` (21,794), `Mye_ISG` (16,572), `Mye_prolif` (13,154), `Neutrophil` (2,203).
- **B/Plasma (6; all 6 passed LOSO `r = 0.8518–0.9984`)**: `Plasma_IgA` (34,667), `Plasma_IgG` (34,655), `B_atypical` (7,936), `B_prolif` (6,917), `B_ISG` (6,812), `Plasmablast` (3,441).
- **Stromal (6; 5/6 passed LOSO `r = 0.9691–0.9960`)**: `Fib_subepithelial` (20,290; LOSO fail `GSE236581 = 81.61%`, `r = 0.8369` — genuine CRC mucosal fibroblast enrichment), `Fib_PI16` (14,390), `Fib_APOD` (7,307), `CAF_inflam` (5,734), `Fib_CCL19` (5,535), `Fib_prolif` (1,497).
- **Endothelial (4; all 4 passed LOSO `r = 0.9869–0.9982`)**: `EC_capven_COL15A1` (7,043), `EC_tip` (2,110), `EC_ISG` (1,196), `EC_prolif` (656).

### 3.3 Tumour Continuous Programs (`66_lineage_unit_programs.py`)

| Lineage | `min_cells` | Tumour Units | Sources | Clean Cells | Excluded Contam | Programs (`n_present/n_defined`) |
|---|---:|---:|---:|---:|---:|---|
| `endothelial` | 30 | 230 | 9 | 43,364 | 7,530 | 5 programs (`29/29` genes) |
| `stromal` | 30 | 261 | 9 | 103,133 | 8,200 | 6 programs (`39/39` genes) |
| `b_plasma` | 50 | 349 | 14 | 232,577 | 11,860 | 7 programs (`31/31` genes) |
| `myeloid` | 50 | 406 | 14 | 336,448 | 17,107 | 8 programs (`45/45` genes) |
| `t_nk` | 200 | 525 | 15 | 1,810,346 | 40,753 | 7 programs (`48/48` genes) |

## 4. Transparent Scientific Caveats

1. **Exhaustion & TAM continua**: Primary downstream quantitative tests on T-cell exhaustion (`CD8_Tex` / `CD8_Tex_GZMK`), `CD4_Tph_CXCL13`, and macrophage polarization (`Mac_SPP1_TREM2` / `Mac_C1Q_FOLR2` / `Mac_CXCL9_IFN`) must anchor on patient-unit continuous programs (`66`), using discrete states as secondary/exploratory readouts.
2. **Ig heavy-chain exclusion in `b_plasma` HVG**: Mature plasma cells with mixed heavy-chain expression are transparently assigned `Plasma_other` (`76,863` cells); IgG vs IgA contrasts should use continuous `plasma_IgG` and `plasma_IgA` program scores.
3. **Organ specificity of `Fib_subepithelial`**: Flagged by LOSO (`GSE236581 = 81.61%`) due to colorectal mucosal biology; analyze within CRC/mucosal cohorts rather than unstratified pan-cancer models.
4. **Domain marker traps resolved**: Lung AT2 `LAMP3+ EPCAM+ KRT18+` cells (`myeloid c49`) quarantined as `Contam_Epithelial_doublet`; constitutive `PECAM1` expression on Plasma/Myeloid cells and native `KRT18` expression in normal ECs accounted for during curation.
5. **Private outputs remain strictly on server `/data1`**: No cell-level or patient-level matrices were copied into this repository.
