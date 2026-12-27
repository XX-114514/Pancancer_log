# 20261227 Track B: Xenium Prime 5K Unsupervised Spatial Cellular Neighborhood (CN) Discovery

- **Status**: COMPLETE (Exit code 0; post-hoc exploratory full rerun)
- **Frozen protocol**: [`docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md`](../docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md) (`57c483df`, G-11)
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackB_xenium_cn_v1/` (G-03)
- **Spatial data compliance (G-25)**: Strictly read-only reuse of existing annotated Xenium Prime 5K artifacts (`${PANCANCER_ROOT}/atlas31_v14_spatial_20261223/{TNBC,MEL,RCC}_Xenium5K/annot/cells_layered_PRIVATE.pkl`); zero new downloads, zero raw spatial re-annotation.
- **Guardrail cards read**: `GUARDRAILS.md`, `gene-space.md`, `annotation.md`, `modules.md`, `stats.md`, `server.md`.
- **Pre-execution synthetic test (`trackB_00_synth_test.py`)**: PASSED — 4 planted niches recovered at `k=10` with `ARI = 0.9917`; compartment-stratified null passed true intra-compartment co-localization (`p = 0.0099`) and rejected random intra-compartment mixing (`p = 0.0891`).

---

## 1. Cohort Coverage & Unsupervised K Selection (Blinded to Clinical Labels)

Following Schürch et al. (*Cell* 2020) and Bilous et al. (*Nat Methods* 2026, SPLIT), QC-passing cells (`broad_label != 'low_depth'`) were mapped into a mutually exclusive 24-state L4-aligned alphabet and clustered by kNN neighborhood composition (`k = 10` primary; `k = 20`, `k = 30`, and spillover-mitigated `ring > 15 µm` sensitivities) blinded to clinical labels:

| Panel | QC Cells / Total | Patients / Sections | Selected `K` | Split-half Cosine (`ARI`) | Concordance `k10` vs `k20` / `k30` / `ring>15µm` (mean centroid cos) |
|---|---:|---:|---:|---:|---:|
| **TNBC** (`GSE348499`) | 2,636,052 / 3,251,882 | 44 (25 pCR / 19 RD) / 44 | **8** | **0.937** (`0.713`) | `0.908` / `0.992` / `0.946` |
| **MEL** (`GSE316387`) | 1,037,739 / 1,118,184 | 15 (naive) / 15 | **12** | **0.827** (`0.823`) | `0.905` / `0.850` / `0.850` |
| **RCC** (`S-BIAD4387`) | 2,857,578 / 3,032,235 | 10 (9 naive + 1 Post-ICB `DI10`) / 42 | **8** | **0.866** (`0.594`) | `0.917` / `0.956` / `0.893` |

---

## 2. Unsupervised Discovery of Conserved Spatial Niches & Compartment-Stratified Null Verification

Across **all three cancer types**, completely unsupervised `k = 10` clustering recovered:
1. **Inflamed `Mye_CXCL9_pos` + `CD4T_CXCL13_pos` / `CD8T_Tex_pos` triad niche** (primarily in stroma/immune margin, **outside** B-cell aggregates, concordant with the 2026-12-27 B-aggregate mask audit `928e6b36`):
   - TNBC `CN08_Mye_CXCL9_pos__CD4T_CXCL13_pos` (`6.6%` of cells; `73.5%` stroma/margin, `10.2%` B-aggregate)
   - MEL `CN05_Mye_CXCL9_pos__CD4T_CXCL13_pos` (`5.4%`; `75.6%` stroma/margin, `2.1%` B-aggregate)
   - RCC `CN05_Mye_CXCL9_pos__CD8T_Tex_pos` (`9.8%`; `70.3%` stroma/margin, `0.2%` B-aggregate)
2. **B-cell / TLS-like aggregate niche**: TNBC `CN06_B_other__B_GC` (`8.0%`, `63.4%` in B-agg), MEL `CN12_B_other__B_GC` (`2.2%`, `87.7%` in B-agg).
3. **Angiogenic / Perivascular Tip-EC–Pericyte niche**: TNBC `CN03_Str_Pericyte_SMC__EC_other` (`15.0%`) & `CN05_Str_CAF_matrix__EC_tip_pos` (`9.2%`), MEL `CN11_Str_Pericyte_SMC__EC_tip_pos` (`2.4%`), RCC `CN02_EC_tip_pos__CD8T_Tex_pos` (`20.5%`) & `CN07_Str_Pericyte_SMC__Str_CAF_matrix` (`6.8%`).
4. **TREM2/MARCO Macrophage & myCAF niches**: MEL `CN04_Mye_Mac_MARCO_TREM2__Mye_other` (`6.4%`), plus harmonized `PanCN09` (`Str_CAF_matrix`, `prog_CAF_myCAF Z = +1.182`) and `PanCN10` (`Mye_Mac_MARCO_TREM2`, `prog_CAF_myCAF +0.284`, `prog_CD8_Tex +0.271`).
5. **Immune-excluded Malignant core niches** (`CN01_Malignant` in all three cohorts, negative Z across all immune programs).

**Spatial Null Verification (within-section AND macro-compartment stratified permutations, `B = 100`)**:
Every canonical triad, angiogenic, TLS, and macrophage–myCAF co-localization strongly exceeded BOTH full-section and intra-compartment (`B_aggregate` / `Tumor_core` / `Stroma_margin`) null permutations across all 3 cancers (`p_sec = p_strat = 0.0099` everywhere):
- `CD4T_CXCL13_pos ↔ Mye_CXCL9_pos`: `log2_enr_strat` = `+0.625` (TNBC, `z = 85.1`), `+0.883` (MEL, `z = 74.7`), `+1.326` (RCC, `z = 36.6`).
- `CD4T_CXCL13_pos ↔ CD8T_Tex_pos`: `log2_enr_strat` = `+0.970` (TNBC, `z = 49.8`), `+0.922` (MEL, `z = 33.2`), `+1.192` (RCC, `z = 26.1`).
- `CD8T_Tex_pos ↔ Mye_CXCL9_pos`: `log2_enr_strat` = `+0.414` (TNBC, `z = 41.5`), `+0.825` (MEL, `z = 70.6`), `+0.584` (RCC, `z = 105.0`).
- `EC_tip_pos ↔ Str_Pericyte_SMC`: `log2_enr_strat` = **`+2.190`** (TNBC, `z = 366.5`), **`+2.002`** (MEL, `z = 215.9`), **`+0.596`** (RCC, `z = 244.1`).

---

## 3. Patient-Level Clinical & Regional Associations

### 3.1 TNBC pCR vs RD (`n = 44`: 25 pCR vs 19 RD; Exploratory Replication on L4 v1.4 3-Layer Features)

| CN (`k=10`) | `med_pCR` | `med_RD` | Cliff's δ | `p_perm_unadj` (`q_bh`) | `beta_adj_depth_mal` | `p_perm_adj` (`q_bh_adj`) | Sensitivity (`k10_clr`, `k20`, `k30`, `ring>15µm` `p_adj`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **`CN08_Mye_CXCL9_pos__CD4T_CXCL13_pos`** | **0.0595** | **0.0337** | **+0.293** | 0.0606 (0.485) | **+0.0468** | **0.0390** (0.156) | **`0.0396`, `0.0328`, `0.0410`, `0.0364`** (5/5 scales `p < 0.041`!) |
| **`CN03_Str_Pericyte_SMC__EC_other`** | **0.1384** | **0.1555** | **−0.217** | 0.1600 (0.640) | **−0.0373** | **0.0362** (0.156) | Replicates Dec 9 pilot perivascular RD enrichment |
| `CN06_B_other__B_GC` | 0.0434 | 0.0372 | +0.133 | 0.3425 (0.754) | +0.0244 | 0.3295 (0.659) | Null |
| `CN05_Str_CAF_matrix__EC_tip_pos` | 0.0465 | 0.1205 | −0.229 | 0.4335 (0.754) | −0.0265 | 0.3287 (0.659) | Same RD direction, high variance |

*Epistemic note*: Neither CN clears strict family BH FDR `< 0.05` (`q_bh_adj = 0.156`); both are reported as **exploratory spatial clinical signals** with high cross-scale consistency (`CN08` significant after depth/purity adjustment across all 5 spatial scales including `>15 µm` spillover ring and CLR).

### 3.2 RCC Tumour Core vs Tumour-Normal Interface (7 Paired Naive Patients) & Post-ICB `DI10`

- **5/8 CNs reach BH `q_bh_paired = 0.0296`**: Core-enriched `CN01_Malignant` (`41.4%` vs `8.4%`) and **`CN02_EC_tip_pos__CD8T_Tex_pos`** (`29.5%` vs `10.4%`); Interface-enriched `CN03_Epithelial_nonmalignant__Str_Fib_other`, `CN07_Str_Pericyte_SMC__Str_CAF_matrix`, and `CN08_EC_other__Str_Fib_other`. `CN05_Mye_CXCL9_pos__CD8T_Tex_pos` trends core-enriched (`10.5%` vs `4.9%`, `p = 0.056`, `q = 0.070`).
- **Post-ICB patient `DI10` (separated from naive primary)**: `CN06_Plasma__B_other` jumps `7.9% -> 53.0%` and `CN05_Mye_CXCL9_pos__CD8T_Tex_pos` increases `9.8% -> 15.0%`, while `CN01_Malignant` drops `23.5% -> 4.0%`.

---

## 4. Pan-Cancer Harmonized CNs & Alignment to Atlas31 L4 v1.4 Modules

- **9 of 12 harmonized PanCNs** recur (`>= 1%` cells) across all three cancer types, led by **`PanCN08` (`Str_CAF_inflam__Mye_CXCL9_pos`)**, which simultaneously carries the highest pan-cancer enrichment of all three triad programs (`prog_Mye_CXCL9_IFN +1.002`, `prog_CD8_Tex +0.465`, `prog_CD4_Tph +0.341`).
- **Direct spatial validation of previously filtered-out Atlas31 modules (`cn_to_atlas31_top2_matches.tsv`)**:
  - **Atlas31 `CM11` (B–TCF7/TLS, Priority S)** ↔ `CN12_B_other__B_GC` (MEL, TME cosine **`0.920`**) & `CN06_B_other__B_GC` (TNBC, **`0.727`**)
  - **Atlas31 `CM06` (FOLH1 Tip-EC–Pericyte, Priority S)** ↔ `CN11_Str_Pericyte_SMC__EC_tip_pos` (MEL, **`0.824`**), `CN07_Str_Pericyte_SMC__Str_CAF_matrix` (RCC, **`0.760`**), `CN02_EC_tip_pos__CD8T_Tex_pos` (RCC, **`0.670`**), `CN03_Str_Pericyte_SMC__EC_other` (TNBC, **`0.664`**)
  - **Atlas31 `CM07` (ACKR1 Venous/Vascular, Priority A)** ↔ `CN08_EC_other__Str_Fib_other` (MEL **`0.917`**, RCC **`0.874`**)
  - **Atlas31 `CM08` (SPP1/TREM2 Mac–CAF, Priority A)** ↔ `CN04_Mye_Mac_MARCO_TREM2__Mye_other` (MEL **`0.865`**)

## Snapshots
Desensitized aggregate tables archived under [`runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/`](snapshots/20261227_rerun_trackB_xenium_cn_v1/).
