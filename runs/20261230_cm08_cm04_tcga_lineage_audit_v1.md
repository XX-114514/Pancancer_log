# Run Record: Atlas31 CM08 & CM04 TCGA Lineage Decomposition, Confounding Audit, and Joint/Synergy Analysis (`20261230_cm08_cm04_tcga_lineage_audit_v1`)

- **Run ID**: `20261230_cm08_cm04_tcga_lineage_audit_v1`
- **Status**: COMPLETE (Exploratory / post-hoc diagnostic audit; v2 exact-orthogonality score permutation verified against exact PHReg refit permutation)
- **Event / Evidence Time**: 2026-12-30 08:13–10:15 UTC (2026-12-30 16:13–18:15 UTC+8)
- **Guardrails Read**: `GUARDRAILS.md` (remote `origin/main`), `guardrails/stats.md`, `guardrails/modules.md`, `guardrails/server.md`
- **Run Root**: `${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261230_cm08_cm04_tcga_lineage_audit_v1/`
- **Snapshot Tables**: `runs/snapshots/20261230_cm08_cm04_tcga_lineage_audit_v1/` (aggregate statistics only; zero patient rows per G-30)

## 1. Question & Scope

Following the Atlas31 exploratory publication ([MANUSCRIPT.md](../MANUSCRIPT.md) §2–3; [c3_tcga_pancancer_survival_all13.tsv](snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_tcga_pancancer_survival_all13.tsv)), test whether the pan-cancer TCGA prognostic associations of **CM08** (2026-12 Atlas31 L4 v1.4 cluster-level module, SPP1/TREM2 macrophage–fibroblast–DC) and **CM04** (SELE endothelial–myeloid–stromal) are driven by:

1. A single lineage inside each 30-gene bulk signature (lineage-split univariate & joint Cox models + single-gene purity/survival audit);
2. Unadjusted confounding by DNA-based tumor purity, DNA-methylation leukocyte fraction, general stromal/fibroblast abundance, endothelial abundance, pan-myeloid abundance, clinical stage, or tumor hypoxia/proliferation;
3. Shared collinearity between CM08 and CM04 (joint `CM08 + CM04` model) and whether lineage co-existence shows super-additive synergy (`Lineage_A × Lineage_B`).

## 2. Inputs, Environment & Method

- **Environment**: Conda `scanpy` Python (`statsmodels`, `scipy`, `pandas`, `numpy`), single-threaded BLAS (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, per G-20).
- **Inputs**:
  - Bulk signatures: `${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261227_rerun_trackC_atlas31_liana_bulk_v1/c3_atlas31_13cm_bulk_signatures.tsv`
  - TCGA expression: `${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/bulk_cohorts_20260904/tcga/tcga_RSEM_gene_tpm.gz` mapped via biotype-resolved table `TCGA_gene_mapping_biotype_resolved.tsv.gz` + `gencode.v23.annotation.gene.probemap`, filtered to primary solid tumors (`-01`, unique 12-char patient ID, `n = 9,164` matched with survival).
  - Survival & Stage: Liu et al. 2018 `TCGA_survival_S1.tsv` (`OS`, `PFI`, `DSS`, `age`, `ajcc_pathologic_tumor_stage` with fallback to `clinical_stage`, `Redaction` flag).
  - Independent DNA covariates: `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` filtered by `sample_quality.tsv` (`Genome_Wide_SNP_6`, `Do_not_use == False`, `call status == called`; `n = 8,284` matched) and DNA-methylation `leukocyte_fraction.tsv` (`n = 8,946` matched).
- **Non-overlapping Canonical Control Panels** (asserted zero gene overlap with CM08/CM04):
  - `PAN_IMMUNE_8` (exact Track C): `PTPRC, CD3D, CD3E, CD8A, CD68, MS4A1, NKG7, CST7`
  - `PAN_IMMUNE_5`: `PTPRC, CD3D, CD8A, C1QA, MS4A1`
  - `STROMA_PAN` (15): `DCN, LUM, COL1A1, COL1A2, COL3A1, FAP, PDGFRB, PDGFRA, ACTA2, THY1, SPARC, BGN, POSTN, FN1, VIM`
  - `EC_CORE2`: `PECAM1, VWF`; `EC_PAN` (10): `PECAM1, VWF, CDH5, KDR, ENG, CLDN5, PLVAP, ERG, TIE1, EMCN`
  - `MYELOID_PAN` (11): `CD68, CSF1R, C1QA, C1QB, C1QC, CD163, MRC1, ITGAM, TYROBP, FCER1G, AIF1`
  - `HYPOXIA_CORE` (10): `VEGFA, SLC2A1, LDHA, PGK1, ENO1, ADM, CA9, NDRG1, P4HA1, ALDOA`
  - `PROLIF_CORE` (8): `MKI67, TOP2A, CDK1, CCNB1, UBE2C, BUB1, AURKA, BIRC5`
  - `EPITHELIAL_CORE` (5): `EPCAM, KRT8, KRT18, KRT19, CDH1`
- **Statistical Inference (G-10 Primary)**:
  - Cancer-stratified Cox PH (`ties="efron"`, requiring `n >= 30` and `events >= 10` per cancer; OS: 8,518 pts / 2,631 events / 27 cancers; PFI: 9,051 / 3,006 / 32; DSS: 7,127 / 1,752 / 24).
  - Primary p-value: within-cancer Freedman–Lane conditional residual Breslow Martingale-score permutation (`B = 5,000`, floor `p_perm = 0.0002`).
  - **v1 → v2 Failure & Fix (retained per AGENTS.md §8)**: v1 residualized the target predictor on covariates `Z` separately *within* each cancer stratum. Because stratified Cox fits one global `beta_Z` (`Z^T r_M = 0` globally, not within each stratum), per-stratum Z-residualization broke score orthogonality (`dot(x_perp, r_M) != dot(x_raw, r_M)`). v2 (`audit_cm08_cm04_tcga_v2_exact_perm.py`) centers `x` and `Z` within each stratum and projects `x_c` orthogonal to `Z_c` globally, asserting `|dot(x_perp, r_M) - dot(x_raw, r_M)| < 1e-5` on every model. Six benchmark tests validated v2 `p_perm_score` tightly against `B = 200` exact `PHReg` refit permutations (`v2_04_score_vs_refit_validation.tsv`).

## 3. Observed Facts

### 3.0 Baseline Reproduction & Actual Signature Lineage Structure

- Baseline Track C HRs reproduced within `<= 0.0016` across all 3 endpoints (`00_reproducibility_check.tsv`); excluding Liu 2018 `Redacted` rows (`n = 42` in OS) leaves HRs unchanged (`CM08 1.171`, `CM04 1.105`).
- Actual gene coverage & lineage counts in `c3_atlas31_13cm_bulk_signatures.tsv`:
  - **CM08 (29/30 covered; `TMIGD3` missing)** contains **3** equal lineage arms: `CM08_MonoMac` (9/10), `CM08_FibMural` (10/10), and `CM08_DC` (10/10).
  - **CM04 (30/30 covered)** contains **6** equal lineage arms (5 genes each): `CM04_EC`, `CM04_MonoMac`, `CM04_Gran`, `CM04_DC`, `CM04_FibMural`, `CM04_CD4T`.

### 3.1 Step 1 — Lineage-Split Subscores (`v2_01_step1_lineage_exact.tsv`, `00_gene_audit_and_purity_corr.tsv`)

- **CM08 is dual-lineage (`FibMural` dominant + `MonoMac` independent), while `DC` is neutral/protective**:
  - Univariate OS / PFI / DSS: `CM08_FibMural` HR `1.212 / 1.166 / 1.268` (`p_perm = 0.0002`); `CM08_MonoMac` HR `1.129 / 1.112 / 1.158` (`p_perm = 0.0002`); `CM08_DC` HR `1.029 / 1.011 / 1.034` (`p_perm = 0.157 / 0.570 / 0.168`, null).
  - Exact 3-way joint (`MonoMac + FibMural + DC`):
    - `CM08_FibMural`: OS `1.204`, PFI `1.164`, DSS `1.258` (all `p_perm = 0.0002`).
    - `CM08_MonoMac`: OS `1.088` (`p_perm = 0.0006`), PFI `1.090` (`0.0002`), DSS `1.109` (`0.0006`).
    - `CM08_DC`: turns protective — OS `0.938` (`0.0044`), PFI `0.927` (`0.0004`), DSS `0.923` (`0.0006`).
  - Lumping `MonoMac + DC` into `CM08_Myeloid` masks the `MonoMac` effect (`CM08_Myeloid + FibMural`: `CM08_Myeloid` OS `1.016, p_perm = 0.485`) because protective DC markers (`CD207` OS HR `0.928`) cancel adverse `MonoMac` genes (`SPP1 1.174`, `RAB42 1.131`, `MMP9 1.096`).
- **CM04 is a weak, opposing-sign 6-lineage mixture**:
  - In the 6-way joint OS model, `CM04_FibMural` (`1.077, p_perm = 0.0018`), `CM04_MonoMac` (`1.076, 0.0030`), `CM04_EC` (`1.061, 0.016`), and `CM04_Gran` (`1.058, 0.024`) are modestly adverse while `CM04_DC` (`0.926, 0.0016`) and `CM04_CD4T` (`0.954, 0.045`) are protective.
  - Inside `CM04_EC`, the purest endothelial marker `APLNR` (`r_EC_PAN = 0.738`) is null (OS HR `1.018, p_perm = 0.380`); the adverse HR comes from stroma-coupled `ADAMTS7` (`1.114, r_STROMA = 0.616`) and hypoxia-coupled `APLN` (`1.085, r_HYPOXIA = 0.439`).

### 3.2 Step 2 — Purity, General Lineage Abundance, Stage & Hypoxia/Proliferation (`v2_02_step2_confound_exact.tsv`)

| Target | Model | OS HR (`p_perm`) | PFI HR (`p_perm`) | DSS HR (`p_perm`) |
|---|---|---:|---:|---:|
| `CM08_FULL` | Unadjusted (`M0`) | 1.169 (0.0002) | 1.132 (0.0002) | 1.211 (0.0002) |
| `CM08_FULL` | `+ STROMA_PAN` (`M2a`) | 1.087 (0.0030) | 1.072 (0.0082) | 1.111 (0.0022) |
| `CM08_FULL` | `+ MYELOID_PAN` (`M2d`) | 1.254 (0.0002) | 1.212 (0.0002) | 1.331 (0.0002) |
| `CM08_FULL` | `+ Purity + LF + Stroma + EC + Myeloid + PanImm + Age` (`M2h`) | 1.170 (0.0002) | 1.143 (0.0002) | 1.209 (0.0002) |
| `CM08_FULL` | `M2h + Stage (I-IV)` (`M3`) | 1.136 (0.0032) | 1.143 (0.0004) | 1.162 (0.0038) |
| `CM08_FULL` | `M2h + HYPOXIA + PROLIF` (`M4c`) | 1.064 (0.1106) | 1.044 (0.2124) | 1.071 (0.1494) |
| `CM08_MonoMac` | `M2h` (Purity + All Lineages + Age) | **1.210 (0.0002)** | **1.172 (0.0002)** | **1.269 (0.0002)** |
| `CM08_MonoMac` | `M3` (`+ Stage`) | **1.156 (0.0004)** | **1.151 (0.0006)** | **1.207 (0.0004)** |
| `CM08_MonoMac` | `M4c` (`M2h + HYPOXIA + PROLIF`) | **1.120 (0.0024)** | **1.081 (0.0192)** | **1.139 (0.0072)** |
| `CM08_FibMural` | `M2h` (Purity + All Lineages + Age) | 1.111 (0.0038) | 1.101 (0.0038) | 1.171 (0.0006) |
| `CM08_FibMural` | `M3` (`+ Stage`) | 1.075 (0.0824) | 1.105 (0.0120) | 1.135 (0.0188) |
| `CM08_FibMural` | `M4c` (`M2h + HYPOXIA + PROLIF`) | 1.013 (0.7351) | 1.011 (0.7461) | 1.044 (0.3495) |
| `CM04_FULL` | Unadjusted (`M0`) | 1.105 (0.0002) | 1.072 (0.0006) | 1.129 (0.0002) |
| `CM04_FULL` | `+ STROMA_PAN` (`M2a`) | **1.012 (0.6213)** | **0.996 (0.8544)** | **1.016 (0.6215)** |
| `CM04_FULL` | `M2h` (Purity + All Lineages + Age) | 1.058 (0.0572) | 1.055 (0.0474) | 1.079 (0.0412) |
| `CM04_FULL` | `M4a` (`M2h + HYPOXIA`) | 0.956 (0.1932) | 0.968 (0.3111) | 0.963 (0.3603) |

### 3.3 Step 3 — Joint `CM08 + CM04` & Robust Lineage Interactions (`v2_03_step3_joint_and_interactions_exact.tsv`, `03b_per_cancer_joint_cm08_cm04.tsv`)

- **Joint `CM08 + CM04`** (`r = 0.681` pooled within-cancer; per-cancer median `r = 0.688`):
  - **CM04 loses all significance across every specification and endpoint**:
    - Unadjusted: OS CM08 `1.170` (`p_perm = 0.0002`) vs CM04 **`0.999` (`p_perm = 0.977`)**; PFI CM08 `1.150` (`0.0002`) vs CM04 **`0.976` (`0.359`)**; DSS CM08 `1.215` (`0.0002`) vs CM04 **`0.995` (`0.879`)**.
    - Full Purity + Lineages (`M2h`): OS CM08 `1.167` (`0.0004`) vs CM04 `1.006` (`0.863`); PFI CM08 `1.139` (`0.0004`) vs CM04 `1.007` (`0.820`); DSS CM08 `1.202` (`0.0006`) vs CM04 `1.011` (`0.787`).
    - Full + Stage (`M3`): OS CM08 `1.107` (`0.0212`) vs CM04 `1.050` (`0.181`); PFI CM08 `1.130` (`0.0044`) vs CM04 `1.021` (`0.544`); DSS CM08 `1.123` (`0.0432`) vs CM04 `1.066` (`0.167`).
  - Per-cancer joint models: CM08 HR > 1 in `20/27` OS (`8` nominal `p < 0.05`), `22/32` PFI (`6`), `19/24` DSS (`6`); CM04 HR > 1 in `12/27` OS (`0`), `15/32` PFI (`1`), `11/24` DSS (`0`).
- **Co-existence Interaction (`Lineage_A × Lineage_B`)**:
  - Raw product terms had heavy tails (`max = 90.4`), so primary inference used within-cancer Rank-INT (`A_INT × B_INT`) with quadratic curvature controls (`+ A^2 + B^2`) and 2×2 median splits.
  - **`CM08_MonoMac × CM08_FibMural` shows consistent super-additive positive interaction across all 3 endpoints**:
    - Rank-INT + quadratic control (`A + B + A^2 + B^2 + A×B`): OS HR_int `1.067` (`p_perm = 0.0044`), PFI `1.045` (`0.0318`), DSS `1.068` (`0.0202`).
    - After full adjustment (`+ Purity + LF + Stroma + EC + Myeloid + PanImm + Age + Hypoxia + Prolif + A^2 + B^2`): OS HR_int **`1.079` (`p_perm = 0.0028`)**, PFI **`1.060` (`0.0126`)**, DSS **`1.068` (`0.0440`)**.
    - 2×2 Median split vs Low/Low (unadjusted):
      - OS: `MonoMac_Hi only = 1.041`, `FibMural_Hi only = 1.148`, `Both_Hi = 1.451`; interaction HR = `1.204` (`p_perm = 0.0224`; adjusted `1.143`, `p_perm = 0.143`).
      - PFI: `MonoMac_Hi only = 1.034`, `FibMural_Hi only = 1.088`, `Both_Hi = 1.319`; interaction HR = `1.178` (`p_perm = 0.0284`; adjusted `1.177`, `p_perm = 0.0536`).
      - DSS: `MonoMac_Hi only = 1.066`, `FibMural_Hi only = 1.195`, `Both_Hi = 1.555`; interaction HR = `1.229` (`p_perm = 0.0430`; adjusted `1.140`, `p_perm = 0.251`).
  - **No positive synergy for CM04 or CM08×CM04**: `CM04_EC × CM04_Myeloid` and `CM04_EC × CM04_FibMural` are null or weakly sub-additive (`HR_int < 1.0`) under quadratic control; `CM08 × CM04` is null (`OS HR_int = 1.003, p_perm = 0.936`).

## 4. Scope & Boundaries

- Exploratory post-hoc diagnostic on TCGA bulk RNA-seq; cannot prove physical cell–cell interaction in tissue or causal prognosis without independent stage-matched external cohorts and matched random-signature controls.
- `CM08_FibMural` gene `RAC3` (`r_purity = +0.177, r_prolif = +0.258`) and `CM08_DC` genes `PLEK2`/`CLDN1` (`r_epithelial > 0.23`) exhibit bulk malignant-expression overlap; bulk lineage subscores remain proxies, not pure single-cell compartment counts.
