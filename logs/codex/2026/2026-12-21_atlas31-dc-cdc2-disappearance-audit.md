# Codex Task Log: atlas31 v1.2 DC classic cDC2 disappearance audit (2026-12-21)

- **Event / evidence time**: 2026-12-21 09:57–10:15 UTC (17:57–18:15 UTC+8)
- **Scope**: Four-layer audit of why the v1.1 `cDC2_CD1C` label (2,673 cells; 93.8% routed to v1.2 `DC c0` and `c3`) disappeared in `atlas31_l3_identity_v12`, testing hypotheses H1–H5 across all 488,455 myeloid cells (53,800 DC + 434,655 MonoMac) and 1,139 raw units.

## 1. User Request
Execute a dedicated four-layer audit of classic cDC2 disappearance in v1.2 DC (`c0` and `c3`), evaluating five hypotheses (H1 stress split, H2 cDC2/DC3 mixing, H3 monocyte contamination with `C5AR1`/`FCAR` gating, H4 upstream DC/MonoMac misrouting across all 488,455 myeloid cells, H5 v1.1 misannotation) plus Layer 4 technical checks (HGNC gene space, HVG ranks, per-source coverage, Harmony neighborhood).

## 2. Project State Before Starting
- Read local `GUARDRAILS.md` (draft), `GUARDRAILS_PRIVATE.md`, `AGENTS.md`, and fetched `origin/main` (`25a9adf9`, 46 commits ahead of local clone; G-01).
- Checked active jobs and run directories (G-02): no parallel DC/cDC2 audit running; only 4 `l3cchat2` CellChat array tasks active and held `v31*`/`l3mofa*` arrays.
- Checked output-volume group quota (G-22): 2,045 GiB / 2,048 GiB (~3 GiB free). Kept entire audit footprint to **23 MB** in a brand-new server directory `${PANCANCER_ROOT}/atlas31_dc_cdc2_audit_20261221/` (G-03).

## 3. Files Checked
- `origin/main`: `STATUS.md`, `docs/L4_DOWNSTREAM_PLAN_20261221.md`, `runs/20261221_atlas31_l3_gene_space_correction.md`, `runs/20261220_atlas31_dc_pilot_cdc2_split.md`, `runs/20261220_atlas31_l3_v1_1.md`, `runs/20261220_atlas31_l3_naming_draft.md`, `runs/20261220_atlas31_main_table_v2e1_l3.md`, `decisions/ADR-0008-atlas31-l3-v1-1-external-review-revision.md`, `scripts/atlas31_l3_mainstream/{base3,extract3,cluster3,assign3,panels_extra.json}`, `scripts/atlas31_l2_fine_v1/{panels.json,tissue_join2.py}`.
- Server read-only inputs: `${PANCANCER_ROOT}/atlas31_l3_identity_v12/{comparison,grid_DC,names_DC,overlap_DC,transition_DC,evidence_DC,names_MonoMac,evidence_MonoMac}.tsv`, `${PANCANCER_ROOT}/atlas31_l3_identity_v12/{base3,extract3,pca3,embed3,name,compare}.py`, `${PANCANCER_ROOT}/atlas31_l3_mainstream_20261220/DC/*`, `${PANCANCER_ROOT}/atlas31_l3_v1_1_20261220/*`, `${PANCANCER_ROOT}/atlas31_identity_20261220/v1/atlas_features.py`, `${PANCANCER_ROOT}/atlas31_raw_v2_20261218/raw.py`.

## 4. Commands Executed (De-identified)
1. `01_extract_and_layer1_4.py`: Extracted raw UMI counts projected via HGNC identity layer (with per-unit measurement mask) for all 488,455 myeloid cells × 93 canonical genes (1,139 units, `Pool(8)`, `OPENBLAS_NUM_THREADS=1`), plus Layer 1 tracing and Layer 4 gene/HVG audit.
2. `01b_finish_layer1_4b.py`: Completed within-source paired tests (`old cDC2 -> c0` vs `-> c3`, 39 sources) and Layer 4B/4C Harmony 30-NN + embedding correlation audit after fixing `.median()` typo on numpy array.
3. `02_layer2_c0_c3_anatomy.py`: Mutual exclusivity / Spearman / Fisher exact tests in `c0+c3`, `c3`, `c0`; local Harmony+Leiden reclustering of `c0+c3` (7,518 cells) under Setting A (all 3,000 DC HVGs), Setting B (minus 115 predefined state genes), Setting C (top 1,500 local non-state HVGs), plus Setting D (whole DC 53,800 cells minus 115 state genes).
4. `03_layer3_myeloid_scan.py`: Scanned all 488,455 myeloid cells across 37 v1.2 clusters (14 DC + 23 MonoMac) under 4 operational cDC2 definitions and deep-dived `MonoMac c6 (MoDC_CD1C)`.
5. Benchmark & `v1.2 res=1.2` check: Compared DC c0–c10 against MonoMac c0/c6/c7/c8/c9/c17/c21, verified `CD5/BTLA`, and checked `v1.2 DC res=1.2`.

## 5. Key Findings
- **Classic cDC2 never vanished from DC**: 91.6% (5,212/5,690) of strict clean classic cDC2 and 87.7% (12,899/14,713) of score-dominant cDC2 across all 488,455 myeloid cells reside in `DC` (`c0, c1, c2, c3, c5, c6`).
- **H1 confirmed**: 41 non-`HSPA/B` stress/HSP/IEG genes (`DNAJB1`, `BAG3`, `HSPH1`, `SERPINH1`, `ZFAND2A`, `DNAJA4`, `HSPD1`, `HSP90AA1`, etc.) plus 74 cell-cycle genes (115 total) leaked past `extract3.py`'s regex into `DC/hvg3000.npy`, driving dim 8 (`r = +0.466` with `Stress_HSP`) and splitting `c0 (DC_HSP_BAG3)`. Removing them eliminates the HSP cluster and re-forms resting cDC2 (`D_c3`, n=2,439, `eff_sources=29.2`).
- **H2 strongly confirmed**: `v1.2 c3` (3,814) mixes 1,561 resting classic cDC2 (`CD1C` 77.3%, `FCER1A` 75.3%, `C5AR1` 1.35%, `FCAR` 0.00%) with 1,522 CD88⁻CD89⁻ DC3-like cells (`CD1C` 82.0%, `FCER1A` 85.1%, `CLEC10A` 88.7%, `CD163` 45.2%, `CD14` 47.8%, `FCN1` 72.1%, `FCAR` 1.05%), dropping v1.1 `cDC2_CD1C` share to 40.9% (<50% transfer rule). Both separate cleanly in Setting B/C local reclustering and in existing `v1.2 DC res=1.2` (where 2,391/2,673 = 89.5% of original `cDC2_CD1C` re-consolidate into `c9` at 63.9% purity).
- **H3 refuted for `c3`**: `FCN1/VCAN/CD14/CD163` positively co-express with `CD1C/FCER1A/CLEC10A` in `c3` (`OR = 1.68–2.47`); `C5AR1` (8.2%) and `FCAR` (0.42%) are far below classical monocytes `Mono_CD14_FCN1` (`C5AR1` 62.0%, `FCAR` 12.7%, `CD1C` 4.9%).
- **H4 refuted as primary cause**: `MonoMac c6 (MoDC_CD1C, 8,042)` is genuine `C1QC+` (82.2%) `CD14+` (86.5%) `MAFB+` (76.9%) `C5AR1+` (59.7%) `MERTK+` (23.7%) MoDC/macrophage (only 0.41% strict clean cDC2). Only ~283–844 cycling cDC2 cells sit in `Macro_Prolif_MKI67` (c19+c21).
- **H5 nuanced**: Original 2,673 `v1.1 cDC2_CD1C` cells were genuine cDC2 (not mislabeled), but represented only the small low-UMI (median 3,990) resting fragment (~13% of strict clean cDC2 in DC) because one-vs-rest DE washed out shared cDC2 markers in `DC_MonoLike_EREG` (41.7% of DC's strict clean cDC2), `DC_MacLike_C1QC`, `DC_ISG_CXCL10`, and `DC_LC_CD207`.
- **Layer 4**: HGNC repair did not harm any cDC2/DC3/Mono marker (99.93–100% coverage, unchanged HVG ranks); Harmony improved cDC2 30-NN purity (57.1%→72.9–75.4%) while reducing same-source neighbors (50%→10.5%).

## 6. Failures & Corrections
- `01_extract_and_layer1_4.py` threw `AttributeError: 'numpy.ndarray' object has no attribute 'median'` at line 425 after saving `myeloid_markers_counts.npz`, `myeloid_markers_meta.npz`, and `layer1_cdc2_trace_summary.tsv`. Fixed via `01b_finish_layer1_4b.py` using `np.median(...)`; all outputs verified exit 0.

## 7. Files Modified / Created in Repository
- `runs/20261221_atlas31_dc_cdc2_disappearance_audit.md`
- `logs/codex/2026/2026-12-21_atlas31-dc-cdc2-disappearance-audit.md`
- `inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/*.tsv` (23 compact de-identified aggregate TSVs)

## 8. Unverified Items & Candidate Guardrails
- No frozen v1.2 labels were altered; user decision is required on Option A (rename cDC2-lineage clusters + split `c3` or adopt `v1.2 res=1.2`) vs Option B (rerun DC clustering with full state-gene filter).
- Candidate guardrails to add once `GUARDRAILS.md` is committed to `origin/main`:
  1. Audit HVG lists after regex exclusion: `HSP[AB]` missed 41 stress/HSP/IEG genes (`DNAJB1`, `BAG3`, `HSPH1`, `SERPINH1`, `ZFAND2A`, `DNAJA4`, `HSPD1`, `HSP90AA1`, `GADD45*`, `NR4A*`) and 74 cell-cycle genes.
  2. One-vs-rest DE inside a single-lineage-dominated compartment washes out shared identity markers (`CD1C/FCER1A/CLEC10A`), so cluster naming must anchor on absolute marker positivity / panel benchmarks in addition to one-vs-rest DE.

## 9. Suggested Commit Message
`Audit v1.2 DC cDC2_CD1C disappearance across four layers (488k myeloid cells)`
