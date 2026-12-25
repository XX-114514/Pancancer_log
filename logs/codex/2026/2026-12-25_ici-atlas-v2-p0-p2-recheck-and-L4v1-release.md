# 2026-12-25 ICI Atlas v2 Upstream Remediation, Stage-6 Fine Annotation, P0–P2 Recheck, and L4 v1 Release Sync

- **Event window**: 2026-12-17 to 2026-12-25 (`UTC+11` / server `UTC+8`)
- **Authoring agent**: Gemini (Antigravity)
- **`GUARDRAILS` cards consulted**: `GUARDRAILS.md` (`origin/main`), `guardrails/gene-space.md` (`G-33`), `guardrails/annotation.md` (`G-18`/`G-35`/`G-36`/`G-37`), `guardrails/stats.md` (`G-38`), `guardrails/server.md` (`G-20`/`G-22`/`G-39`), plus `decisions/ADR-0009`.

## 1. User Request & Scope
1. Execute full Option A upstream remediation (`20261217_ici_atlas_v2_upstream_remediation_v1`), 5-lineage Stage-6 fine annotation (`20261218_ici_atlas_v2_stage6_fine_annotation_v1`), and spatial layered annotation code (`scripts/spatial_layered_annotation_v1/`).
2. Execute the 8-item prioritized P0–P2 recheck and Atlas31-L4-v1.4-style tiered release (`20261223_ici_atlas_v2_p0_p2_recheck_v1/ici_atlas_v2_L4_v1/`).
3. Audit Codex's independent server review (snapshot taken 2026-12-23 18:19 server time before our post-18:19 fixes finished), incorporate every valid scientific improvement, sync to server (`agent_board` + scripts), and push sanitized artifacts cleanly to public GitHub (`origin/main`) via a fresh `origin/main` worktree (`G-30`).

## 2. Key Observed Facts & Verified Outcomes
- **Upstream & Stage-6** ([20261217](../../../runs/20261217_ici_atlas_v2_upstream_remediation_v1.md), [20261218](../../../runs/20261218_ici_atlas_v2_stage6_fine_annotation_v1.md)): `4,757,021` admitted cells across 16 ICI cohorts; unified `pct_mt_13`, Scrublet doublet rate `0.315% -> 1.899%` (`104,720`), DecontX run on 1,235 physical libraries (`0` failed; QC/contamination scoring layer, raw UMI counts retained unchanged), leak-free HVG (`0/74` marker overlap), converged label-free scVI (`150` backbone + `40` query epochs), and 5-lineage Stage-6 curation.
- **P0–P2 Recheck & L4 v1 Release** ([20261223](../../../runs/20261223_ici_atlas_v2_p0_p2_recheck_L4_v1.md)):
  - **P0-1 (`71`/`71b`)**: `873` units / `400` patients `0-miss` aligned; `GSE236581` `I/II/III/IV` verified from GEO as `Pre/On/On/Post` (+22 paired CRC); `GSE246613` corrected to `pathological` (`pCR`); `72` non-ICI/special tumour patients quarantined (`G-38`); TNBC `GSE169246` vs `GSE266919` confirmed `0` active duplicate patients (`max_jaccard=0.0001`).
  - **P0-2 (`72` + in-lineage shard audit)**: `panel_v2_gene_masks.npz` exported; in-lineage shard zero-fill audit (`inventories/analysis/2026-12-23/p0_p2_recheck_v1/p0_2_masks/in_lineage_shard_zerofill_marker_audit.tsv`) proves max unmeasured fraction across all `136` main-analysis clusters × own-lineage canonical markers is `0.025%` (`2/7,878`, T/NK `0.000%`); all `>=0.5%` entries lie inside `Q` contamination clusters.
  - **P0-3 (`72`/`76`)**: Root-caused legacy `649`-cell exclusion miss to float-string `'1.0'` encoding in `v1_residual_doublet`/`v1_annotation_exclude` (confirmed `0` misses in `v1_ambient_high_loss`, `v1_ex_vivo`, `fail_ambient_high_contam`, `doublet_call_v3`); all `649` cells isolated to `Doublet_Q_Q_residual_doublet` (`Q`). `G-35` leakage quantified across all 6 Stage-6 models (`41–65` genes/model).
  - **P1-1 (`73`)**: Clean Stage-6 `scIB` (`n=74,131`): `Harmony_library` Total `0.730` (L1 source), `0.678` (L2 source), `0.722` (L1 library); `scVI_backbone_v3` #1 Batch (`0.619`/`0.636`/`0.621`).
  - **P1-2 (`72`)**: Myeloid (`40/50` main, `91.52%`) with `G-37` neutral `Myeloid_CD1Cprog_CLEC10A`/`LAMP3` in `state_node` only; B/Plasma (`34/41` main, `84.73%`, IgA CRC-dominant clusters flagged `G-18`).
  - **P1-3 (`74a`/`74b`)**: Rebuilt `3,079,360` clean T/NK identity layer on `1,534` `G-35`/state-decoupled features (`120`-ep GPU scVI); `Harmony r=2.0` recall jumped `0.463 -> 0.7598`, independent subsample `S2` recall `0.8438`, `CD8_ab` `96.42%` / `CD4_conv` `82.17%` / `CD4_Treg` `93.83%`, `16`-source LOSO min `r >= 0.9917`, plus `10` orthogonal `G-33` continuous state programs.
  - **P1-4 (`75`/`72`)**: `295,671` epithelial cells called via `infercnvpy` + `60` `normal_adjacent` controls (`epi_cnv_strict_ge2` reduces CRC normal FP `4.5x` from `12.31%` to `2.76%`; `GSE206325` HCC liver ref flagged `cnv_liver_ref_caveat=1`); stromal/endothelial `G-18` enforced (`28`/`19` non-Q single-source clusters in `sensitivity_nonQ=1`).
  - **Codex 12-23 review refinements applied in job `30239`**: Neutralized CNV-negative epithelial naming (`Epithelial_cnv_negative` / `Epithelial_cnv_high_malignant_like` to avoid calling diploid MSI-H/dMMR CRC tumours nonmalignant); enforced uniform `Harmony >= 0.70` Grade A threshold across all lineages (downgrading `TNK_MAIT_c29` and `TNK_NK_CD56bright_c19` to Grade B; Grade counts `A: 80, B: 104, C: 13, Q: 37`); added `n_Stromal_main`/`n_Endo_main` alongside `nonQ` counts in unit admission table; documented DecontX as QC/contamination scoring rather than matrix replacement.

## 3. Verification
- **Server & Local Release Self-Check (`verify.py` + `SHA256SUMS`)**:
  `ICI Atlas v2 L4 v1 OK: 234 clusters, 136 eligible (4,299,652 cells), 37/24/136 nodes`
- **Privacy & Repo Check**: Zero absolute server paths, hostnames, usernames, credentials, patient rows, or oversized/disallowed files across all 83 added files; zero broken relative links in added Markdown files.

## 4. Next Steps
1. Paired pre-to-on/post ICI trajectory analysis (`114` strict both-phase `gate_tnk_ready` true-ICI patients across 9 cohorts, with chemo-only negative controls).
2. Endpoint-stratified response analysis (`142` pathological vs `125` imaging/clinical true-ICI patients, continuous programs primary, leave-`GSE266919`-out sensitivity).
3. Whole-tissue backbone CoVarNet/DIALOGUE niche modeling (`211/192/161` true-ICI 4/5/6-view units; `249/225/188` incl. baseline backbone) separating `l4_main_analysis=1` from `sensitivity_nonQ=1`.
