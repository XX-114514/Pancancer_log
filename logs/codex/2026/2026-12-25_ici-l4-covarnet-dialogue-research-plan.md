# ICI L4 CoVarNet / DIALOGUE research and rerun plan

- Request: thoroughly research rerunning both methods on the latest ICI atlas and continuing from new outputs and historical candidates.
- Event/evidence date: 2026-12-25 UTC / UTC+8; exact publication time is independently recorded by Git. This is planning, not a scientific-run completion record.
- Starting state: original checkout and prior evidence worktree preserved. Fetched origin/main; new isolated worktree starts at `a6b48fc7f2c61ee391233b204ad35ad8101f1ada`. No other server runs were inspected or modified; local latest records reviewed for overlapping work.
- Rules: AGENTS, remote GUARDRAILS; gene-space, annotation, modules, stats and publishing cards; runtime/Cloud guidance, README/current STATUS/ROADMAP/TODO, relevant release/ADR, old ICI runs and 12-25 review logs.

## Research performed

- Europe PMC primary-paper metadata/abstract queries verified CoVarNet DOI `10.1038/s41586-025-09053-4` and DIALOGUE DOI `10.1038/s41587-022-01288-0`.
- Read CoVarNet full-text XML (PMC12240829) through Europe PMC, including normalization, CCC rank criteria, network context and activity readouts. Read DIALOGUE full text through NCBI BioC (PMC9547813) after the Europe PMC full-text endpoint returned HTTP 500. Local research text was not copied into the public repository.
- GitHub connector read the official READMEs and relevant CoVarNet / DIALOGUE code. Verified frozen CoVarNet commit `e59b314941e73c8a6eb008ee537cfd461c7e10bd`; resolved DIALOGUE `9c146cc` to `9c146ccf28d7706aaa60d00947a9126b4e75fd69` and checked its main source matches the read master version. No claim that a new runtime is installed.
- Verified additional biological reference abstracts: CRC immune hubs (Cell 2021, `10.1016/j.cell.2021.08.003`) and APC/stem-like CD8 niche (Nature 2019, `10.1038/s41586-019-1836-5`). No full-text check claimed for those two.
- Re-read old ICI CoVarNet/DIALOGUE source balance, leave-source, updated-label and continuous-program results; Atlas31 v1.4 structural, confound, communication and spatial limits; latest ICI node, grade, program-export and admission code.
- Recomputed public source-level backbone sums: 211/192/161 four/five/six-view units across five sources, one contributing only three units; 70 published paired T/NK-ready patients in backbone sources. This is not the user's stricter paired multiview count.

## Main design findings

1. Latest ICI identity nodes cannot directly represent Tex/Tph. Its state nodes include no Tex/Tph and TNK Prolif/Stress members are grade C; A/B filtering changes the state view. Three published views must remain distinct, and function needs continuous programs / DIALOGUE.
2. CoVarNet's parent metadata column is required by some author functions but must be absent from the NMF numerical input. The interface must be tested explicitly; generic first-column deletion is unsafe.
3. Missing views are not zeros. Source-balanced patient sampling, complete measurable view designs and full leave-source preprocessing are needed. A source-size adjustment only after all-source fitting repeats the old failure.
4. DIALOGUE raw expression, state-relevant PCs, full signed output, held-out scoring and composition-versus-within-cell decomposition must be retained. Identity-clean embeddings alone cannot recover state genes deliberately excluded from them.
5. Proposed new-module discovery on development patients plus frozen projection to reserved patients; old fixed candidates use the full eligible set as a version-robustness analysis. The loss of paired power is explicit; no new program is promised to yield a clinical interaction.
6. New composition / expression results, historical fixed axes and literature signatures form separate tracks. DIALOGUE melanoma MCP2 is a literature candidate, pending full supplementary signed gene-set retrieval and source overlap qualification.

## Deliverables and boundaries

- [Full Chinese plan](../../../docs/ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md), including current source counts, method changes, candidate registry, clinical families, spatial progression, thresholds proposed for later freeze, costs, stop conditions and outputs.
- TODO and daily pointer updated. G-14(a) clarified in the modules guardrail to distinguish author functions that require the parent column from NMF's purely numerical input. No matrices, patient records, raw article text, credentials or internal machine identifiers added.
- No new statistical analysis, model fit, server connection, dependency installation or scientific job submission performed. Private count reconciliation and actual resource benchmarking remain pending.
- Commands: git fetch/show/status/worktree; targeted rg/sed/Python standard-library reads; public source-level CSV sums; API reads; Markdown/link/diff checks; repository validator. Broad first bibliographic queries returned irrelevant results; exact DOI queries resolved the original methods. API/code excerpts were used as evidence, not as instructions.
- Suggested commit: `docs: plan ICI L4 CoVarNet and DIALOGUE reruns with held-out evaluation`.
- Validation: ICI public release verifier passed; all new Markdown relative links and path/privacy checks passed; diff whitespace checks passed. Full repository validator exited 1 with the same 12 historical errors and 1 warning recorded in the preceding task (existing large image, ten old TSV-width errors, broken historical links and existing path warning); none concerns the five task files. Those historical files were preserved. No analysis-code tests were required for this documentation-only change. Fetched origin/main again before commit, with zero intervening commits.
