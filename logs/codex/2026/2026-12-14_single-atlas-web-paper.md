# Single-atlas bilingual web paper

Event and evidence review 2026-12-14 09:19 UTC / 17:19 UTC+8. Start time unknown.
The request was to replace the two landing pages with the revised paper. Base main
4f6593cb3382f8b64749439eafc87dfaa8b916bf still linked earlier PDFs.
Plan and execution: git fetch, fast-forward, compare the integrated manuscripts,
supplements, docs/INTEGRATED_DRAFT_PARAMETERISATION_EDITS_20261214.md and
runs/20261214_atlas_only_tex_module_discovery_v1.md. Render cropped figures
and plot aggregate pipeline_decomposition and discovery summaries with Python.
Updated README.md and README.zh-CN.md and assets/publication/atlas-web-20261214.
Fig5fg.png SHA256 4c458423f1adff78fa30c3f0ddcf66a8ae4bd28b21bc45e7954682206bc03383.
Corrected the draft's sensitivity description using aggregate assignments.
Whole tissue groups Tex with GZMK memory at k=4/5, doubled thresholds with
proliferating cells at k=5. Tex–Treg depends on representation.
Python checks against git ls-files found no missing local links or anchors,
identical decimal counts and image order (30 embeds including 18 supplements).
git diff --cached --check passed. Sparse checkout required restoring validation files.
No new analysis, PDF revision or experimental validation. Next review GitHub
rendering and align the PDFs in a future revision.
Suggested commit: Publish the single-atlas paper in English and Chinese.

bash scripts/validate_repository.sh reported two errors (existing large assets,
links absent from sparse working tree) and one path warning in prior files.
Both missing README targets exist in the Git index. New TSV passed.
