# 20261219_atlas31_platform_audit_v1

- **Date**: 2026-12-19
- **Scope**: Pan-cancer v3.1 formal input index (`primary_v31/accepted.tsv`, SHA256 `53d94b9043a7f8b5fe001fb890532fe253b7564012498cc24f910fc367e7fecb`, 66 GEO sources, 1,139 units, 4,910,602 singlets; `atlas31_raw_v2_20261218/common.npy` = 11,019 shared genes)
- **Server Report Root** (`life-bioinfo.cn`): `/data4/01.projects/USER002/01.xiongxin/Pan-cancer/atlas31_platform_audit_20261219/`
- **Sanitized Inventory**: [inventories/analysis/2026-12-19/atlas31_platform_audit_v1/README.md](../inventories/analysis/2026-12-19/atlas31_platform_audit_v1/README.md) and [source_platform_audit.tsv](../inventories/analysis/2026-12-19/atlas31_platform_audit_v1/source_platform_audit.tsv)

## Summary
- Verified capture platforms and sequencing instruments directly from raw GEO SOFT records (`public_geo_verified/*_{self,gsm}.soft`) across all 66 sources:
  - **10x Chromium 3'**: 37 sources / 622 units / 2,791,695 singlets (56.85%)
  - **10x Chromium 5'**: 14 sources / 273 units / 1,176,251 singlets (23.95%)
  - **10x Chromium mixed 3' + 5'**: 3 sources / 49 units / 240,960 singlets (4.91%) — `GSE139829`, `GSE176078`, `GSE222446` (chemistry coupled with CD45+ sorting)
  - **10x Chromium 3'/5' unspecified**: 7 sources / 80 units / 390,646 singlets (7.96%)
  - **Non-10x capture platforms**: 5 sources / 115 units / 311,050 singlets (6.33%) — `GSE127465` (inDrop), `GSE148071` (Singleron GEXSCOPE), `GSE176031` (Seq-Well S3), `GSE207422` (BD Rhapsody WTA), and `GSE310797` (MobiDrop MobiNova-100 / DNBSEQ-T7, previously mislabeled as `10x` in `source_audit.tsv`, with `mean_strict=0.681`, `mean_review=0.128`, `mean_med_contam=0.0670`).
- **Sequencer mixing (Illumina vs DNBSEQ)**: 4 sources involve DNBSEQ (`GSE310797` all DNBSEQ-T7; `GSE182109`, `GSE201347`, `GSE205506` mixed Illumina + DNBSEQ).
