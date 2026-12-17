# 原服务器存储清理与四个旧目录细查（2026-12-17）

接上午的[盘点](../server_storage_audit_v1/README.md)。用户指示：删除把握最高的三项；细查 7 月统一 CoVarNet 运行、5M 合并准备、Project_v2 的 Downstream 和 CoVarNet；可重新下载的公开数据整理好清单后删除。

## 结果（事实）

/data4 组配额：**2031 GB → 1847 GB**（上限 2048 GB）。盘点期间账户下仍有约 30 个 preannotation 进程在写入，所以配额降幅略小于删除量。

| 批次 | 删除内容 | 标称大小 | 配额变化 |
|---|---|---:|---|
| 1 三项 | GSE291246 残缺下载（tar + .aria2）；P2 下载里已转成 zarr 的两个 mtx（`4`→GSE206325，`3`→GSE266919_NKcell，回执均为 `ok` 且精确回读）；两个测速 `.part` | 106 GB | 2031 → 2017 |
| 2 公开空间包 | 10x 的 8 个大于 1 GB 的包、GSE195665_RAW.tar、GSE316387 作者 rds | 154 GB | 2017 → 1873 |
| 3 公开 CoVarNet 数据 | Zenodo 的两个 `igt_s9_fine_counts` h5ad，md5 与 Zenodo 公布值逐字一致 | 28 GB | 1873 → 1847 |

- 批次 1 的标称大小与实际释放差得多：GSE291246 的 tar 是 aria2 中断后留下的稀疏文件，标称 86 GB，实际只占少量块。上午盘点用的是表观大小，所以高估了这一项。
- 删除日志（时间、字节数、校验值、路径）在服务器上：`Project_v5/runs/20261206_immunotherapy_atlas_v2_plan/cleanup_prep_v1/` 下的 `cleanup_events_20261217_storage_A3.log` 和 `public_redownload_20261217/deletion_events.log`。

### 公开数据清单

`public_redownload_list.tsv`：12 个文件的来源、字节数、SHA256（Zenodo 两项为 md5）、下载地址和原路径。重新下载后用其中的校验值核对。

删除前做了全树引用扫描（两块盘上 2026 年的全部脚本、清单、日志和文本，以及符号链接）。依据扫描结果对范围做了两处调整：

- **层 A Visium（2.1 GB）没有删。** 今天的 `Project_v3/preannotation_v3_20261217_b/candidates.tsv` 列了这些文件。
- **10x 目录里的小文件保留。** 旧 CoVarNet 空间分析 `Covarnet_ST/analysis/all_st/prepared/` 有 5 个符号链接指向其中的 filtered h5、image.tif 等小文件，这些链接仍然有效。
- 四个 Xenium 完整 zip 是 2026-10-29 压缩时特意保留的副本（当时删的是被它们完全覆盖的小包，见 `storage_maintenance/20261029_authorized_compaction_v2/`）。这次删的是这几个完整包本身，需要时从 10x 官网重下。
- 剩下指向已删文件的只有文档和下载日志，比如旧 CoVarNet 空间教程和 `analyze_all_st_data.py`（早期探索）。重跑它们需要先重新下载。

## 四个旧目录：细查结论（事实 + 建议）

做法：在两块盘上，对 2026 年以来修改过的 39 万个文本文件抓取指向这四个目录的路径（13.9 万处），按"被引用的子目录 × 引用方所在的运行"汇总，并找出全部指向这四个目录的符号链接（1,449 个）。另外看了各目录的 README、冻结说明和 12-11/12 的人工压缩记录。

### 总体判断

这四个目录不是"已被取代的旧版本"，而是当前数据的上游，且今天仍有运行在读。**不建议整块删除。**

- 5M 合并准备里有项目冻结的 V7 注释参考（`11_v7_cnv_freeze/20260905_v7_cnv_rerun_freeze_v1`，状态 `FROZEN_PROJECT_REFERENCE`）。它的 `objects/` 是指向 7 月 CoVarNet 运行的符号链接；`manifests/v4_shared_dependencies.tsv` 写明 Project_v4（SpaCoVarNet-GS）硬依赖 7 月运行中的 3 组文件，还注明当时已有一次把它们误判为旧版本。
- `Project_v3/run_catalog/current_objects/` 下的 5 个链接（qc_by_dataset、model_counts、model_harmony、archival_shards 等）也指向 7 月运行。
- 12-11/12 已有人对这两个 Project_v3 运行和核心 zarr 做过逐项核对的无损压缩（重复数据去重、Seurat rds 改 gzip），共释放约 49 GB，记录在 `Project_v3/manual_cleanup_audit/`。剩下的 h5ad 抽查都已是 gzip 压缩。

### 逐项

| 子目录 | 实占 | 最近的外部读取方 | 结论 |
|---|---:|---|---|
| 7 月运行 `11_external_download_20260805/raw` | 68 GB | **今天**：`preannotation_v3_20261217_b`（704 处） | 公开 GEO 原始包，在用。preannotation 结束后可按清单删除 |
| 7 月运行 `11_external_download_20260805/h5ad` | 13 GB | **今天**：`/data1/preannotation_v31_1217`（5,692 处） | 在用，保留 |
| 7 月运行 `objects/01_qc` | 40 GB | 11-06 `V5_K9_CoVarNet_communication`（3.4 万处）；`run_catalog` 链接 | 保留 |
| 7 月运行 `objects/02_integrate` | 34 GB | 5M 合并准备的链接；`run_catalog` 链接 | `archival_shards`（38 个分片）与 `archival_shards_concat.zarr` 各 15.9 GB，可能是同一份数据的两种存法。可以像 12-11 那样做逐项核对去重，约省 16 GB；未核对，未动 |
| 7 月运行 `objects/03_preprocess` | 12 GB | Project_v4 硬依赖其中的 `full_hvg4000_counts_pca_harmony.zarr` | 保留 |
| 7 月运行 `09_malignancy_communication/20260731_…` | 5 GB | 12-14 `from_WEHI_20261107/annotation_v5_20261212/v54`（989 处） | 在用，保留 |
| 7 月运行 `10_spatial_deconvolution/…` | <1 GB | Project_v4 硬依赖 106 状态参考 | 保留 |
| 5M `11_v7_cnv_freeze` | 2 GB | V7 冻结参考；11-06 多个 V7 运行 | 必须保留 |
| 5M `12_ambient_rna_decontx` | 35 GB | 9-22 `annotation_rebuild` | 核心 zarr 的上游，保留 |
| 5M `13_v9_annotation` | 23 GB | 11-21 WEHI 整合基准复核；9 月 annotation_rebuild；1,418 个链接 | 12-11 刚归档过 SingleR 矩阵，保留 |
| 5M `01/02/03/04/05/07` | 约 45 GB | 12-11/12 人工压缩（`manual_cleanup_audit`）；10-29 TME 重整合预检读 `03_hvg_pca_harmony` | 已做过一轮无损压缩，保留 |
| Downstream `metadata_coverage/recommended_gse_downloads` | 29 GB | **今天**：两个 preannotation（1,066 处） | 公开 GEO 包，在用。preannotation 结束后可按清单删除 |
| Downstream `0716_Data/raw_geo_supplements` | 23 GB | **今天**：`preannotation_v3_20261217_b`（534 处） | 同上 |
| Downstream `0716_Data/immunotherapy_4cohort_analysis` | 37 GB | 11-02 `migration_tools/ct75`（301 处）；记录仓库脚本 | 8 月四队列分析结果，保留 |
| CoVarNet（删后） | 约 2 GB | 11-20 预印本汇编读 `r_version`、`scripts` | 剩代码和输出表，保留 |

`metadata_coverage/raw_qc_integration` 只剩约 1 MB，但 `Project_v1/Data/data/raw` 和 `Project_v3/GSE*/` 里有 13 个 `*_rawdata.h5ad` 链接指向它。按 12-06 恢复报告，这些目标在 2026-07-31 已清空，链接早已失效（本次没有逐个复核）。今天的 preannotation 正在重建这些数据集（如 `GSE132465_rebuilt.h5ad`）。

## 待办（建议，未执行）

1. **今天的 preannotation 结束后**，删除它在读的三处公开原始包，共约 120 GB：7 月运行的 `11_external_download/raw`（68 GB）、Downstream 的两处 GEO 包（29 + 23 GB）。前提是 preannotation 的产物已经验收、不再需要原始包。清单在 `public_raw_in_use_by_preannotation.txt`。删除前补齐每个文件的 GEO 地址和 SHA256，做法同本次。
2. `archival_shards` 与 `archival_shards_concat.zarr` 逐项核对，确认重复后改为单份存放，约省 16 GB。要同时更新 5M 合并准备和 `run_catalog` 里的链接。
3. 空间数据第 1、2 类（约 108 GB，已传到新服务器）在用户确认新服务器落盘后再删。

## 限制

- 引用扫描只覆盖 2026 年以后修改过的文本文件，以及 50 MB 以下的文件；pickle、h5ad 等二进制文件内部的路径看不到。
- "今天在读"是按 preannotation 的输入清单和日志里出现的路径判断的，没有逐个确认文件此刻是否被打开。
