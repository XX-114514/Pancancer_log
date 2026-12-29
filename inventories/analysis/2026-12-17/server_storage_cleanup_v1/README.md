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

## 补充：archival_shards 与 archival_shards_concat.zarr 核对（2026-12-17 晚，只读）

位置：`Project_v3/runs/20260725_120105_unified_pancancer_covarnet/objects/02_integrate/`。没有修改或删除任何文件。

### 结果（事实）

- 38 个分片与 concat 一一对应，细胞数合计 1,963,745，与 concat 相同；分片按 concat 中 `archival_shard_id` 的出现顺序首尾相接。
- 逐分片比对 `X` 和 `layers/counts` 的 `indptr`（减去起点后）、`indices`、`data`：38/38 逐值相同。
- obs 行名逐行相同，两边 obs 列集合完全相同、各列值逐值相同；var 行名相同。
- 分片比 concat 多出的只有每个分片 `uns/phase07_archival_shard`（分片自身的元信息，很小）；`obsm`、`obsp`、`varm`、`varp` 都是空的。
- 另外：38 个分片和 concat 里，`X` 与 `layers/counts` 都逐值相同，且都是整数原始计数。所以这约 32 GB 存的是同一个计数矩阵的 4 份（分片 X、分片 counts、concat X、concat counts，各约 7.9 GB）。

结论：**分片目录是 concat.zarr 的完整重复**（除 38 个很小的 `uns` 元信息外）。

### 谁在用哪一份（事实）

- 7 月 26 日之后的计算都读 concat：7-27 HVG/PCA/Harmony、8 月 copyKAT/inferCNV 流水线、8-18/19 并入 5M 的 `01_merge_into_2M.py`；样本登记表（V5 final 8-29、P0 登记 9-22/9-28、V5_K9 11-06）记录的来源路径也是 `2M_concat.zarr`。
- 分片只出现在 7-26 生成 concat 的脚本、文档和清单里，以及两个符号链接：`Project_v3/run_catalog/current_objects/archival_shards`、5M 合并准备的 `objects/2M_archival_shards`。
- 5M 合并准备的 `keep_2M_cohort_manifest.tsv` 把分片列为保留，理由是"可能用于增量追加 3M 新细胞而不必重新拼接"。5M 合并后来是直接基于 concat 完成的，这个理由已不成立。

### 建议（未执行，待用户决定）

1. 先把 38 个 `uns/phase07_archival_shard` 导出为一个 json（obs 已有 `archival_shards_obs_backup/`），再删除分片目录，约省 15.9 GB；同时处理上面两个链接（删除或改指向 concat 并加说明），并在 keep 清单旁追加勘误说明，不改写原文件。
2. concat 内部 `X` 与 `counts` 重复（约 7.9 GB）不建议改：下游脚本可能分别读 `X` 或 `layers/counts`，改结构的风险大于收益。

### 执行（2026-12-17 20:01，用户指示“删除分片”）

- 先把 38 个分片的 `uns/phase07_archival_shard` 导出到 `02_integrate/archival_shards_uns_export_20261217.json`（含每个分片的细胞数和 nnz）；obs 备份原本就在 `archival_shards_obs_backup/`。
- 确认本账户没有进程打开分片文件或以其为工作目录后，删除 `archival_shards/`（36,174 个文件，实占 16.7 GB）。组配额 1847 → 1831 GB。日志：`02_integrate/archival_shards_deletion_20261217.log`。
- 两个指向分片的链接（`Project_v3/run_catalog/current_objects/archival_shards`、5M 合并准备 `objects/2M_archival_shards`）已删除，原位置各留一个 `*.REMOVED_20261217.txt` 说明，指向 concat 和导出文件。
- 5M 合并准备的 keep 清单没有改写，旁边追加了 `manifests/keep_2M_cohort_manifest_ERRATUM_20261217.md`。
- `archival_shards_concat.zarr`、`archival_shards_smoke/`、`archival_shards_obs_backup/`、`model_counts.zarr` 链接及其目标都保持原样。

## 12-21 复查：12-17 之后新增的数据，与 hierarchy cache 迁移

### 复查时的状态（服务器时间 12-21 17:51，事实）

- `/data4` 组配额 **2045 / 2048 GB**。12-17 清理后是 1831 GB，4 天新增约 214 GB；按天计，12-18 写入 78 GB、12-19 写入 22 GB、12-20 写入 70 GB、12-21 写入 44 GB。
- `/data1` 整盘 99%，剩 442 GB。本账户目录 766 GB，12-17 之后新增约 210 GB，全部是 12-17/18 写入的。`/home` 100%。

`/data4` 新增（按 mtime 统计 12-17 18:00 之后写入的文件，实占）：

| 目录 | 新增 | 日期 |
|---|---|---|
| `atlas31_raw_v2_20261218/units`（1139 个 unit 的原始计数 `counts.npz` 和 `hvg.npz`） | 74 GB | 12-18 |
| `atlas31_hierarchy_20261220/cache`（按 unit 编号的 `.npz`） | 31 GB | 12-20 |
| `atlas31_l3_figures_20261220`（通讯、MOFAcell、sufstat、DIALOGUE 输入），复查时仍在写入 | 约 35 GB | 12-20/21 |
| `atlas31_l2_fine_20261219` | 约 19 GB | 12-19/20 |
| `atlas31_l3_mainstream`、`l3_identity_v12`、`hierarchy_v2`、`l3_v1_1`（每个版本一份约 2 GB 的 `*_private.pkl`） | 各 13–15 GB | 12-20/21 |

`/data1` 新增：`preannotation_v31_1217/atlas31` 107 GB、`v31_coarse` 加 `public` 67 GB、`full318` 15 GB、`20261217_ici_atlas_v2_upstream_remediation_v1` 21 GB。

`atlas31_raw_v2_20261218/units`（/data4，原始计数）与 `preannotation_v31_1217/atlas31/data`（/data1，整合结果）内容不同，不是重复。

### hierarchy cache 迁到 /data1（2026-12-21 18:35，用户指示“先暂时挪到 data1 紧急腾出空间”）

- 迁移前核对（事实）：
  - cache 由 `atlas31_hierarchy_20261220/prepare.py` 生成，只有同目录的 `audit.py`、`screen.py` 读取（相对路径 `cache/{i}.npz`）。
  - 其他引用该目录的脚本（`hierarchy_v2/*/common_v2.py`、`l3_mainstream/assign3.py`、`tnk_explore.py`）只读 `screen/cohort.pkl` 和目录本身，不读 `cache/`。
  - 当时运行和排队的作业（`l3cchat2`、`l3mofaA/B`、preannotation_v3 残留数组）的脚本里都没有引用这个 cache；也没有进程打开它。最近访问时间停在 12-20 07:22。
- 操作：
  1. 把 cache 复制到 `/data1/.../atlas31_hierarchy_20261220_cache_moved_20261221/cache`。
  2. 比对文件列表和大小，再逐文件 `cmp`：1139/1139 字节一致。
  3. 把原目录改名，在原位置建符号链接指向新位置，确认能读到文件后，删除 /data4 上的原件。
- 结果：组配额 2045 → **2014 GB**。原路径仍可读，读 `cache/` 的脚本不用修改。迁移日志 `atlas31_hierarchy_20261220/cache_move_to_data1_20261221.log`，新目录里有 README。
- 剩余风险：按 12-20/21 的写入速度（每天 44–70 GB），腾出的约 34 GB 撑不过一天。下一批可考虑的对象见上表，都属于其他会话的运行目录，按 G-03 需要逐项请用户决定。

### raw_v2 units 迁到 /data1（2026-12-21 20:11，用户指示“挪到 /data1”）

- 迁移前核对（事实）：
  - `atlas31_raw_v2_20261218/units/` 是 1139 个单元的原始整数计数（`counts.npz`、`hvg.npz`、`qc.tsv.gz`），由 `raw.py` 从 v3.1 根目录（/data1 `preannotation_v31_1217`）的已验收单元生成，保存时未压缩。上游 `accepted.tsv` 的哈希与脚本固定值一致，可以重建。
  - atlas31 下游几乎都直接读它：`l2_fine`、`l2_myeloid_pilot`、`l3_mainstream`、`l3_identity_v12`、`hierarchy_v2`（v2b–v2e）、`hierarchy_20261220`（读 `qc.tsv.gz`）、`l3_figures`（UMAP、CoVarNet、sufstat、DEG、DIALOGUE、通讯）、`dc_cdc2_audit_20261221`。所以只迁移，不删除。
  - 抽 12 个单元测算，`counts.npz` 压缩后约为原大小的 26%。原地压缩作为以后的长期减量选项，没有执行。
- 操作：
  1. 复制到 `/data1/.../atlas31_raw_v2_20261218_units_moved_20261221/units`。
  2. 比对文件列表和大小，再逐文件 `cmp`：4556/4556 字节一致。
  3. 等到本账户没有运行中的作业、也没有进程打开这个目录（作业 `paired12` 结束后，约 20:10）才换链接：原目录改名，原位置建符号链接，删除 /data4 上的原件。
- 事后核对：
  - `paired12` 的脚本只写自己的目录 `atlas31_paired_20261221_1202`，不写 `units/`；副本中最新的文件修改时间是 12-18。
  - 从 `l3_figures` 目录按原路径读 `counts.npz`、`hvg.npz`、`qc.tsv.gz`，都正常。
- 结果：组配额 2014 → **1941 GB**；/data1 剩 411 → 338 GB。迁移日志 `atlas31_raw_v2_20261218/units_move_to_data1_20261221.log`，新目录里有 README。

### 重复 private.pkl / counts_hvg.npz 核对（2026-12-21 20:30，只读）

状态：组配额 1941 / 2048 GB，20:11 之后几乎没有新写入；/data1 剩 338 GB。

- 全项目共 71 个 `*private*.pkl` 和 `counts_hvg.npz`，合计 54.8 GB。按字节完全相同的只有两份几 KB 的 `dc_pilot` 文件。
- 按内容比对（DataFrame 逐列哈希，npz 逐数组哈希）：
  - **L3 master 与 v1.1**：`l3_v1_1/atlas31_v2e1_l3_v1_1_private.pkl` 是 `l3_mainstream/master/atlas31_v2e1_l3_private.pkl` 的全部 142 列，再加 5 个 v1.1 新列。master 在内容上被 v1.1 完全包含，可省约 2.2 GB；但它仍是 `l3_v1_1.py` 的输入（脚本断言了它的形状），也是 `render.py` 的默认输入。
  - **hierarchy_v2 的 7 个版本**（根目录、v2b、v2c、v2d、v2e、cd8_states、v2e1，各 1.65–2.11 GB）：每个版本都存了完整的细胞表，彼此只共享 40–79 列。v2e 和 v2e1 没有独有的列，但也不等于其中任何一个版本，要去重只能改存储结构，不能直接删。
  - **counts_hvg：l3_mainstream 与 l3_identity_v12**（10 个谱系，各约 7 GB）：形状相同，非零元素数不同，相差 0.2–1.5%。`identity_v12/base3.py` 先用 `atlas31_identity_20261220/v1` 规范化基因符号，再选 HVG，所以两套基因集不同，不是重复。两套都能由 raw_v2 units 用 `base3.py` 重建；`l3_mainstream` 目录仍被 `l3_v1_1`、`l3_figures/umap_coords.py` 和今天的 `dc_cdc2_audit` 读取。
- 结论：这一类文件里没有可以直接删的重复，有把握能省的最多约 2 GB，不值得改动。
- 另外发现：`from_WEHI_20261107/integration_benchmark_20261213/data/counts_hvg.npz`（15.9 GB，12-13 生成）在 atlas31 各目录和 12 月 runs 里没有找到引用，尚未进一步核对。

### integration_benchmark 的两个 HVG 矩阵核对（2026-12-22 07:40，只读，未删除）

读过的卡片：`guardrails/server.md`。状态：组配额 1942 / 2048 GB。

对象：`from_WEHI_20261107/integration_benchmark_20261213/data/` 下的 `counts_hvg.npz` 和 `X_hvg.npz`，各 15.9 GB，合计 31.8 GB。整个目录 36 GB。

- 来源（事实）：两个文件都由同目录 `code/prep.py` 从 `integration_v2.zarr` 切出（4,720,931 个细胞 × 4000 个 HVG，未压缩），分别取自 `layers/counts` 和 `X`，内容不同，互相不是重复。
- 用途（事实）：`counts_hvg.npz` 只被 `scvi_train.py` 读取，`X_hvg.npz` 只被 `combat_run.py` 读取。两步的输出 `X_scvi.npy`、`X_combat.npy`、scVI 模型都在。UMAP、scIB 评测、作图和 `verify_umap.py` 只读嵌入、UMAP 坐标和 `meta.npz`，不读这两个矩阵。
- 引用扫描：在 `from_WEHI_20261107`、`atlas31_*`、`Project_v5` 和 /data1 本账户目录的代码和文档中，没有找到其他引用；没有符号链接指向该目录；没有进程打开它。本仓库 `assets/publication/20261214_umap_integration` 引用该目录，但只用到上述小文件。
- 重建实测：每个文件抽 10 个区块（每块最多 5 万个细胞，均匀分布，各约 2.02 亿个非零值，占 9.5%），从现在的 zarr 重新切出，与存盘内容逐值相同（20/20）。没有做全量比对。原日志中 `prep.py` 切这两个矩阵共用约 9 分钟（24 核）；脚本在本仓库有副本。
- 结论：两个文件都是可重建的中间产物，删除可省约 31.8 GB。代价是重跑 scVI 或 ComBat 之前要先重跑 `prep.py`，并且依赖 `integration_v2.zarr` 保持不变。其余约 4 GB（嵌入、UMAP、`meta.npz`、模型、scIB 结果）应保留。待用户决定。

执行（2026-12-22 07:52，用户指示“两个都删”）：

- 删除前复查：文件大小与核对时一致，没有进程打开，`prep.py`、源 zarr、`X_scvi.npy`、`X_combat.npy`、`meta.npz` 和 scVI 模型都在。
- 只删除了 `counts_hvg.npz`（md5 `ac6a30e7c7b01b69319ac3e7f69e49a5`）和 `X_hvg.npz`（md5 `c7a0a1abcd827687aa3f849e59bb59a5`），目录里其他文件未动。组配额 1942 → **1911 GB**。
- 日志：该目录下的 `hvg_matrices_deletion_20261222.log`；重建说明：`data/HVG_MATRICES_REMOVED_20261222.txt`。注意重跑 `prep.py` 也会重写同目录的 PCA、Harmony、`meta.npz` 等文件。

### 旧阶段（tme / integration）数据迁到 /data1（2026-12-22 08:36–08:55，用户指示）

现行正式版是 Atlas31 L4 v1.4（ADR-0009），相关目录都留在 /data4 原位。迁移对象在 `from_WEHI_20261107/` 下：

| 对象 | 大小 | 文件数 |
|---|---:|---:|
| `zarr/integration_v2.zarr` | 106.2 GB | 16,164 |
| `zarr/tme_v1.zarr` | 63.1 GB | 215,753 |
| `annotation_v5_20261212` | 43.3 GB | 573 |

- 做法：复制，逐文件比对内容（全部一致），确认没有进程占用、原件在复制期间没有变化，原位置换成链接，再删原件。日志：`from_WEHI_20261107/move_to_data1_20261222.log`。
- `annotation_v5_20261212` 有 4 个只读的冻结发布目录，删原件时因此中断。复核残留的 401 个文件与副本一致后，只给旧残留的这 4 个目录加写权限并删除。副本中的只读权限保留。
- 该目录的脚本用 `../..` 和 `../../../Pan-cancer` 找上级目录，所以在 /data1 侧保持同样的目录结构，并为没有迁移的兄弟目录和 `Pan-cancer` 建了指回 /data4 的链接。
- 读取测试：两个 zarr 按原路径打开正常，三种相对路径都能找到文件。v1.4 的 `master.py` 只读 `integration_v2.zarr` 的 obs，原路径仍可用。
- 结果：组配额 1912 → **1699 GB**。/data1 整盘剩 338 → **124 GB**。预设下限为 120 GB，所以没有继续迁移其他旧目录（`from_WEHI_20261107` 其余约 28 GB、Project_v5 的 TME 旧运行、Project_v3 的 2M/5M 整合与 `annotation_rebuild`）。
- 本账户目录在 /data1 共占 **1083 GB**：`PanCancer_preprocessing` 433.6、`preannotation_v31_1217` 302.0、`from_WEHI_20261107` 213.1、raw_v2 units 73.6、hierarchy cache 31.0、`20261217_ici_atlas_v2_upstream_remediation_v1` 20.5、`state_models_20261014_recovery_v2` 9.3 GB。

### 新的清理候选（2026-12-22，只读核对，均未删除）

| 候选 | 盘 | 可省 | 证据 | 删除前还要做 |
|---|---|---:|---|---|
| `PanCancer_preprocessing/runs/20261012_doublet_ambient_prepare_v3/objects` 的 1268 个 `.mtx` | /data1 | 212 GB | decontX 的文本输入和输出。抽 8 个与同目录 `prepared.zarr` 比对：`input_counts` 与 `layers/counts` 完全相同，`corrected_counts` 与 `layers/counts_decontx` 最大差 5e-5（float32 舍入）。下游清单只引用 `prepared.zarr` 和 keep mask | 634 个单元全量比对 |
| `20261013_immunotherapy_atlas_v1` 的 `immune_annotated.zarr`、`immune_model_integrate.zarr` 的矩阵 | /data1 | 约 49 GB | 与 `immune_refined.zarr` 的 `X`、`layers/counts` 的 indptr 相同，各抽 8 段数值相同；三者的 obs 列不同 | 全量比对，保留各自的 obs、obsm |
| `incident_20261206/candidate_copies_v2.tsv` | /data4 | 18.6 GB | 12-06 事件的路径匹配明细，纯文本，可压缩，结论已写入恢复报告 | 压缩并校验后删原文件 |
| `Project_v1/Data/data/addition/GSE222556/suppl/GSE222556_RAW.tar` | /data4 | 4.6 GB | 文件损坏，tar 只能读出 16 个成员；上级目录的同名文件完整，有 201 个成员 | 引用扫描 |

不建议动：`20261209_ici_atlas_v2_full_integration_prep_claude_v1/v2_candidate/counts_panel`（44 GB），12-17 的 ICI 上游修复脚本仍在读。

执行 `.mtx` 一项（2026-12-22 09:16，用户指示“比对后删除”）：

- 全量比对 1268 个文件（634 个单元，共 111.4 亿个非零值），全部通过：`input_counts` 与 `layers/counts` 完全相同；`corrected_counts` 转成 float32 后与 `layers/counts_decontx` 逐值相同，最大相对差 6e-8，即 float32 舍入。原文本保留的更高精度不再保存。
- 代码核对：两个文件只由 `preprocess_doublet_ambient.py` 和 `decontx_library_worker.R` 在 Python 与 R 之间交换数据，没有其他读取者。
- 删除前复查了大小、修改时间和进程占用。共删除 212.3 GB，/data1 整盘剩 124 → **336 GB**。`prepared.zarr` 和其余文件未动。
- 每个文件的 md5 和比对结果、删除日志、重建说明在该运行目录的 `mtx_removal_20261222/`。
- 其余三项候选未处理。

### 第二批旧目录迁到 /data1（2026-12-22 09:31–09:46，用户指示“继续搬”）

共 18 个目录，170.7 GB，全部逐文件比对一致后换成链接，再删原件：

- `from_WEHI_20261107/` 下 5 个（28.1 GB）：`w2o_records_tree`、`CM_validation_20261118_v1`、`integration_benchmark_20261213`、`CM_goal_archive_20261119`、`r3_handoff_20261108`。
- `Project_v5/runs/` 下 12 个（34.5 GB）：`20261029_CM02_original9_UMAP_compare_v1`、`20261208_integration_v2_MOFAcell_malignant_view_v1`、`20261029_TME_standard_HVG_PCA_Harmony_v1`、`20261030_CM02_original9_identity_resolution_v1`、`20261028_TME_all_lineage_hierarchy_v1`、`20261030_TME_native_UCell_newscope_full_v2`、`20261029_TME_standard_Harmony_graph_UMAP_v2`、`20261030_TME_raw_PCA_graph_UMAP_v1`、`20261030_TME_scVI_graph_UMAP_v3`、`20261027_TME_full_native_evidence_v1`、`20261030_CM02_original9_scvi_graph_writable_v1`、`20261207_integration_v2_tumor_covarnet_v1`。
- `Project_v3/runs/20260818_pancancer_5M_merge_prep`（108.2 GB，82,360 个文件）。

说明：

- 后两类的实体放在 /data1 的 `from_data4_20261222/`，保持原目录层级；没有迁移的兄弟目录用指回 /data4 的链接补齐，脚本用 `__file__` 或 `..` 找上级目录时仍然有效。迁移日志是同级的 `from_data4_20261222_move.log`。
- 迁移后检查：没有断链（5M 内部 1,418 个链接都有效），没有残留临时目录，两个 5M zarr 按原路径能打开，相对路径可用。运行中的 v1.4 作业没有失败。
- 结果：组配额 1700 → **1528 GB**；/data1 整盘剩 336 → **166 GB**；本账户在 /data1 约占 1043 GB（872 GB 实测加本批 171 GB）。

没有迁移的：

- `20261207_tme_v1_MOFAcell_pilot_claude_v1`（4.7 GB）：12-09 留下的一个等待进程的工作目录仍在里面。
- 小于 1 GB 的零碎目录，以及 `from_WEHI_20261107` 其余约 3 GB。
- `Project_v3/annotation_rebuild`（142 GB）和 `20260725_120105_unified_pancancer_covarnet`（165 GB）：任何一个都会使 /data1 剩余低于 120 GB 的下限；后者的原始包还在 preannotation 排队作业的输入清单里。

### 其余 3 项清理候选（2026-12-22 11:08，用户指示“核对后清理”）

| 项目 | 核对 | 处理 | 释放 |
|---|---|---|---:|
| `20261013_immunotherapy_atlas_v1` 的 `immune_annotated.zarr`、`immune_model_integrate.zarr` 的 `X` 和 `layers/counts` | 与 `immune_refined.zarr` 解码后全量逐位比对，1100 段全部相同；obs、var 索引和顺序相同 | 换成指向 `immune_refined.zarr` 的相对链接，再删重复数据；各自的 obs、obsm、obsp 未动 | 49.0 GB（/data1） |
| `incident_20261206/candidate_copies_v2.tsv` | 压缩文件解压后的 md5 与原文件一致 | 换成 `candidate_copies_v2.tsv.gz`（297 MB） | 18.3 GB（/data4） |
| `GSE222556/suppl/GSE222556_RAW.tar` | 从约 299 MB 处开始与完好的一份不同，只能读出 12 个成员（前文写的 16 个以此为准），其中 1 个内容已损坏。上级目录的一份有 201 个成员，大小与 GEO 清单一致 | 删除，原处留 `REMOVED.txt` | 4.6 GB（/data4） |

- 引用核对：代码中没有读取损坏 tar 的地方。preannotation 的 `files.tsv` 里有它的路径，但那是全目录的文件快照；3 个下载记录 json 里的命中是 GEO 网址。
- 读取测试：三个 immune zarr 的 obs、`X` 和 counts 切片都能读，抽查的数据段 md5 与比对清单一致。
- **`immune_refined.zarr` 现在是三个 zarr 共用的矩阵来源，不能单独删除，也不要就地改写。** 说明和比对清单在该运行目录的 `matrix_dedup_20261222/`。
- 结果：组配额 1531 → **1507 GB**，/data1 整盘剩 166 → **215 GB**。运行中的作业没有失败。

## 11 月前数据归档到 Google Drive：盘点、试点与批次草案（2026-12-27）

用户要求：考虑把 11 月之前的数据迁到 Drive，备份后清理服务器，并更新存储情况。已读卡片：server。以下批次是草案，**除试点上传外没有执行，服务器上没有删除任何项目数据**。

### 存储现状

- /data4 组配额 1507 GB（12-22）→ **1560 / 2048 GB**；/data1 整盘剩 215 → **162 GB**。
- 本账户占用：/data4 约 1.58 TB（含软件环境 58 GB），/data1 约 993 GB。
- 按文件修改时间在 2026-11-01 之前统计，共约 **1314 GB**（其中 doublet_v3 的 81 GB 按目录日期计入）。修改时间可能被复制操作改变，因此只作近似。

### 通道实测与试点

- Drive 总量 5 TB，剩余 4.56 TB。
- 160 MB 随机文件：服务器 → R2 6.3 MB/s，R2 → 本机 10.4 MB/s，本机 → Drive 7.5 MB/s；md5 全部一致，测试文件已清理。
- 试点目录 `Project_v5/runs/20261024_full_source_local_native_marker_evidence_v1`（289 个文件，2.1 GB）：打包成 22 块上传，约 13.5 分钟，折合 2.6 MB/s。瓶颈是 R2 免费额度只剩约 0.37 GB 可周转。
- 核对方法：写入 tar 时计算每个文件的 md5，再独立读一遍源文件比对；每一块在服务器、本机、Drive 三处的 md5 一致。恢复测试：从 Drive 取回第 1 块，解出 71 个完整文件，md5 全部一致。没有做整目录恢复。

### 批次草案

引用核对：扫描 2026-11-01 之后写的代码和小型配置、清单（约 3.4 万个文件）中的目录名。文本扫描不能发现运行时拼接的路径。

| 批次 | 内容 | 约 GB | 11 月后的引用 | 建议 |
|---|---|---:|---|---|
| 1 | `Project_v3/annotation_rebuild`（不含 11-05 的两个目录）152、`20260818_pancancer_5M_merge_prep` 108、`20261012_public_preprocessed_zarr_v2` 42、/data1 上 10 个 10 月 TME 旧运行 25、`20261026_full_archive_projection_v1` 5 | 333 | 没有代码引用，只有清单或文稿提到 | 上传并核对后，可删服务器副本 |
| 2 | 7 月统一 CoVarNet 运行 165、`Project_v2/Downstream` 87、`Project_v1/Data` 的 raw 与 addition 172、`Project_v3/GSE*` 50 | 474 | 主要是 preannotation 的输入清单；相关排队作业自 12-17 起处于用户挂起状态 | 先确认这些作业是否作废，再归档和删除 |
| 3 | 临床 scRNA 扩展 105、免疫图谱 v1 120、doublet_v3 81、GSE243013 预检 25、空间数据约 82、`Project_v1/Data/processed` 17 | 430 | 仍有代码引用，或是现行分析的上游 | 只备份，不删 |
| 其余 | 小目录 | 约 80 | 未逐个核对 | 最后处理 |

批次 1 释放：/data4 约 200 GB，/data1 约 134 GB。按 2.6 MB/s 约需 36 小时，期间本机要保持开机联网。R2 桶中 9.5 GB 里有 8.8 GB 是 2026-12-17 的 GEO 中转文件；如果确认不再需要并清掉，周转空间变大，预计能明显加快。

### 批次 1 执行结果（2026-12-27 21:01 至 12-29 18:54，AEDT，用户指示“归档并删除”）

25 项全部归档、核对，并删除了服务器副本，没有问题项。共 296,684 个文件，331.9 GB，压缩成 3,331 块、278.3 GB，在 Drive 的 `PanCancer_archive/pre_nov_batch1/` 下，目录层级与原来一致。每项另有 `files.tsv.gz`（逐文件大小、时间、权限、md5）、`parts.tsv` 和 `DONE`。

**每一项删除前的条件**：打包时和独立重读的 md5 一致；Drive 上每一块的 md5 与服务器清单一致；源目录的大小、时间、权限与清单一致；没有进程在用。删除后原位置留 `<目录名>.ARCHIVED_TO_DRIVE.txt`，写明 Drive 位置和恢复方法；`annotation_rebuild` 的零散内容（含它的 `.git`）合成一项，说明文件是 `_rest.ARCHIVED_TO_DRIVE.txt`。

| 目录 | 文件数 | GB | 块数 |
|---|---:|---:|---:|
| `Project_v5/runs/20261026_full_archive_projection_v1` | 2528 | 5.42 | 65 |
| `Project_v5/runs/20261027_TME_full_native_evidence_v1` | 192 | 1.53 | 18 |
| `Project_v5/runs/20261028_TME_all_lineage_hierarchy_v1` | 1739 | 2.05 | 23 |
| `Project_v5/runs/20261029_CM02_original9_UMAP_compare_v1` | 294 | 9.25 | 60 |
| `Project_v5/runs/20261029_TME_standard_HVG_PCA_Harmony_v1` | 160 | 1.14 | 13 |
| `Project_v5/runs/20261029_TME_standard_Harmony_graph_UMAP_v2` | 25 | 1.81 | 17 |
| `Project_v5/runs/20261030_CM02_original9_identity_resolution_v1` | 112 | 2.62 | 7 |
| `Project_v5/runs/20261030_CM02_original9_scvi_graph_writable_v1` | 80 | 1.41 | 14 |
| `Project_v5/runs/20261030_TME_native_UCell_newscope_full_v2` | 145 | 1.91 | 15 |
| `Project_v5/runs/20261030_TME_raw_PCA_graph_UMAP_v1` | 25 | 1.76 | 16 |
| `Project_v5/runs/20261030_TME_scVI_graph_UMAP_v3` | 25 | 1.71 | 16 |
| `Project_v5/runs/20261012_public_preprocessed_zarr_v2` | 48683 | 41.67 | 488 |
| `Project_v3/runs/20260818_pancancer_5M_merge_prep` | 82360 | 108.17 | 1023 |
| `Project_v3/annotation_rebuild/_rest` | 26872 | 19.68 | 209 |
| `Project_v3/annotation_rebuild/20260923_core_anndata_zarr_v1` | 119547 | 81.51 | 870 |
| `Project_v3/annotation_rebuild/20260922_fullgene_v2` | 247 | 21.24 | 234 |
| `Project_v3/annotation_rebuild/20260925_l1_lineage_rebuild_design_v1` | 1018 | 5.27 | 62 |
| `Project_v3/annotation_rebuild/20261005_identity_closure_v1` | 8284 | 5.49 | 47 |
| `Project_v3/annotation_rebuild/20261010_uniform_expression_annotation_v1` | 711 | 4.81 | 57 |
| `Project_v3/annotation_rebuild/20261007_p3_native_input_preflight_v1` | 111 | 3.67 | 3 |
| `Project_v3/annotation_rebuild/20261010_expression_annotation_downstream_v1` | 2849 | 3.16 | 29 |
| `Project_v3/annotation_rebuild/20261007_p3_native_source_bridge_gap_extension_v1` | 44 | 2.03 | 2 |
| `Project_v3/annotation_rebuild/20261009_GSE299623_fresh_target_reconstruction_v4` | 106 | 1.70 | 20 |
| `Project_v3/annotation_rebuild/20260922_identity_expression_v1` | 462 | 1.49 | 16 |
| `Project_v3/annotation_rebuild/20260923_annotation_master_v1` | 65 | 1.41 | 7 |

**完成后的独立核对（12-29）**：

- 重新列出 Drive 上全部 3,331 块，与服务器清单逐块比对 md5，全部一致；25 项的三个清单文件都在。
- 整目录恢复 1 项（`20260923_annotation_master_v1`）：74 个条目（文件和目录）全部与清单一致。其余 24 项没有做整目录恢复。

**存储现状（12-29 19:00）**：

| | 归档前（12-27） | 现在 |
|---|---:|---:|
| /data4 组配额已用（共 2048 GB） | 1560 GB | **1397 GB** |
| /data1 整盘剩余 | 162 GB | **295 GB** |
| Drive 剩余（共 5 TB） | 4.56 TB | 4.28 TB |

配额少降的部分有两个来源：同组另一位成员在 12-27 之后新写入约 20 GB；`20260923_core_anndata_zarr_v1` 内有约 15 GB 是硬链接，归档时按完整文件保存，删除时只释放一份。

**已知影响**：

- `20261030_CM02_original9_scvi_direct_v1` 和 `20261030_CM02_original9_scvi_reload_recovery_v1` 的 `common` 链接指向已归档的 `20261029_CM02_original9_UMAP_compare_v1`，现在是断链；需要时先从 Drive 恢复。
- `annotation_rebuild` 只保留 `20261105_v7_literature_guided_reannotation_v1` 和 `20261105_v7_panel_repair_v1`。
- 引用扫描发现不了运行时拼接的路径。如果有脚本报这些目录不存在，先看原位置的说明文件。

**过程中的问题**：5M 目录的逐文件清单有 16.6 MB，ssh 单流只有约 16–50 KB/s，取清单超时后反复重试；改为压缩传输加 md5 核对后通过，数据没有重传。其余延误来自本机合盖睡眠，醒来后自动续传。

**还没有处理**：批次 2（相关的挂起作业是否作废，待用户确认）、批次 3（只备份）、约 80 GB 小目录；R2 中 8.8 GB 旧中转文件是否清理；试点目录 `20261024_full_source_local_native_marker_evidence_v1`（2.1 GB）已在 Drive，服务器副本仍保留。
