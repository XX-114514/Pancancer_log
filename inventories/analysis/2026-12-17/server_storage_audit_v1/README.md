# 原服务器存储占用盘点与清理候选（2026-12-17）

用户要求：检查服务器空间占用和配额，看哪些数据占了大部分空间、各是什么时候的分析，有没有很久没用、可以考虑删除的文件。

本次只读盘点。**没有删除、移动或压缩任何文件。** 下面的“候选”都是建议，删除前由用户逐项确认。2026-12-06 曾因引用扫描不完整误删 Project_v1 processed/runs 123 GB（见该日 `cleanup_prep_v1/incident_20261206/RECOVERY_REPORT_CN.md`），所以本表按把握程度分级，没把握的不列入可删。

## 配额与磁盘（事实，服务器时间 12-17 约 15:30）

| 位置 | 已用 | 上限 | 说明 |
|---|---:|---:|---|
| `/data4` 组配额（USER002） | **2031 GB** | 2048 GB | 剩约 17 GB，99.2%。项目根目录 `du` 为 2.0 TiB，基本全是本账户 |
| `/data4` 整盘 | 41 TB / 44 TB | — | 94% |
| `/data1` 整盘 | 29 TB / 30 TB | — | 98%，剩 803 GB；本组在此约 1451 GB，无组配额。今天的 preannotation_v31 和 ici_atlas 上游修复写在这里 |
| `/home` 整盘 | 198 GB / 200 GB | — | 99%；本人 home 25 GB，其中 `.codex` 14 GB、`.git` 3.7 GB、`.cursor-server` 3.4 GB |

- 增长：12-06 清理后组配额为 1703 GB，11 天涨了 328 GB（约 30 GB/天）。按修改时间算，12 月写入约 508 GB，10 月 412 GB，11 月 283 GB。
- 盘点时账户下正在跑 preannotation（decontx R `fit.R` 多个、slurm `worker.py`、`expand.py`）和一个 GEO 下载探测。照这个速度，剩余 17 GB 可能一天内用完，正在跑的作业会遇到 `Disk quota exceeded`。

## 占用分布（事实，表观大小，GB = 10^9 字节）

| 区域 | 体积 | 最后修改 | 内容 |
|---|---:|---|---|
| Project_v3 | 约 625 | 12-17 | 7 月统一 CoVarNet 运行 194、5M 合并准备 116、annotation_rebuild 168、今天的 preannotation_v3_20261217_b 99 |
| Project_v5 | 约 576 | 12-17 | 临床扩展 201、ICI atlas v2 整合准备 98、P2 下载 53、数据扩展 69、公开预处理 zarr 45 |
| from_WEHI_20261107 | 约 277 | 12-14 | integration_v2.zarr 114、tme_v1.zarr 68、annotation_v5 47、integration_benchmark 38 |
| Project_v2 | 约 266 | 12-12 | Spatial 166、Downstream 94、CoVarNet 31 |
| Project_v1/Data | 约 205 | 10-29 | V7 计数来源（data/raw、data/addition），12-06 事件后剩余部分 |
| miniconda3 + conda_pkgs | 约 111 | 12-13 | 环境 70、包缓存 41（与环境硬链接，实际可省少于此数） |

逐目录明细（最后访问、最后修改、文件数）见 `units_by_size.tsv`；大于 2 GB 的 125 个文件见 `files_over_2GB.tsv`。

### 关于“很久没用”

- 文件系统是 `relatime`，访问时间本来可用；但 12-06（误删事件后的全盘 SHA 和副本扫描）、12-07、12-12 有几次全盘读取，几乎所有文件的访问时间都被刷新。按访问时间，超过 90 天没读过的只有 2.2 GB。
- 所以访问时间不能用来判断冷数据。下面改用最后修改时间、运行记录和项目文档判断。

## 清理候选（建议，待用户确认）

### A. 把握较高：不完整下载、已转换的中间文件、扫描残留（合计约 137 GB）

| 对象 | 体积 | 依据 |
|---|---:|---|
| `Project_v5/runs/20261010_clinical_scrna_expansion_v1/raw/GSE291246/GSE291246_RAW.tar`（及同目录 `.aria2`） | 85.9 | 下载未完成（aria2 exit 7，`.aria2` 控制文件仍在）；`manifests/GSE291246_modality_exclusion.json` 记为 `excluded_spatial_only_public_deposit`（只有 Xenium，没有单细胞计数），接收 0 个细胞。若空间服务器需要，可在那边从 GEO 重下 |
| `Project_v5/runs/20261207_ici_atlas_v2_P2_download/4` 和 `3` | 15.9 | 文件名为数字的 MatrixMarket 导出；`receipts/GSE206325.json` 显示 `4` 已转为 `objects/GSE206325.zarr`，逐项回读一致（`ok: true`, `exact_csr_readback: true`）。源 `raw/GSE206325/*.Rda.gz` 仍在，可再导出。`3` 需按同法核对来源 |
| `cleanup_prep_v1/incident_20261206/candidate_copies_v2.tsv`、`all_files_index.tsv` | 20.4 | 12-06 事件取证时生成的同名同大小配对表，结论已写入同目录的恢复报告。建议 gzip 压缩而不是删除（文本，压缩比高）；`lost_files.tsv` 和报告保留 |
| `Project_v2/Spatial/Spatial/CM_validation_spatial_expansion_20260731/raw_data/*/.download_parts/*.part` | 约 7.0 | 7 月底断点下载的残片；例如 Visium HD 前列腺的 `.part`（3.5 GB）旁边已有完整的同名 `tar.gz` |
| `Project_v5/runs/20261207_ici_atlas_v2_P2_download/probe/x8.part`、`x8b.part` | 4.3 | 12-07 的下载速度探测残片 |
| `conda clean --all` | 3.4 | dry-run：246 个未使用包，3.35 GB |

另有 `recovery_20261207_eaxAE0/exports/`（7.3 GB，GSE266919 各亚群的 mtx 导出）看起来与 `4` 同类，但本次没有核对它对应的 zarr 回执，未列入。

### B. 空间数据：已迁到新服务器，待用户确认那边已落盘后可删（约 293 GB）

- 按 12-09 的[空间数据方案](../../2026-12-09/spatial_data_size_and_r2_transfer_plan_v1/README.md)，第 1、2 类共 43 项（约 108 GB）经 R2 传出。`upload_batch2.log` 里 37 项都有 `received by peer`，最后一行 `BATCH2_DONE`（12-09 15:59）；第一批 6 项的日志没有接收回执，当时只观察到桶被清空。
- 第 3 类公开包约 127 GB（10x 官网 zip/tar 87.5、GSE195665 34.7 等）按方案在新服务器上重新下载，不需要保留在这里；`E/raw/spatial/GSE316387` 的作者 rds（34.8 GB）已转成 1.5 GB 对象。
- 用户 12-09 已决定空间分析不再在原服务器做。若新服务器上的副本已核对，原服务器的空间数据可以分批删除：先删第 3 类（可重下），再删第 1、2 类。第 4 类（GSE243013 预检 26 GB 等）里混有单细胞输入，需单独看。
- 暂缓的 `L/Covarnet_ST/analysis`（6.3 GB，含符号链接）没有传出，删除前要先决定是否保留。

### C. 旧版本运行：可能已被后续版本取代，但需要引用核对（不建议现在删）

| 对象 | 体积 | 最后修改 | 说明 |
|---|---:|---|---|
| `Project_v3/runs/20260725_120105_unified_pancancer_covarnet` | 194 | 10-30 | 7–8 月统一 CoVarNet。含 `11_external_download_20260805/raw`（GSE201347 rds 19 GB 等外部下载）和 7 月的整合对象（harmony/bbknn/scvi 各 2–3 GB）。外部下载可能是 5M 合并的来源 |
| `Project_v3/runs/20260818_pancancer_5M_merge_prep` | 116 | 12-11 | 生成 integration_v2 的上游（per-GSE decontx 对象）。12-11 仍有写入 |
| `Project_v2/Downstream` | 94 | 10-29 | 7 月免疫治疗四队列、GEO 补充包（GSE173682_RAW.tar 17 GB 等） |
| `Project_v2/CoVarNet` | 31 | 09-23 | 5 月的 `igt_s9_fine_counts` 两个 h5ad（18 + 10 GB） |
| `Project_v5/runs/20261012_public_preprocessed_zarr_v2` | 45 | 10-12 | 10 月的公开预处理 zarr |
| `Pan-cancer/R/GSE154763` 与 `Project_v1/Data/data/raw/Pancancer/GSE154763` | 约 7 | 2025-11/12 | 同一数据集的两份原始表（如 KIDNEY 归一化表两处各 2.4 GB）；R 目录是 2025 年的早期分析 |

这一类正是 12-06 误判的那种情况：目录看起来旧，但可能被冻结清单、压缩记录或其他项目引用。删除前要对每一项做全树引用扫描（脚本、清单、json、符号链接），并在扫描完成后再放行。

### D. 正在用或刚写入：不动

今天写入的 `Project_v3/preannotation_v3_20261217_{a,b}`（约 104 GB）、`Project_v5/runs/20261209_ici_atlas_v2_full_integration_prep_claude_v1`（98 GB）、`annotation_rebuild`、`from_WEHI_20261107/zarr`（权威对象）、`annotation_v5_20261212`、`integration_benchmark_20261213`。

## 建议顺序

1. 先处理 A 类中把握最高的三项（GSE291246 残缺 tar、P2 下载 `4`、两个探测 `.part`），可腾出约 106 GB，解除正在跑的作业的配额风险。
2. 用户确认新服务器上的空间数据已落盘并核对后，删 B 类第 3 类公开包（约 127 GB），再视情况删第 1、2 类。
3. C 类每一项先做引用扫描，再个别决定；或先把大对象移到 `/data1`（无组配额，但整盘也只剩 803 GB）。

## 做法

- `quota -g -s`、`df -h`；`du -xh --max-depth`；`find . -xdev -type f -printf "%s\t%A@\t%T@\t%p"` 全树扫描（约 236 万个文件），按运行目录汇总体积、最后访问和最后修改时间。
- 候选项逐个查看了下载日志、排除记录、转换回执和 12-09 的传输日志。

## 限制

- 体积是表观大小，含硬链接重复（conda 环境与包缓存），合计 2369 GB，高于组配额计数的 2031 GB。
- 没有做内容级去重（SHA）；C 类只按路径和文件名判断。
- 没有核对新服务器上的空间数据，只看了原服务器的上传日志。
