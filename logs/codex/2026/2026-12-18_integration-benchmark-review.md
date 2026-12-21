# 整合方法评价复核（integration_benchmark_20261213）

- 事件／取证时间：2026-12-18T22:25Z（2026-12-19 06:25 UTC+8）
- 性质：只读复核与方法建议，无新计算作业、无数据改动

## 用户要求

连接服务器检查当前整合方法评价，判断其是否合理、后续应采用何种整合方法、为何与主流文献不一致。

## 开始前状态

`git status` 干净，分支 `claude/amazing-babbage-gmp37n`。评价产物已入库于
[assets/publication/20261214_umap_integration](../../../assets/publication/20261214_umap_integration/README.md)
（`verify_umap.json` 记录其 Harmony 嵌入与服务器 zarr 逐元素一致）。

## 服务器连接（失败，已如实记录）

- 已接入用户 Mac 上的项目文件夹；Mac 的 Claude Code 沙箱禁止本云会话读取 SSH 配置。
- `ssh life-bioinfo.cn` 返回 `Operation not permitted`（本地套接字被沙箱拒绝），**不是**跳板或服务器故障；未绕过、未改配置。
- 因此本复核基于仓库内的 scIB 表与代码副本，未在服务器上重新核对文件或作业日志。**服务器端状态未验证。**

## 检查过的文件

- `assets/publication/20261214_umap_integration/{README.md, benchmark/scib/*.tsv, scib_receipt.json, code/benchmark/*.py, submit.sh}`
- `runs/20261209_ici_atlas_v2_freeze_candidate_v2.md`（第六节 3、第七节）
- `docs/ICI_ATLAS_V2_INTEGRATION_PARAMETERS_20261211.md`（08 方法比较）
- `logs/codex/2026/2026-11-21_code-release-and-integration-benchmark-audit.md`

## 已观察事实

1. 未缩放 Benchmarker 总分：lineage 层 Harmony 0.672 > ComBat 0.631 > scVI 0.596 > PCA 0.586；identity 层 Harmony 0.572 > ComBat 0.535 ≈ scVI 0.535 > PCA 0.481。
2. 生物保留几乎饱和、方法间差很小：lineage 层 PCA 0.749 / Harmony 0.752 / scVI 0.711；identity 层 PCA 0.578 / Harmony 0.582 / **scVI 0.600（最高）**。Harmony 的领先主要来自批次项。
3. 去掉 PCR comparison（scVI 0.222，Harmony 0.623）后重算（本次在本地从 tsv 计算）：identity 层 Harmony 0.565 vs scVI 0.557，差 0.008；lineage 层 0.665 vs 0.616。
4. min-max 缩放表在只有 4 个方法时排序自相矛盾：identity 缩放后 scVI 0.830 第一、Harmony 0.396；lineage 缩放后 scVI 0.238 最后。README 用的是未缩放值（正确），缩放表不应引用。
5. iLISI 全部 0.02–0.07，各方法跨 70 个来源的混合都很低。
6. 设计：批次键 = source（70 个研究，与癌种高度共线）；打分子集只含有 R4 标签的 TME 细胞（无恶性细胞）；R4 标签来自 Harmony(source, theta 2) 的 tme_v1；scVI 用原始计数、其余用 decontX log1p；scVI 只以 source 为批次、无样本级协变量；单一子集、单一种子、无不确定度；未含 scANVI、Scanorama、sysVI 等。
7. 项目内另一次独立比较（ICI 图谱 v2，81,156 细胞、7 来源、作者大类标签）：Harmony(文库) 0.676、scANVI 0.667、Harmony(来源) 0.665、scVI 0.648，当时已判定"前三名差距在 0.01 以内，不足以说哪种方法更好"，并选 scANVI 潜空间做细分注释。

## 解释

- 结论"Harmony 最优"过强。合理表述是：在这套设计下 Harmony 与 scVI 生物保留相当，Harmony 批次混合分略高；差异量级与标签循环和指标选择造成的偏差同级，不足以区分方法。
- 与主流文献（scIB, Luecken 2022：复杂整合任务中 scANVI/Scanorama/scVI 领先，Harmony 适合较简单批次）不一致的主要原因：
  (a) 标签循环：生物保留标签由 Harmony 嵌入上聚类注释而来，偏向 Harmony；
  (b) 批次 = 研究来源，与癌种和生物学共线，批次指标奖励抹平真实癌种差异，Harmony theta 2 恰好擅长此事；
  (c) PCR comparison 对非线性潜空间不公平，单项拉开了 scVI 的批次分；
  (d) 子集排除恶性细胞，最难、最依赖整合的部分没评；
  (e) 输入不对等（原始计数 vs decontX）与 scVI 只按来源建模批次；
  (f) 无重复与置信区间，0.01–0.04 的差可能落在噪声内。
  另外，主流文献本身也报告排序依任务而变（Tran 2020 推荐 Harmony 作为首选之一），并非真正矛盾。

## 建议（未执行）

1. 已冻结的 Harmony 图谱和下游结果不必为此重做：下游是单位级成分分析，已有的 R4 与原稿标签一致性、跨方法载荷余弦 0.98–1.00 等稳健性证据更直接。稿件措辞改为"与 scVI 相当、按既有冻结选择 Harmony"，不写"最优"。
2. 新图谱或扩队列：首选 scVI→scANVI（批次 = 样本/文库，source 与测序化学作为分类协变量），scArches 映射查询数据；Harmony(文库) 作敏感性。与 ICI 图谱 v2 的既有决定一致。
3. 若要一张经得起审稿的基准：用与嵌入无关的标签（作者标签修正 + CellTypist 共识）；批次 = 样本，并按癌种分层报告；恶性细胞单独评；只报未缩放分数并给出去 PCR 版；≥3 个种子 × 多个子样本的自助区间；加 scANVI（留出标签）、Scanorama、sysVI；补下游任务指标（单位级状态比例的跨方法一致性）。

## 修改的文件

- 新增本日志。

## 验证

- `bash scripts/validate_repository.sh`（结果见提交记录）。

## 未验证内容

- 服务器上的作业是否全部成功结束、`Integration_scIB_summary` 图使用的是哪种缩放、HVG 是否按批次选择。

## 建议 commit message

`Review integration_benchmark_20261213 scIB evaluation (2026-12-18)`
