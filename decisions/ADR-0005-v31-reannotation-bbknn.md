# ADR-0005：v3.1 重新注释采用 BBKNN 平衡邻居

- 状态：已决定（用户，2026-12-18）；执行待批准。**同日补充：全量复测（full318）显示 BBKNN 会让局限于少数来源的谱系的邻居纯度崩溃，方案待用户复议**（见文末）
- 记录时间：2026-12-18T01:05Z（UTC+8 09:05）

## 背景

v3.1 泛癌重新注释（服务器项目目录 `preannotation_v31_1217`，正式输入 `primary_v31/accepted.tsv`，1,139 单元、4,749,576 细胞）先后做过两轮整合方法比较：

1. `atlas31/benchmark.py` 的预设规则：宏平均一致率比 PCA 低 0.025 以上即淘汰，其余按来源混合度排序，BBKNN 只参加图比较。结果写入 `atlas31/choice` 的是 **PCA**。BBKNN 的混合度最高（0.908），但宏平均一致率只有 0.591（PCA 为 0.752）。
2. `scib31` 的 scIB 子集复测（6 个配置，77,139 个锚点，66 个来源）：总分 PCA 0.800、BBKNN（trim=30）0.606、ComBat 0.555、BBKNN 0.553、Harmony_source 0.524、Harmony_unit 0.165。只有把 Leiden 分辨率固定在 ≥0.8 时，BBKNN（trim=30）才排第一。图复核发现 BBKNN 的图过密（平均度 234，最大度 14,555），复测文档要求"部署前复核高连接节点及跨谱系连接"。

## 决定

用户基于此前一轮 GPT 任务，指定 BBKNN 作为 v3.1 重新注释的整合方法。

## 实施方式

在不重新拟合 PCA、不改判定规则的前提下，把跨单元锚点投票换成 BBKNN 平衡邻居（每个来源 2 个，再按距离保留最近 25 个），实现见 [scripts/preannotation_v31_bbknn_v1](../scripts/preannotation_v31_bbknn_v1/README.md)。atlas31 原有结果只读，新结果写入隔离目录。投票只从查询细胞一侧取邻居，不受高入度枢纽影响；全图谱 BBKNN 聚类和 UMAP 另立阶段，并处理枢纽问题。

## 后果与边界

- 上述两轮基准测试都不支持"BBKNN 更优"。这是方案选择，不是基准测试的结论；后续记录应如实写明。
- BBKNN 强制每个来源都提供邻居。某个来源缺少某类细胞时，仍会被迫提供一个较远的邻居，可能把稀有谱系拉向常见谱系。按距离保留最近 25 个、再按距离倒数加权，只能部分缓解。两版标签的差异需要按谱系和来源复核。
- 判定规则、CellTypist 证据和标志面板不变，所以两版的差异只来自投票邻居；这一点由逐单元回归检查保证。

## 2026-12-18 补充：全量复测（full318）

- 全量 475 万细胞的比较中，总分 PCA 0.800 > scVI 0.445 > BBKNN 0.284 > Harmony 0.154；依次去掉每一项指标，第一仍是 PCA。
- 在全量 BBKNN 图上，局限于少数来源的谱系的邻居同类纯度大幅下降：Melanocytic 0.20（PCA 0.996），Glial 0.08（0.92），Hepatocyte 0.14（0.93），Neuroendocrine 0.11（0.83）。各来源都有的免疫和基质谱系基本持平。
- 本方案的平衡投票沿用同一机制，预计在这些谱系上同样失效（未运行验证）。证据详见 [任务日志](../logs/codex/2026/2026-12-18_v31-bbknn-reannotation.md)。是否继续采用、限定范围或改回 PCA，由用户决定。

## 2026-12-19 补充：全量 BBKNN 投票重新注释结果

- 全量作业 28752/28753 完成。回归检查 1,139/1,139 个单元通过；总体标签一致率 97.6%；Unknown 增加 76,454 个细胞（+14.7%）。
- 上面"预计同样失效"的判断得到部分证实：Glial 少了 46%、Neuroendocrine 少了 36%、Hepatocyte 少了 12%，减少的细胞都变成 Unknown。Melanocytic 只少 5%，上皮基本不变；各来源都有的免疫、基质和内皮谱系保留 0.96–0.999。详见[运行记录](../runs/20261218_v31_bbknn_reannotation_v1.md)。
- CoVarNet 自己的基准测试复算显示，BBKNN 排名领先主要来自计分方式，而且他们在细分时排除了上皮细胞，见[文献对照](../docs/BBKNN_LITERATURE_COMPARISON_20261218.md)。
- 仍待用户决定：全部采用 BBKNN 版本、改回 PCA 版本，或采用混合方案（共享区室用 BBKNN 投票，组织特异谱系沿用 PCA）。

## 2026-12-19 补充：分层架构讨论稿

用户提出分层整合架构，记录为 [ADR-0006](ADR-0006-layered-integration-architecture.md)（讨论中）。若采用，本 ADR 的"BBKNN 作为唯一重新注释方法"将被取代，BBKNN 投票改作证据或复核标记之一。

## 2026-12-19 更正：full318 / scib31 的总分是 min-max 缩放值

本文引用的 full318 "PCA 0.800 > scVI 0.445 > BBKNN 0.284 > Harmony 0.154" 和 scib31 的总分，都是在候选方法之间做了 min-max 缩放的分数。同一张表的不缩放平均是：BBKNN（trim 30）0.744、PCA 0.736、scVI 0.705、Harmony 0.691；scib31 中默认 BBKNN 0.758 最高，Harmony（单位）0.645 最低。所以不能说 PCA 总分大幅领先：PCA 在 NMI、ARI、cLISI 上领先，BBKNN 只在 iLISI 上领先。逐谱系纯度的结论不变，并已在原始计数 V2 中重复。详见[最终方案 §1](../docs/V31_FINAL_LAYERED_INTEGRATION_SCHEME_20261219.md)。

本 ADR 已由 [ADR-0006](ADR-0006-layered-integration-architecture.md) 的最终方案取代（待用户确认）。
