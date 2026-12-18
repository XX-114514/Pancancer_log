# ADR-0005：2026-12 重新注释的整合方法定为 BBKNN

- 日期：2026-12-17（用户指示；记录于 2026-12-17 23:58 UTC ／ 2026-12-18 07:58 UTC+8）
- 状态：Accepted（方法选择）；参数与上游输入待服务器核对后补记
- 来源：用户在本会话明确指定“确定 BBKNN 为重新注释的整合方法”，依据为同日另一 GPT/Codex 会话的任务。该会话内容本仓库未收录，本记录未见原文。

## 背景（已观察，仓库内证据）

- 2026-12-17 服务器上正在重做上游预注释：`Project_v3/preannotation_v3_20261217_b`、`preannotation_v31_1217`（见[存储清理记录](../inventories/analysis/2026-12-17/server_storage_cleanup_v1/README.md)）。其脚本、输入清单和产物本仓库尚未登记。
- 7 月 v3 全量整合中，Harmony/BBKNN/scVI 三者 scIB 100k 总分 0.616/0.200/0.796，全图 iLISI 0.0156/0.2175/0.0021；证据注释当时已选 BBKNN 图（[方法](../methods/project-v3-unified-workflow.md)）。BBKNN 不是全指标最优。
- 11 月 TME v2 去批次比较中 BBKNN 被评为“过度混合”，当时选 Harmony（[方法](../methods/tme-annotation-v2-lodi-workflow-20261105.md)）。本决定与该旧结论存在张力，保留不删。

## 决定

2026-12 重新注释（基于 12-17 重做的上游对象）使用 BBKNN 来源平衡近邻图，UMAP 与 Leiden 必须消费该图。

## 约束与后果

1. 运行记录须写明：batch 键、每批近邻数、有效批次数、trim、PCA 来源与维数、实际度数、Leiden 分辨率、UMAP 范围、随机种子（沿用 [CM02 基线](../methods/CM02-original9-integration-baseline-20261029.md) 的记录要求）。
2. 因 11 月记录有过度混合问题，须在同一 PCA 上保留 Harmony 或未校正图作对照，报告来源近邻比例和细类内分离；稀有/来源特异类型（如 B/浆细胞）单独检查。
3. BBKNN 只给图，不提供新来源映射接口；需要映射时另行说明。
4. 不覆盖既有 V7/V5 标签与历史 CM 编号。
