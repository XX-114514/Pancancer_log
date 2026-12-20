# atlas31：v2e1 主表补列与 L3 主流命名层启动（2026-12-20）

决策依据：[ADR-0006](../decisions/ADR-0006-atlas31-l3-mainstream-annotation.md)、[ADR-0007](../decisions/ADR-0007-atlas31-v2e1-l3-evidence-tier-v3-deferred.md)。

## v2e1（ADR-0007 A1/A2）
- 内容：v2e 主表加上 v2f 的 17 个连续分数列（CD8score.* 7 个，TNKstate.* 10 个）。标签列一列不改。
- 校验：PASS。行数 2,776,289，row 唯一且与 v2f 逐行对齐；v2e 的 115 列逐列完全相同；新表共 132 列。
- 新列只覆盖 TNK 路由：TNK 缺失率 0，其余路由全部缺失。见 [缺失率表](../inventories/analysis/2026-12-20/atlas31_v2e1/v2e1_new_column_missing_by_route.tsv)。
- 脚本：[build_v2e1.py](../scripts/atlas31_hierarchy_v2/v2e1/build_v2e1.py)。
- A2，选型失效案例：v2f（以及 v2d）的 CD8 选型是 PCA3000 r0.8。主表中 11 个 CD8 簇有 4 个最大单一来源占比 ≥0.5：
  - 0.99：653 个细胞，7 个来源；
  - 0.96：872 个细胞，5 个来源；
  - 0.73：2,906 个细胞；
  - 0.52：1,203 个细胞。

  其余 7 个簇在 0.11–0.37 之间。见 [逐簇表](../inventories/analysis/2026-12-20/atlas31_v2e1/v2f_cd8_cluster_source_share.tsv)。v2f 的 CD8 标签因此不进入主表。

## L3 主流命名层：启动
- 分组：10 个亚谱系，排除所有 QC_* 的 L2 标签。
  - Myeloid、B/Plasma、Stroma 按 L2 标签分组：MonoMac、DC、Gran、B、Plasma、FibMural、EC。
  - TNK 分成 CD4T、CD8T、NKILC：
    1. 按 L2 TNK Harmony res-3.0 的簇分配，32 个簇按谱系基因检出率人工判定；
    2. 混合簇里的细胞按单细胞表达分配（只有 CD8A/CD8B → CD8T；只有 CD4/CD40LG → CD4T；TCR 检出少于 2 个且有 KLRF1 或 TRDC/TRGC1 → NKILC）；
    3. 其余细胞取 Harmony 空间 15 个近邻的多数。
- TNK 非 QC 细胞分组结果：CD4T 495,063；CD8T 563,486；NKILC 121,603。

  | 分配方式 | CD4T | CD8T | NKILC |
  |---|---:|---:|---:|
  | 簇 | 395,617 | 404,349 | 100,001 |
  | 单细胞表达 | 48,323 | 108,492 | 11,969 |
  | 近邻 | 51,123 | 50,645 | 9,633 |

  L2 标签 NK_CD16_CD8Temra 有 38,268 个细胞分进 CD8T（CD8A/B 阳性的 Temra），54,269 个分进 NKILC。
- 其余组：MonoMac 434,655；Gran 80,719；B 195,979；Plasma 118,568。DC、FibMural、EC 见下一轮记录。
- 流程：每组在全部细胞上做 HVG（沿用 L2 的基因空间，只排除技术基因）→ PCA 35 → Harmony（按 source_chem）→ Leiden（k=30，分辨率 0.4/0.8/1.2/1.6/2.0/3.0）→ 簇×来源伪批量 → 标记基因（与最近簇、与其余簇比较），附组成、CellTypist、L2 标签和面板分数。
- 第一次提交时 assign3.py 把分组表写到了作业工作目录，导致 extract 失败。已改为写入 L3 目录，挪回文件后从 extract 重新提交。分组结果不变。
- 不确定度脚本 [uncertainty3.py](../scripts/atlas31_l3_mainstream/uncertainty3.py) 已写好，在命名表确定后运行。它输出以下列，不作命名门槛：
  - 近邻一致性；
  - 按来源分组 5 折的来源外分类概率；
  - 置信度；
  - 状态（Cycling/ISG/Stress）。
- 脚本：[scripts/atlas31_l3_mainstream/](../scripts/atlas31_l3_mainstream/)。

## 下一步
聚类完成后，按 ADR-0007 第 2–3 节为每个簇命名（CD8T 先，MonoMac 次），命名表交用户复核。
