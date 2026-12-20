# atlas31 CD8 状态（计划 A，v2f，2026-12-20）

规则：[cd8_rules.json](../scripts/atlas31_hierarchy_v2/cd8_states/cd8_rules.json)，运行前已提交（4e16c060），运行后未改动（取回后比对一致）。计划见 [后续计划 A](../docs/ATLAS31_HIERARCHY_NEXT_PLAN_20261220.md)，下游用法见 [ADR-0005](../decisions/ADR-0005-atlas31-hierarchy-downstream-use.md)。
服务器：`${PANCANCER_DATA4}/atlas31_hierarchy_v2_20261220/cd8_states/`（即 v2f），v2e 保留不动。Slurm：counts 29037，adjudicate 29038，verify 29039，validate 29040，全部 PASS。汇总表：[inventories/analysis/2026-12-20/atlas31_cd8_states](../inventories/analysis/2026-12-20/atlas31_cd8_states/)。

## 做了什么
- 所有 TNK 路由细胞（1,361,289 个）取 58 个基因的原始计数，打 7 个 CD8 身份面板和 10 个状态程序的分数。测到的基因不足 60% 时记缺失。分数写入 v2f 主表的 CD8score.* 与 TNKstate.* 列。
- CD8 分支成员和第一轮的网格保持不变，只把身份面板换成 Naive_Tcm、Tem_GZMK、Temra_CX3CR1、Trm_ZNF683、Tex_HAVCR2、Tpex_like、MAIT_like，后两个最多中置信。命名、分级、选方案、投票和细胞门控都沿用 v2d 的代码。
- 父类门控改动：CD8 子类不再要求 TNK.CD8_T 父类先通过；只有当 TNK 把这个细胞判为其他身份时，才标为冲突。

## 结果（已观察事实）
- 三个尺度候选中，只有 PCA3000 k50 r0.8 合格（J 0.75，稳定簇比例 0.91）。PCA2000 r0.2 的 J 为 0.72，Harmony4000 r2.0 的 J 为 0.71、稳定簇比例 0.74，都不合格。
- 选中方案的 11 个簇：
  - 簇 2 为 Tex_HAVCR2，high（J 0.89，3 个其他方法复现，45 个来源）；
  - 簇 4 为 Tex_HAVCR2，medium；
  - 簇 3、5 为 Tem_GZMK，medium；
  - 其余 6 个簇命名不出，其中 4 个只来自 2–6 个来源。
- 不合格的 Harmony4000 r2.0（19 簇）能命名 Temra_CX3CR1（J 0.95，high）、Tex_HAVCR2（J 0.95，high）、Trm_ZNF683、Naive_Tcm、Tem_GZMK，但整个方案的稳定性不达标，按规则不用。
- 逐细胞：
  - CD8.Tem_GZMK medium 45,914（54 来源、27 癌种）；
  - CD8.Tex_HAVCR2 high 6,229（58 来源、30 癌种）、medium 17,084；
  - 合计 69,227 个，v2e 的 CD8.Tem（通用 CD8 面板）为 260,278 个。
- 拒识原因：unnamed_cluster 230,990、panel_conflict 140,319、lineage_gate（TCR/CD3 检出 <2）72,863、weak_vote 43,008、branch_conflict 0。
- 父类门控改动只让 4,141 个原先被父类挡住的细胞得到 CD8 子类。
- TNK 路由合计：high 148,886、medium 510,547、父类 520,719（v2e 为 524,860）。非 QC 中只到区室一级 “TNK” 的细胞从 524,860 降到 520,719。
- 状态分数中位数（按最终标签）：
  - Exhaustion：Tex_HAVCR2 1.23，Tem_GZMK 0.24，CD4.Helper_CXCL13 0.81；
  - Effector_memory：Tem_GZMK 1.23，Tex_HAVCR2 0.42；
  - Progenitor：CD4.Naive_Tcm 1.36，两类 CD8 为 0–0.22。
- 留出切分配对检验：1,274 项中 180 项达到标记标准。自身面板的方向检查：
  - Tex 簇 4 的 6/6 个面板基因上调；
  - Tex 簇 2 为 0/6（它的近邻之一就是簇 4，也是 Tex）；
  - Tem 簇 3 为 1/4，簇 5 为 0/4。
- 来源留出（1,211 个细胞投射到冻结 PCA，簇数对齐到 11–12）：簇级 ARI 0.25，名称级 Jaccard 为 Tem 0.43、Tex 0.42。
- 校验通过：行号唯一、L2 未变、父子守恒（CD8 按新门控检查）、QC 与路由敏感细胞不进入 high/medium、每个拒识都有原因、非 TNK 行无变化。

## 解释
- 在合格的分辨率上，CD8 的簇结构只能稳定区分耗竭（Tex）和 GZMK 效应记忆（Tem）两极。Temra、Trm、初始/中央记忆的簇只在更细、不稳定的方案里出现。
- v2e 的 CD8.Tem 是通用 CD8 面板的产物，实际只表示“CD8 T 细胞”。v2f 把其中没有特异状态证据的细胞放回 TNK.CD8_T 父类，标签数变少，但含义更准。
- 这和 ADR-0005 第 2 条一致：CD8 的功能差异应当用连续状态分数（TNKstate.Exhaustion、Progenitor、Residency、Cytotoxic_TEMRA 等），而不是用子类比例。
- 父类门控改动收回的细胞很少（4,141）。TNK 区室一级的 52 万个细胞主要卡在 TNK 父类本身（panel_conflict、lineage_gate、weak_vote），不在 CD8 子类这一层。

## 未做 / 限制
- CD8 分支成员仍按第一轮定义，依赖 CCL5/CST7/GZMK/CD8A/CD8B。初始 CD8 和部分耗竭 CD8 可能留在 TNK 父类里。
- 网格只用了第一轮的一个随机种子和三个尺度候选；没有为新面板重选 HVG 或重新聚类。
- 没有 V(D)J，Tpex 与 MAIT 都没有命名。
- v2f 是否取代 v2e 作为主表，待用户决定。
