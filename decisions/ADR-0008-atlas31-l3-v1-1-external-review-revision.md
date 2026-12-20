# ADR-0008：atlas31 L3 v1.1，外部复核后的事后修订

- 日期：2026-12-20（UTC+8）
- 状态：accepted（用户在会话中确认“按方案生成 v1.1”，Claude 整理）
- 关系：修订 [ADR-0006](ADR-0006-atlas31-l3-mainstream-annotation.md) 下已接受的 L3 名称（[主表记录](../runs/20261220_atlas31_main_table_v2e1_l3.md)）；继承 [ADR-0005](ADR-0005-atlas31-hierarchy-downstream-use.md) 第 5 条的事后修订写法（新旧都保留并报告）。
- 动机（如实记录）：这是看过 L3 结果之后的修订，不是事前登记。触发它的是 Codex 对 148 个 L3 名称的复核。Claude 在 L3 主表上逐项复算了 Codex 的数字，全部吻合；在此基础上，部分采纳、部分不采纳。

## 0. 不改什么
- 已接受的 `l3_name` 及其余 L3 列不改，v2e1 的列也不改。
- 新输出写新目录 `atlas31_l3_v1_1_20261220`，不覆盖 L3 运行目录。
- 本文写定的规则在运行前提交；运行后只修代码错误。

## 1. 改名（l3_name_v1_1）
| 原名 | v1.1 名 | 依据（阳性比例） |
|---|---|---|
| Plasma_IgG | Plasma_c0 | 没有特异基因。逐细胞同型为 IgG 20,132、IgA 7,231；5,729 个 IgA 细胞是 High。同型以逐细胞 `isotype` 列为准 |
| CD4_CD8mix_ZNF683 | T_CD8like_ZNF683 | CD8B 81.9%、CD8A 75.6%、CD4 3.2%，排斥标记 80.2%；簇级谱系记为 CD8 |
| CD4_Tm_ANXA1_CD8mix | CD4_Tm_ANXA1 | CD4 28.2%，与 CD4_Tn_TCF7（28.7%）相当；v2e 父级 CD4 占 42%、CD8 占 3%。混入的 CD8 细胞由逐细胞谱系处理 |
| CD8_Tn_CCR7 | T_Tn_Tcm_CCR7 | v2e 父级为 CD4 的占 26.8%；CD4 检出 5.8%，介于 CD4 初始簇（28.7%）与 CD8 平均（2.5%）之间 |
| CD8_Tpex_XCL1 | CD8_Tex_XCL1 | 不满足 ADR-0007 第 3 节自己写的 Tpex_like 依据：TCF7 与 PDCD1 共检只有 4.2%（初始簇 2.4%）；TCF7 12.5%，与 CD8 平均 12.7% 相同；HAVCR2 42%、TOX 46% |
| gdT_Vd1_ZNF683 | gdT_like_ZNF683 | TRDV1 1.8%，接近 NK 背景（0.6%）。3' 数据测 V 区基因本来就困难，所以不否定 γδT，只是不支持 Vδ 链型 |
| gdT_Vd2_CD160 | gdT_like_CD160 | TRDV2 0.19%；TRGV9 16.5%（NK 为 5.6–6.9%），支持力度弱 |

**不采纳的意见：**
- **CD8_MAIT_SLC4A10 保留原名。** TRAV1-2 26.6%（其他 CD8 簇 1–4%），SLC4A10 33.9%（≤0.5%），ZBTB16 29.9%（0.5–3.5%）。CD8A 71%、CD8B 25%，符合 CD8αα 表型。
- **CD4_Tm_ANXA1_CD8mix 不隔离**，理由见上表。

## 2. 逐细胞谱系（l3_lineage，只用于 CD4T 和 CD8T 组）
取值为 CD4、CD8 或 unresolved，按顺序判定：
1. v2e 的 `parent_label` 是 TNK.CD4_T 或 TNK.CD8_T 时，直接沿用。
2. 否则看计数。阈值沿用 ADR-0007 E2 的排斥规则，不另设新阈值：
   - CD4 或 FOXP3 ≥2 个 UMI，且 CD8A、CD8B 均为 0 → CD4；
   - CD8A 或 CD8B ≥2 个 UMI，且 CD4、FOXP3 均为 0 → CD8。

   “为 0”要求该基因在这个单元里测到；没测到就不能当作阴性。
3. 都不满足时，用簇级默认：
   - CD4T 组为 CD4，其中 T_CD8like_ZNF683 为 CD8；
   - CD8T 组为 CD8，其中 T_Tn_Tcm_CCR7 为 unresolved。

CD4/CD8 比例按 `l3_lineage` 计算，unresolved 单列，不摊分。NKILC 组（含 gdT_like、NKT_like）的 `l3_lineage` 为空。

## 3. 问题标签（l3_review_flag、l3_main_analysis）
`l3_review_flag` 的取值：
- **doublet_like**，共 11 个标签：CD4_EpiMix_KRT14、NK_EpiMix_KRT17、Macro_HepMix_singlesource、DC_Mix_PDGFRB、DC_Tdoublet_CD3D、Gran_MacMix_CSF1R、Gran_Tdoublet_CD3D、B_MyeMix_S100A8、B_StromaMix_singlesource、Fib_Tdoublet_NKG7、EC_MuralMix_PDGFRB；
- **unresolved**：CD4_Unresolved_singlesource；
- **singlesource**：其余 8 个名称带 `_singlesource` 的标签；
- 其余为空。

`l3_main_analysis`：doublet_like 和 unresolved 为 False，其余为 True。

**用户决定（改变主表记录里的原用法）：** 亚型比例的主分析默认排除 `l3_main_analysis == False` 的细胞，分子和分母都排除；把它们加回去作为敏感性分析。singlesource 标签照旧保留，在表中注明。

**说明：** `l3_confidence` 只衡量近邻一致性和来源外可预测性，不衡量纯度。边界清楚的双细胞簇也会得 High，所以 High 不能当作纯亚型的证据。

## 4. 校验（全部通过才写出）
- 行数和 row 不变；原主表 141 列逐列相同。
- 只有第 1 节列出的 7 个名称被改名，每个改名前后的细胞数相等，新名称与已有名称不重名。
- CD4T、CD8T 组的每个细胞都有 `l3_lineage`，其他行为空。
- `l3_review_flag` 覆盖的标签和细胞数与第 3 节一致。

## 5. revision_1：谱系冲突时以计数为准（事后，2026-12-20）
- **状态：** accepted。用户在看过冲突检查后确认“以计数为准”。
- **原因：** v1.1 运行后发现，9,967 个细胞的 v2e 父级与 UMI 计数直接矛盾。检查结果：
  1. v2e 父级先按 25 近邻对簇名投票，再用面板分数核对。CD4_T 面板含 IL7R、LTB、MAL，这几个基因初始 CD8 细胞也高表达；CD8_T 面板含 CCL5、CST7、GZMK，是效应细胞基因。因此初始 CD8 细胞会被判成 CD4，效应 CD4 细胞会被判成 CD8。
  2. 拿独立的 CD4 标记 CD40LG 检验 T_Tn_Tcm_CCR7 中“父级 CD4、计数像 CD8”的 3,206 个细胞：CD40LG 检出 1.2%，同簇干净 CD8 为 1.1%，干净 CD4 为 55%。T_CD8like_ZNF683 中的同类细胞为 4.9%，干净 CD8 为 8.5%。
- **新规则：** 判定顺序改为：计数（阈值同第 2 节）> v2e 父级 > 簇级默认。
- **输出：** 新增 `l3_lineage_r1`，以旁表形式保存（row 对应 l3_lineage_r1），不另存一份主表。v1.1 的 `l3_lineage` 不改。
- **校验：** 改变的细胞正好是 9,967 个，且全部由计数决定。
- **已知局限：** 没有 CD4/CD8 计数证据的细胞仍沿用父级，第 1 点所说的面板偏差在这些细胞里无法纠正。parent_label 一级的 CD4/CD8 比例同样受这个偏差影响。
