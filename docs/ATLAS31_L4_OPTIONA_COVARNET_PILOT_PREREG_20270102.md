# Atlas31 L4 方式 A（确定性合并收敛）CoVarNet 对比试点：执行规则（2027-01-02）

- **性质：** 按 G-11 在运行任何方式 A 节点拟合之前写定并冻结。运行后只修代码错误；若规则本身有误，保留并报告两版，改动标为 post hoc。
- **不是盲法：** 写规则前已看过同一批细胞在 Atlas31 L4 v1.4 上 `identity`（50 节点）、`state`（47 节点）和 `cluster`（133 节点）的 CoVarNet 与覆盖率结果，也看过 136 个主分析簇的证据表。**没有看过**任何方式 A 合并节点的矩阵分布、选秩或拟合结果。
- **依据与读过的护栏卡片：** [ADR-0005](../decisions/ADR-0005-atlas31-hierarchy-downstream-use.md)、[ADR-0009](../decisions/ADR-0009-atlas31-l4-v14.md)、[v1.4 发布说明](../releases/atlas31_L4_v1.4/README.md)、[v1.4 下游执行规则](ATLAS31_V14_DOWNSTREAM_PREREG_20261222.md)、[13 CM P0a 覆盖率审计](../runs/20261230_atlas31_13cm_p0a.md)。本次已核对 `GUARDRAILS.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`。
- **目的：** 检验在不重新聚类、不改动底层 159 簇分区的前提下，将 L4 v1.4 的 136 个主分析簇通过确定性多对一合并收敛为 **69 个核心节点**（外加 6 个显式应激隔离节点与 5 个显式未定/待核节点，合计 80 个全覆盖节点）后，能否缓解原有 `identity` 覆盖率残缺（60.6%）与 `cluster` 过碎稀疏（10/13 CM 在 ≥20 细胞口径下核心共同覆盖为 0）的问题，从而为后续是否正式升级注释版本或开展局部重聚提供证据依据。

---

## 1. 冻结输入与映射表（只读，不覆盖已有目录）

- **上游主表（只读引用，G-03）：** `${PANCANCER_ROOT}/atlas31_v14_downstream_20261222/master_v14_private.pkl` 与 `units_private.tsv`（2,375,295 行；v1.4 主分析准入 136 簇 / 2,333,627 细胞；逐细胞元数据匹配交集 `admit == True` 共 2,152,883 细胞，1,128 单元）。
- **逻辑运行目录（新建，G-03）：** `${RUN_ROOT}/20270102_atlas31_optionA_covarnet_pilot_v1`。
- **冻结映射表：** [atlas31_l4_optionA_mapping_20270102.tsv](tables/atlas31_l4_optionA_mapping_20270102.tsv)（SHA256：`7cec867bfb97244a72489a6d639d4b06652e0e6463e60d4576237b6302ef4c91`）。
  - 逐簇一对一检查：136/136 个 `l4_main_analysis == 1` 簇全部映射，23 个原排除簇继续维持排除。
  - 三层节点归属（用户 2027-01-02 审定）：
    - **`core`（69 节点，2,024,505 细胞，86.8%）**：核心生物身份与关键功能状态节点（保留 `CD4T_Treg_Resting` + `CD4T_Treg_Activated`、`CD8T_Tm_IL7R_CXCR5` + `CD8T_Tem_GZMK`、`Mac_SPP1` + `Mac_Hypoxia`、`DC_C1Qhigh`；合并 `EC_Venous_SELE` 入 `EC_Venous`；合并 4 个单次 Harmony 分区 `TexLike` 为 `CD8T_Tex`；合并各谱系 S/G2M 周期拆分；合并 `B_7+B_8`、`Plasma_0+Plasma_1`、`DC_7+DC_11` 等已知过细分与审计瑕疵簇）。
    - **`stress_quarantine`（6 节点，190,864 细胞，8.2%）**：`B_Stress`、`CD4T_Stress`、`CD8T_Stress`、`DC_Stress`、`MonoMac_Stress_IEG`、`Plasma_Stress`。
    - **`unresolved_review`（5 节点，118,258 细胞，5.1%）**：`B_Unresolved`、`CD4T_CrossLineage_Review`、`CD8T_Unresolved`、`NKILC_Unresolved_TrmGdT`、`FibMural_Unresolved_CCL21`。
- **冻结 CoVarNet 代码（原样复制并校验 SHA256 与 2026-12-22 一致）：**
  - `author_CoVarNet_e59b314.R` (`a5674fe7bc12985baedabeb8780658dcdce99323b13a1d60942a8916f183fbe5`)
  - `rank.R` (`48f91b3df81d3f1f26bfa03782c6179afe3659deb3379614c76e4a6a2c441c99`)
  - `assemble.R` (`41d8b66da60ba0c8a0f8886a7bdde6e16996cef4a89b17f1b9f946caf6b79286`)
  - `refit.R` (`19bf717fdf9097e1f705b1b21555a64cb2c60636920159dda5b23a789b724549`)
  - `loso.R` (`06c198daf5530aea1ca15f0f00e42d9649c27609163f90837b1b3729d13c1f71`)
  - `null.R` (`55e49680b7ea7a04bf13f5a3004a7066e87d6825c80ff99f23b864b265b71fee`)
  - `gate.py` (`34a7365b52e9b837c6cbccdbf64af15018654974d4121ccabd67d746bd4f1f6d`)

---

## 2. 两套对比设计（与 v1.4 严格同分母、同门槛、同拟合规则）

| 设计名 | 分子节点数 | 角色 | 分母与单元门槛 |
|---|---:|---|---|
| **`optionA_core69`** | 69 | **主对比设计**（剔除应激与未定簇进入分子） | 同一单元、同一 `group` 内全部 136 簇准入细胞（`admit == True`）；`thr = 20`；不二次归一化 |
| **`optionA_all80`** | 80 | **拆解对照设计**（全部 80 个全覆盖节点进入分子） | 同上（用于区分“合并降维”与“隔离应激/未定”各自的效应） |

- 缺失处理与 v1.4 完全一致：某 `group` 细胞数 `< 20` 时该单元在该 `group` 记缺失并存 `measured.tsv`；输入 nsNMF 前缺失填 0，保留 `ok.any()` 的全部单元（预期与 v1.4 一致为 1,084 单元 / 64 来源）。
- 额外校验：每个节点在有效单元中存在方差（`max > min`）；各 `group` 分子比例之和 ≤ `1 + 1e-9`；逐谱系报告分子覆盖率。

---

## 3. CoVarNet 拟合与四重门控（与 2026-12-22 v1.4 第 3 节零改动对齐）

- **选秩扫描**：`K = 2..20`，nsNMF，每 K 30 个起点，种子 `20261220 + K`，`maxIter = 2000`，同款 `fast_connectivity` 早停。
- **选秩规则**：论文规则 `ρ(k−2) < ρ(k−1) < ρ(k) > ρ(k+1)`，取合格秩中 cophenetic 最高者（并列取较小 K，与 `assemble.R` 逐字节一致）；若无合格秩，直接记为 `NO_ADMISSIBLE_RANK`，不强行指定 K。
- **四重门控（全部通过才判 `pass_all == True`）**：
  1. `g1_seed`：3 次重拟合 `seed_cosine_min >= 0.90` 且前 15 成员重叠 `seed_overlap_min >= 12`；
  2. `g2_coverage`：模块活性与 `measured.tsv` 前 5 个 SVD 主成分 `max_abs_cov_rho < 0.40`；
  3. `g3_loso`：64 次留一来源（10 起点）前 15 成员复现率中位数 `loso_median >= 0.80`；
  4. `g4_perm`：200 次来源内保持覆盖掩码重拟合置换（10 起点）跨谱系均 r 的 `maxT_p < 0.05`（下限 `1/201`）。
- **网络拓扑**：同步产出 `r > 0.2 & FDR < 0.05`（主）和 `r > 0.5 & FDR < 0.05`（敏感性）。作者内置连接性置换不作证据（G-14）。

---

## 4. 预设对照诊断指标（不改四门判定，用于对比新旧粒度）

在四门结果产出后，对 `optionA_core69`、`optionA_all80` 与既有 v1.4 的 `identity`（50 节点）、`state`（47 节点）、`cluster`（133 节点）执行统一口径的对照诊断：

1. **单元级覆盖率对比（对齐 `13cm_p0a`）**：
   - 对每个 CM 的 top-15 成员以及核心成员（权重 `>= 0.01`），计算在 1,084 单元中：
     - 单成员细胞数 `>= 20` 的单元数（中位数与最小值）；
     - 同一单元内**全部核心成员同时 `>= 20` 细胞**、同时 `>= 5` 细胞、同时 `> 0` 细胞的单元数（直接对照旧 `cluster` 13 CM 中 10/13 在 `>= 20` 口径下为 0 的短板）。
2. **有效谱系与非零权重共变诊断**：
   - 对每个过门模块报告权重 `>= 0.01` 成员数、涉及的有效谱系数（是否局限于纯 T/NK 内部）、以及权重 `>= 0.01` 成员跨谱系均值 r（仅作描述，不替代 `maxT_p`）。
3. **与 v1.4 三视图模块的活性对应**：
   - 计算新模块与旧 `identity`(9)、`state`(10)、`cluster`(13) 模块在共同 1,084 单元上的来源内中心化 Spearman ρ，定位旧核心生态（ISG、Mac–CAF、EC–Mye、血管、T 活化/耗竭、外周血/应激）的保留、增强或消解情况。

---

## 5. 预设停止与后续决策规则

- **支持推进方式 A 升级**：`optionA_core69` 存在合格秩，至少 1 个跨大类（非纯 T/NK、非应激主导）模块通过全部四重门控，且单元共同覆盖率显著改善于旧 `cluster` 13 CM → 进入下一步独立实质细胞混杂排查与版本化评审，再决定是否替换主注释及重跑 Visium / 恶性 MP 耦合。
- **不全面替换 / 转评估局部重聚**：若 `optionA_core69` 判 `NO_ADMISSIBLE_RANK`，或通过四门的跨大类模块数量与质量均不优于旧 v1.4，或覆盖率问题仍被 `NKILC`/`CD4T` 隔离桶主导 → 停止全面替换，保留 v1.4 或仅对问题谱系评估局部重聚方案。
- **禁止事后抢救（G-11）**：不得在看过本次结果后更改 K、放宽 0.40/0.80/0.90/0.05 门控或删来源重判。
