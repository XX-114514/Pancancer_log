# Atlas31 L4 v1.4｜WS1 湿实验前定向审计与 ISG 亚轴拆分预登记方案（2026-12-23）

- **状态**：预登记（运行前提交，遵循 G-11）。运行后仅修代码实现错误；规则变更须另版保留并标明 post hoc。
- **已读卡片**：`GUARDRAILS.md`、`gene-space.md`、`annotation.md`、`modules.md`、`stats.md`、`server.md`。
- **上游**：[跨癌种状态共变复核](../runs/20261223_atlas31_panpairs.md)、[L4 v1.4 正式标签](../releases/atlas31_L4_v1.4/README.md)（ADR-0009）。
- **性质与解释边界**：目标簇与状态对均来自既有 Atlas31 v1.4 图谱的探索结果，因此本轮所有 p 值均是对既选集合的条件性复核，不构成独立发现。所有输出仅含聚合汇总表，不写患者级数据（G-30）。
- **目录隔离（G-03）**：只读复用 `${PANCANCER_ROOT}/atlas31_v14_downstream_20261222/` 与原始 HGNC 规范化矩阵（`${V31_ROOT}`，身份层 `atlas31_identity_20261220/v1`），全部新产物写至 `${PANCANCER_ROOT}/atlas31_v14_ws1_20261223/`。

## 0. 输入与基因空间约定（G-06、G-32、G-33、G-34）

- 细胞范围为 v1.4 泛癌主分析准入交集（2,152,883 细胞，1,084 个组成单元，64 个来源，来自 `master_v14_private.pkl` 与 `units_private.tsv`），按 `group` + `cluster` 匹配 `l4_name`。
- 全部 54 个审计基因在写方案前已核对均位于 16,048 HGNC 基因空间内（经 `atlas31_identity_20261220/v1` 规范化）。
- 单细胞检出率、表达均值与连续程序得分均严格使用文库测量掩码（`symbols(i)`）：某文库未测到某基因时，该文库细胞记为未测，不补零，从分子与分母中同时排除（G-33）。
- 患者分层关联沿用 `scripts/atlas31_v14/panpairs.py` 的统一口径：双谱系均 ≥20 准入细胞、按 `(oncotree, source, patient)` 对有效单元等权平均、层内 ≥5 患者键且双端有变异、每癌种 ≥15 患者键、层内 Spearman（并列平均秩）按 n−1 加权、癌种间等权、9,999 次层内置换双侧加一法 p 值。

## A. `Fib_MatrixCAFLike_CA9` 上皮混入、游离 RNA 与双细胞审计

`atlas31_L4_v1.4.tsv` 对 `Fib_MatrixCAFLike_CA9`（6,015 细胞，B 级）明确提示「查上皮混入」。在投入湿实验组织染色前先核实其是否为真实成纤维细胞状态。

- **固定基因面板**：
  - 上皮核心（2 基因）：`EPCAM`、`CDH1`。
  - 上皮扩展（7 基因）：`EPCAM`、`KRT8`、`KRT18`、`KRT19`、`CDH1`、`CLDN4`、`MUC1`。
  - 成纤维核心（6 基因）：`COL1A1`、`COL1A2`、`DCN`、`LUM`、`FAP`、`PDGFRA`（并报 `COL11A1`、`ACTA2`、`RGS5`）。
- **细胞级纯度定义（仅在对应基因已测细胞中计算）**：
  - `any_epi_core`：`EPCAM > 0` 或 `CDH1 > 0`（至少一个已测且 >0）；
  - `epi_panel_ge2`：7 个上皮扩展基因中 ≥2 个计数 >0；
  - `any_fib_core`：6 个成纤维核心基因中 ≥1 个计数 >0；
  - `fib_clean`：`any_fib_core` 且非 `any_epi_core` 且非 `epi_panel_ge2`；
  - `fib_strict`：`fib_clean` 且 `qc.tsv.gz` / `meta.pkl` 中 `scrub_high == False`、`high_contam == False`、`mixed == False`。
- **对比对象**：全量准入 `Fib_MatrixCAFLike_CA9` 对比其余全部准入 `FibMural` 簇（汇总与逐簇对照），同时报告 `scrub_score`（中位数、P90）、`scrub_high`、`high_contam`、`mixed`、中位 UMI、基因数与线粒体比例。
- **游离 RNA 核查**：在存在 ≥5 个 `Fib_MatrixCAFLike_CA9` 细胞且同文库实质细胞 ≥50（复用 `confound/parenchyma.npz` 与 `confound/libraries.tsv`）的单元中，分别检验 `Fib_MatrixCAFLike_CA9` 的平均 `CA9` `log1p-CP10K` 与上皮 UMI 占比，同该文库实质细胞 `CA9` / `EPCAM` `log1p-CP10K` 的来源内中心化 Spearman 相关（来源内置换 9,999 次，种子 `20261241`，两项 Holm 校正）。
- **清洗后 HYPO 共变敏感性**：分别仅以 `fib_clean` 和 `fib_strict` 细胞作为 `FibMural_Hypoxia` 分子，分母保持同单元全部准入 `FibMural` 细胞（G-06），重跑患者分层 Spearman 检验（种子 `20261242`、`20261243`，两项 Holm 校正）并按 G-47 报告共同检出构成与 `both_present`、`remove_00`、`detect20` 分支。
- **预设门控（决定是否推进 HYPO 湿实验）**：
  - **PASS**：准入 `Fib_MatrixCAFLike_CA9` 中 `fib_clean >= 0.70` 且 `any_epi_core <= 0.15`，且 `fib_clean` 口径下 HYPO 满足 Holm < 0.05、正向癌种比例 ≥75%、逐一剔除癌种后均值下限 >0。
  - **FAIL（暂停 HYPO 湿实验）**：`any_epi_core > 0.30` 或 `fib_clean < 0.50` 或 `fib_clean` 口径下 HYPO 的 Holm ≥ 0.05 或正向癌种比例 <75%。
  - **CAUTION**：介于上述两者之间，湿实验须采用 `Pan-CK` 阴性门控加胞内 RNA-ISH 确认，且报告清洗比例。

## B. 湿实验候选标志物灵敏度与特异度审计

`atlas31_L4_v1.4.tsv` 对 `MonoMac_SPP1MacLike_HILPDA` 标注「差异榜以 SLC2A1、BNIP3 为主，需补查 SPP1 表达」。在确定 mIF / RNA-ISH 面板前，在各自身谱系内量化候选标志对精确目标簇的分辨能力。

- **MonoMac 面板**（目标 = `MonoMac_SPP1MacLike_HILPDA`，负例 = 其余全部准入 `MonoMac` 簇；另单列 `MonoMac_LAMLike_CHIT1`、`MonoMac_LAMLike_LPL`、`MonoMac_Unresolved_SERPINB2`、`MonoMac_MacLike_CXCL5` 检出率）：
  - 单基因（12 个）：`HILPDA`、`SPP1`、`SLC2A1`、`BNIP3`、`VEGFA`、`ANGPTL4`、`ADM`、`NDRG1`、`LDHA`、`PGK1`、`ERO1A`、`PDK1`。
  - 预固定双基因组合（4 个）：`HILPDA|SLC2A1`、`HILPDA&SPP1`、`SLC2A1&BNIP3`、`SPP1&SLC2A1`（要求组合涉及基因在同细胞均已测）。
- **FibMural 面板**（目标 = `Fib_MatrixCAFLike_CA9`，负例 = 其余全部准入 `FibMural` 簇；另单列全部 `MatrixCAFLike` 与 `iCAFLike` 簇检出率）：
  - 单基因（11 个）：`CA9`、`HILPDA`、`SLC2A1`、`BNIP3`、`VEGFA`、`NDRG1`、`ANGPTL4`、`LDHA`、`PGK1`、`COL11A1`、`FAP`。
  - 预固定双基因组合（3 个）：`CA9&FAP`、`CA9&COL11A1`、`SLC2A1&BNIP3`。
- **评估指标**：掩码内检出率（TPR、FPR）、谱系内精确率（PPV）、F1、以及单细胞 `log1p-CP10K` 的全量 AUROC 与“目标簇 ≥5 细胞且负例 ≥5 细胞的来源”之中位 AUROC（并报来源数与最大单来源占比，G-18）。
- **描述性敏感性**：补充测试 `MonoMac_Hypoxia + MonoMac_Unresolved_SERPINB2` 对 `FibMural_Hypoxia` 的共变（种子 `20261248`），明确仅作描述，不更改 v1.4 正式节点定义。

## C. 非循环连续缺氧程序共变、不对称检出诊断与 BRCA 拆解

- **非循环连续缺氧得分（G-06 / ADR-0005）**：
  - 6 基因核心（严格排除 `CA9`、`HILPDA`、`SPP1`）：`SLC2A1`、`BNIP3`、`LDHA`、`PGK1`、`NDRG1`、`ADM`。
  - 4 基因严核心（同时排除 `SLC2A1`、`BNIP3`）：`LDHA`、`PGK1`、`NDRG1`、`ADM`。
  - 单元得分：在每个 ≥20 准入细胞的 `(unit, group)` 中，先对每个细胞计算已测核心基因的 `log1p-CP10K` 均值（要求该细胞至少测到一半核心基因），再取该单元所有细胞的均值。
  - **四项检验（种子 `20261244`–`20261247`，4 项 Holm 校正）**：
    1. `cont_hypo6_all`：全准入 `MonoMac` vs 全准入 `FibMural` 的 6 基因得分；
    2. `cont_hypo6_no_hypocluster`：**剔除 `MonoMac_SPP1MacLike_HILPDA` 与 `Fib_MatrixCAFLike_CA9` 后**，剩余非 HYPO 细胞（两谱系剩余均 ≥20 细胞）的 6 基因得分；
    3. `cont_hypo4_all`：全准入细胞的 4 基因严核心得分；
    4. `cont_hypo4_no_hypocluster`：剔除两 HYPO 簇后的 4 基因严核心得分。
  - 意义：若剔除离散 HYPO 簇后剩余细胞仍显著正向同步，支持**全局共享组织缺氧梯度**不仅限于两个稀有 B 级簇。
- **不对称检出（107 仅髓系 vs 10 仅成纤维）与 BRCA/COADREAD 背景汇总**（仅输出聚合汇总，无患者行）：
  - 在 HYPO 主分析纳入的 375 个患者键中，按 `neither` / `myeloid_only` / `fib_only` / `both` 分组汇总：`MonoMac` 与 `FibMural` 中位细胞数、`sampling_site`、`treatment`、`fresh_frozen`、`technology`、`patient_id_rule` 构成，以及逐癌种四组构成和双阳率。
  - 在 BRCA 与 COADREAD 内按来源汇总 `both` 构成、最大单来源占比（G-18）及 `oncotree` / `treatment` / `site` 汇总；并在 BRCA 内计算 `MonoMac`/`FibMural` 的 `Hypoxia`、`Inflammation`、`ISG` 六节点来源内患者秩相关矩阵，定位 `vs_infl` 在 BRCA 降至 0.102 的来源。

## D. ISG 亚轴拆分（`MonoMac_MacLike_CXCL9` vs `MonoMac_MacLike_IFIT1`）

`MonoMac_ISG` 在 v1.4 状态层合并了 `MonoMac_MacLike_CXCL9`（IFN-γ 偏向）与 `MonoMac_MacLike_IFIT1`（I 型 IFN 偏向）。直接用 `cluster/frequency_na.tsv` 拆分两簇与 `CD8T_ISG_IFIT1`、`EC_ISG_CXCL10`、`Fib_ISG_CXCL10` 的跨癌种同步。

- **固定 8 对主检验**（复用 `panpairs.py` 全套 `main`/`primary`/`depth50`/`multi`/`one` 五个分支，主分支 9,999 次层内置换，种子 `20261251`–`20261258`，8 项 Holm 校正，另按 G-47 附报双阳/单阳/双阴构成与 `both_present`）：
  1. `IFIT1_CD8`：`MonoMac_MacLike_IFIT1 × CD8T_ISG_IFIT1`
  2. `CXCL9_CD8`：`MonoMac_MacLike_CXCL9 × CD8T_ISG_IFIT1`
  3. `IFIT1_EC`：`MonoMac_MacLike_IFIT1 × EC_ISG_CXCL10`
  4. `CXCL9_EC`：`MonoMac_MacLike_CXCL9 × EC_ISG_CXCL10`
  5. `IFIT1_FIB`：`MonoMac_MacLike_IFIT1 × Fib_ISG_CXCL10`
  6. `CXCL9_FIB`：`MonoMac_MacLike_CXCL9 × Fib_ISG_CXCL10`
  7. `IFIT1_CXCL9`：`MonoMac_MacLike_IFIT1 × MonoMac_MacLike_CXCL9`（同谱系内部，按 G-13 另报 `log((n_IFIT1+0.5)/(n_other+0.5))` 对 `log((n_CXCL9+0.5)/(n_other+0.5))` 去闭合检验，种子 `20261259`）
  8. `CD8_FIB`：`CD8T_ISG_IFIT1 × Fib_ISG_CXCL10`
- **I 型 vs II 型配对差检验（3 项 Holm 校正，种子 `20261261`–`20261263`）**：
  - 对 3 个跨谱系伙伴（`CD8T_ISG_IFIT1`、`EC_ISG_CXCL10`、`Fib_ISG_CXCL10`），先取 `IFIT1` 与 `CXCL9` 两者同时满足合格层条件（同层 ≥5 患者键、三变量均变异、癌种 ≥15 患者键）的**公共癌种与层集合**。
  - 计算 `Δρ = mean_code[ρ(IFIT1, partner) − ρ(CXCL9, partner)]`；每次置换在层内同步打乱 `partner` 的患者秩（保持 `IFIT1` 与 `CXCL9` 自身配对结构），重复 9,999 次计算双侧加一法 p 值与 3 项 Holm 校正。

## 复现与质量断言

- 脚本位于 `scripts/atlas31_v14/ws1_audit.py` 及合成单元测试 `scripts/atlas31_v14/test_ws1_audit.py`；须先通过合成单元测试再跑真实数据。
- BLAS 线程统一设为 1（G-20），并行读库使用 `Pool(8)`，启动后检查本账户线程总数。
- 关键断言：行键唯一；准入细胞总数等于 2,152,883；`Fib_MatrixCAFLike_CA9` 与 `MonoMac_SPP1MacLike_HILPDA` 准入细胞数与 `master_v14_private.pkl` 一致；掩码全覆盖核对；原始计数还原整数误差 < 1e-7；复现主分析 HYPO 375 患者键与 12 癌种均值 `0.510775` 以确认代码口径零漂移。
