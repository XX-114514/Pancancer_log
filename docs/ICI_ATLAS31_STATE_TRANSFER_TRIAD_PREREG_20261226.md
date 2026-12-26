# Atlas31 L4 v1.4 状态迁移到 ICI 图谱 v2，及三谱系模块丰度层复现（2026-12-26 预登记）

状态：**运行前冻结（G-11）**。本文件在任何 ICI 侧迁移标签产出与任何效应读取之前提交推送。运行后只修代码错误；若规则本身错，两版都保留并标 post hoc。

- **已读规则卡**：`GUARDRAILS.md`（`origin/main`）、`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`；`decisions/ADR-0005`、`ADR-0009`。
- **远端逻辑运行目录**：`${PANCANCER_ROOT}/Project_v5/runs/20261226_ici_atlas31_state_transfer_v1`（新目录，G-03，不写入他人目录）。
- **上游只读输入**：ICI L4 v1 发布包与 `cohort_admission_summary.tsv`（`runs/20261223_ici_atlas_v2_p0_p2_recheck_v1`）、Stage-6 细标签合并表（`ici_v2_remediated_20261217`）、L4 生态位缓存 `unit_compartment_expr_private.h5`（`runs/20261225_ici_atlas_v2_L4_niche_v1`）、`atlas31_L4_v1.4` 发布包、atlas31 身份层 v1、atlas31 逐细胞 `cohort` 表。

## 0. 为什么要做这件事（基于 2026-12-26 的只读核查，非假设）

1. **ICI 图谱现在没有 Tex / Tph 离散态**。ICI L4 v1 的 T/NK 身份层是 `74a`/`74b` 专门**去状态**重建的：1,534 个身份特征里明确剔除了耗竭、ISG、应激与周期基因，以换取 `Harmony` 召回 0.4630→0.7598。因此 32 个 TNK 簇的 `identity_node` 只到 `CD8_ab`、`CD4_conv`、`CD4_Treg`、`NK_CD56dim/bright`、`MAIT`，`state_node` 只有 `Prolif`、`Stress_HSP`。Stage-6 细标签层另有 `CD8_Tex`、`CD8_Tex_GZMK`、`CD4_Tph_CXCL13`，但被标为 `gradient_or_embedding_sensitive`，按其自身告诫不得单独承载定量结论。
2. **所以现有三谱系证据全部是「粗区室 + 连续程序」**：P1、`20261226_ici_triad_followup`、外部验证都在 `CD8_ab` / `CD4_total` / `Myeloid` 伪批量上打固定基因表。这套量法无法回答「atlas31 里定义的那几个状态，在 ICI 里是不是同一群细胞、是不是按同样方式共变」。
3. **atlas31 侧有现成的目标状态**（`l4_main_analysis=1`）：`CD8T_TexLike_LAYN`（31,965）、`CD8T_TexLike_HAVCR2`（35,798）、`CD8T_TexLike_ENTPD1`（39,880）、`CD4T_TfhTphLike_CXCL13`（33,665）、`CD4T_TfhTphLike_IFNG`（23,103）、`MonoMac_MacLike_CXCL9`（11,341），另有各谱系 ISG 簇可作共同 IFN 轴的对照。
4. **模块迁移此前标为「尚未执行」**（`runs/20261226_ici_triad_external_validation_v1` 末节）。本预登记只做状态层迁移与丰度层复现，不重做外部队列验证、空间邻近与克隆诊断。

## 1. 分工与不重叠声明（G-02）

2026-12-26 当天并行会话已覆盖：外部配对验证（GSE314906 / GSE232240）、空间邻近预登记、克隆功效诊断、P1 固定程序配对复算。本运行**不碰**这些目录，也不重跑它们的检验；只读引用其冻结产物（患者划分、feature_contract、单元缓存）。若本运行的结论与它们冲突，并列报告，不改写对方结果。

## 2. Stage 0：零效应对账（先跑，结果不构成任何效应读数）

已在冻结前完成的三项核查，写入本文件作为依据：

- **共同基因空间**：ICI 面板 16,788 个符号 ∩ atlas31 身份层 36,382 个 = **16,446**；与 atlas31 覆盖率 ≥95% 的 16,616 个集合相交为 **15,422**。三谱系关键基因（`CXCL13`、`CXCL9/10/11`、`HAVCR2`、`LAYN`、`ENTPD1`、`TOX`、`PDCD1`、`TIGIT`、`IFNG`、`GBP1`、`STAT1`、`IDO1`、`CTLA4`、`TNFRSF9`、`ITGAE`、`MAF` 等）在两侧**均 0 缺失**。
- **来源重叠**：atlas31 有 66 个来源，ICI 有 16 个，**重叠 3 个**：`GSE256326`、`GSE294109`、`GSE305078`。其中 `GSE294109` 的一部分是 ICI 的**合格骨架**来源（12 例，pathological 家族）；`GSE256326`（超进展）与 `GSE305078`（无应答基线）在 ICI 侧本就 `ici_arm_admissible=False`。
- **单元口径**：沿用 ICI L4 已冻结的 3-view 免疫核心口径（真 ICI 骨架 251 单元 / 139 患者 / 75 配对；query 肿瘤 113 单元 / 86 患者 / 27 配对，仅作外部投影）。本运行不新建单元定义。

Stage 0 还要在跑迁移之前输出（仍为零效应）：每谱系可迁移 ICI 细胞数、每单元每状态的细胞数分布、以及 atlas31 侧每个目标状态的来源数与最大来源占比。

## 3. Stage 1：状态迁移（方法在看到任何 ICI 迁移结果之前写死）

### 3.1 训练集与特征

- 参考集：`atlas31_L4_v1.4` 中 `l4_main_analysis=1` 的 136 簇，按 `group` 分谱系训练；标签用 `l4_name`，按 `group` + `cluster` 联合匹配（G-06）。
- **从参考集剔除与 ICI 重叠的 3 个来源**（`GSE256326`、`GSE294109`、`GSE305078`），作为主模型；另训练一个不剔除的版本仅作敏感性，两版都报。主结论以剔除版为准。
- 特征：上述 15,422 个共同基因，再按 G-34 / G-35 扣除技术基因、应激/伴侣/即时早期反应基因、细胞周期基因、性染色体基因；**ISG 基因一并扣除**，理由是三谱系的共同 IFN 轴已知会同时抬高三边（配对变化里 CD8 与髓系 ISG 的 r 高达 .78–.90），若让它驱动映射，丰度层复现会与表达层共享同一个混杂。扣除后的实际特征数在运行记录里报告。
- 表达口径：面板原始计数 → CP10K → log1p，不使用 DecontX 去污染矩阵（与 ICI L4 口径一致，DecontX 只作污染协变量）。未测基因按 G-33 保留掩码，不以 0 冒充观测值。

### 3.2 分类与拒识

- 父谱系由 **ICI 自己的 L4 `group`** 决定，迁移只在谱系内细化状态，**不跨谱系改派**；跨谱系的分歧另表报告，不改标签。
- 分类器：CellTypist 逻辑回归，沿用项目既有 `32_celltypist_reference.py` 口径（`--keep-ids`）。
- 拒识阈值：在 atlas31 内做**留一来源**交叉验证，每个目标状态取其 LOSO 召回 ≥ 0.70 所对应的概率分位作为阈值；概率低于阈值、或与次高类的 margin 低于同一 LOSO 校准分位的细胞标 `unassigned`。**不强行分派**，`unassigned` 比例按谱系与来源报告。
- 输出列：`transfer_label`、`transfer_prob`、`transfer_margin`、`transfer_unassigned`，与 ICI 原生 `l4_name`、Stage-6 `fine_label` **并列新增**，不覆盖、不修改任何既有标签表。

### 3.3 迁移验收门（在看三谱系关系之前判定）

逐状态判定，任一不过即标 `not_transferable`，不进 Stage 2：

1. **LOSO 内部召回 ≥ 0.70**（atlas31 内部，G-06 的稳定性口径）。
2. **谱系一致性**：`CD8T_TexLike_*` 只能落在 ICI 的 `CD8_ab` 内、`CD4T_TfhTphLike_*` 落在 `CD4_conv` 内、`MonoMac_MacLike_CXCL9` 落在 `Myeloid` 内；落在别处的比例 >10% 即判不过。
3. **标志阳性率（G-36）**：迁移所得状态的命名基因阳性率必须高于同谱系其余细胞，同时报告对最近邻状态与对全谱系的两个对比（G-48）。`TexLike` 要看 `HAVCR2`/`LAYN`/`ENTPD1`，`TfhTphLike` 看 `CXCL13`，`MacLike_CXCL9` 看 `CXCL9`/`CXCL10`。
4. **来源覆盖（G-18）**：该状态在 ICI 侧的最大单一来源占比 < 0.5，且至少 5 个来源有该状态。
5. **技术相关**：该状态的单元比例与单元测序深度、检出基因数、细胞总数的来源内相关 |ρ| < 0.4，否则按技术伪影标注（G-14b 同口径）。

## 4. Stage 2：三谱系模块的丰度层复现（规则冻结）

### 4.1 读数

- 单元：ICI 3-view 骨架单元，分母是同一单元、同一 `group` 内的全部准入细胞（G-06）；`unassigned` 计入分母，不在已分类状态内二次归一化。
- 比例先做 **CLR**，再做来源内中心化（G-13，避免成分闭合造出负相关）。
- 三条边：E1 = TexLike 与 TfhTphLike，E2 = TexLike 与 MacLike_CXCL9，E3 = TfhTphLike 与 MacLike_CXCL9。TexLike 的三个簇先合并为一个读数，另报分簇版本。
- 基线横断与配对变化**分开估计**，不合并。配对变化按患者取所有合格 post 单位均值减 pre。

### 4.2 推断

- 只解读 **within-source permutation p** 与匹配零分布 p（G-10）；不报模型 SE、Wald z 或模型 CI。
- 两类零分布都要：(a) 同谱系内按细胞数与检出率匹配的**其他迁移状态**对（回答「是不是任意两个状态都这样」）；(b) 匹配随机基因程序（沿用既有合同口径）。
- ISG 调整：按 `20261226_ici_triad_followup` 的做法，来源内回归三谱系 ISG 变化后重算；**原始与调整两版都报**，调整后减弱只说明独立信息减少，不等于机制不存在。
- 多重校正：三条边一并 Holm；三条边都要在原始与调整后同向，且两类 p 均 < .05，才算支持完整三谱系。
- 患者划分沿用**已冻结**的 `patient_split_private.tsv.gz`（种子 20261225，fold0 = eval），**不新划分**，避免与既有筛选重复使用同一批患者。已用于 P1 候选筛选的患者不得用来验证事后假设，这一限制在报告里逐行标明。

### 4.3 判定与收缩

- 三条边全过 → 丰度层支持三谱系模块，且与表达层结论可并列。
- 只剩 E1（Tph–Tex）→ 收缩为双谱系候选，与表达层既有结果（E3 在外部两来源反向）一并报告。
- 丰度层与表达层不一致 → 按「两种量法测的不是同一件事」并列报告，不挑有利的那个。
- 本运行为 **I-B 级（非独立确证）**：两个图谱共享方法栈，且有 3 个来源重叠（主模型已剔除）。禁止作因果、通讯、空间接触或治疗特异性推断。

## 5. 停止与资源

- 任一验收门不过，停在 Stage 1 并如实报告「该状态不可迁移」，不降门槛重跑。
- 所有并行作业按 G-20 先设 `OPENBLAS/OMP/MKL/NUMEXPR_NUM_THREADS=1`，启动后查本账户线程总数；提交前按 G-22 查组配额与 `/data1` 余量（2026-12-26：`/data4` 剩 3.4 T，`/data1` 剩 162 G，大文件写 `/data4`）。
- 产出只在服务器保留逐细胞表；仓库内只放脱敏汇总（G-30）。

## 修订 A1（2026-12-26，写代码时发现，**在任何迁移结果产生之前**）

§3.1 原文要求「ISG 基因一并扣除」出迁移特征。这条规则有设计错误，按 G-11 在此更正并保留两版。

**错在哪**：atlas31 的参考标签集里本来就包含 ISG 状态簇（`CD8T_ISG_IFIT1`、`CD4T_ISG_IFIT1`、`MonoMac_MacLike_IFIT1`、`B_MemoryLike_IFIT3` 等），而目标状态 `MonoMac_MacLike_CXCL9` 本身就是 IFN 应答态（命名基因 `CXCL9`/`CXCL10`，支持基因 `GBP1`/`STAT1`/`IDO1`）。把 ISG 基因从特征里拿掉，分类器既无法把 ISG 态与 Tex/Tph 分开，也无法识别 CXCL9 态；那些细胞会被错分进目标状态，直接污染 Stage 2 要检验的三个比例。换句话说，这条规则会用方法伪影制造一个「不可迁移」的结论。

**共同 IFN 轴的混杂该在哪儿处理**：在推断阶段，§4.2 已经写了来源内回归三谱系 ISG 变化并两版都报。用砍特征的办法处理混杂，代价是让状态本身无法识别，工具用错了。

**改成**：

- **主版本 `withISG`**：特征保留 ISG 基因。其余扣除不变（技术、应激/伴侣/即时早期反应、细胞周期、性染色体）。
- **敏感性版本 `noISG`**：按原文扣除 ISG 基因，全流程照跑。
- 两版的验收门、迁移比例与 Stage 2 结果**都报告**，不挑有利的那一版。主结论以 `withISG` 为准，理由如上；若两版结论不一致，按「特征空间改变了状态定义」解释并列报，不作选择性引用。
- ISG 扣除清单（`noISG` 版用）：冻结的 H5 ISG 程序 12 基因（`ISG15, IFIT1, IFIT2, IFIT3, IFI6, IFI44L, MX1, OAS1, STAT1, IRF7, RSAD2, XAF1`）并上正则 `^(IFI|ISG\d|OAS\d|IFIT\d|MX[12]$|HERC[56]$|USP18$|RSAD2$|CMPK2$|SAMD9|XAF1$|EPSTI1$|STAT[12]$|IRF[79]$|GBP[1-5]$|BST2$|PLSCR1$|DDX(58|60)|SP(100|110)$|PARP(9|14)$|EIF2AK2$|TRIM22$|LY6E$|SIGLEC1$|CXCL1[01]$)`。清单在 `00_features.py` 里写死并随 receipt 输出实际命中数。

**状态**：本修订在任何迁移标签、任何验收门结果产生之前提交推送。此后只修代码错误。

## 修订 A2（2026-12-26，更正 §0 的事实判断，**在任何迁移结果产生之前**）

§0 第 1 条写的「ICI 图谱现在没有 Tex / Tph 离散态」有误。簇级表的部分成立，但 L4 v1 的逐细胞表另有 `tnk_state_node` 一列，含 `CD8_Tex`（248,637）、`CD8_Tex_GZMK`（174,565）、`CD4_Tph_CXCL13`（172,916）。该列约 53 万细胞（T/NK 的约 17%）由连续程序分数的硬阈值认领（`_reclaimed` 后缀），阈值未见于任何公开记录，且与 2026-12-13 冻结的连续评分规格冲突。详见 [Stage 0 运行记录第 1 节](../runs/20261226_ici_atlas31_state_transfer_v1.md)与 [G-50](../guardrails/annotation.md)。

**对本预登记的影响**：

- §0 第 2 条（三谱系证据只建立在连续程序上）相应修正为：主检验确实用连续程序，但图谱里**另有**一个离散状态列可用，只是它的来源需要如上披露。
- 迁移的目的改述为：给这个现有离散层提供一个带 LOSO 拒识校准、且在 atlas31 上定义的跨图谱对照，而不是填补空缺。
- §3.3 验收门新增第 6 项（只做比较，不做取舍）：报告迁移标签与 `tnk_state_node` 的一致率，按 `_reclaimed` 与非 `_reclaimed` 分开列出。该项**不作为通过或不通过的判据**，因为两边都不是金标准。
- §4 的读数、推断与判定规则**不变**。Stage 2 仍以迁移所得比例为主读数，另把 `tnk_state_node` 版本与连续程序版本并列报告。
