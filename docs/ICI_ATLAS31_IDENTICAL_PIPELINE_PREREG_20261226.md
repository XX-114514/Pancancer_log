# 预登记：用 atlas31 原样的代码在 ICI 图谱上重做细状态注释

> 冻结于 2026-12-26，**在跑任何一步之前**。按 G-11，运行后只修代码错误；规则本身若错，两版都保留并标注 post hoc。
> 运行目录：`${PANCANCER_ROOT}/Project_v5/runs/20261226_ici_atlas31_identical_pipeline_v1/`
> 读过的卡片：gene-space、annotation、stats、server
> 前因：[Stage 1 结果](../runs/20261226_ici_atlas31_state_transfer_v1_stage1_result.md) 证明分类器式标签迁移不可行。本轮换一条路：**不迁移标签，改为在 ICI 上跑与 atlas31 完全相同的注释代码。**

## 0. 为什么换这条路

Stage 1 测的是「atlas31 训出的分类器能否判对 ICI 的细胞」，结论是不能，而且在 atlas31 自己的来源之间就不能。但那不排除另一种可能：**同一套聚类与命名程序作用在 ICI 数据上，会不会长出结构相同的状态。** 这两件事不一样——前者要求标签可搬运，后者只要求程序可复现。

两个图谱此前的注释流程本就不同：atlas31 走 PCA/Harmony 网格加稳定性筛选，ICI Stage-6 走 scVI 加人工命名。方法学差异一直是混在里面的干扰项。本轮把它去掉。

**说清楚这条路能得到什么、不能得到什么**：跑同样的代码，能排除「流程不同」这个解释；**不能**自动保证两边长出的簇一一对应——对应关系要靠 marker 和稳定性另行判定，不能靠名字相同就认定。

## 1. 原样复用的部分

以下文件从 `${PANCANCER_ROOT}/atlas31_hierarchy_20261220/` **逐字节复制，不作任何修改**，复制后记录 sha256：

| 文件 | 作用 |
|---|---|
| `fit.py` | 覆盖度过滤 → 逐来源 seurat_v3 HVG 跨来源排名 → 取前 2000/3000/4000 → log1p CP10K → PCA 35 维（seed 31）→ Harmony（theta=2, nclust=min(50,n/30), max_iter 15, seed 31） |
| `deep.py` | scVI（seed 31, n_latent 35, n_layers 2, nb, 30 epoch, batch 512, train .95, early stop patience 5） |
| `grid.py` | 嵌入 × k∈{15,30,50} × resolution∈{.2,.4,.6,.8,1,1.5,2,3} → igraph Leiden（modularity, n_iterations=2, seed 31）→ dominance ≤.1 且簇数 ≥3 的池内按 ARI agreement 每个尺度取一个候选 → 20 轮 80% 患者重抽样算 Jaccard → 合格线 J≥.75 且 stable_fraction≥.8 且 dominance≤.1 → 按 (eligible, agreement, J) 取最优 |
| `panels.json` | 64 个 marker panel，14 组 |

**阈值、种子、网格点、合格判据一律不改。** 这是本轮的全部意义所在。

## 2. 必须自己写的部分，以及为什么

`prepare.py` 和 `screen.py` 读的是 atlas31 自己的单元文件结构（1139 个 unit、`csr.bin.gz`、`corrected_rds`、`l2_label` 正则），无法作用于 ICI。本轮写一个 `00_build_inputs.py`，**唯一职责是产出上述脚本所期望的同格式输入**，不含任何聚类或命名逻辑：

- `genes.npy`：ICI 的 16,788 基因面板符号，按 HGNC 规范化（沿用迁移运行里审计过的 `Atlas.ref.resolve` 路径，G-32）
- `availability.npy`：形状 `(n_unit, 16788)`，**全 True**。理由：ICI 面板由 `set.intersection(leg, *per_source.values())` 建成，是各来源的交集，每个基因在每个来源都在。因此 `fit.py` 里的 `uc==1`、`cc`、`scov` 过滤在 ICI 上是空操作——这是数据性质，不是放宽规则。
- `cohort.pkl`：`row, source, patient_id(=patient_key_clean), unit(=unit_id), umi, l2_label(=l4_name), route, split`
- `cache/<unit>.npz`：每 unit 的 counts，列序与 `genes.npy` 一致

`umi` 用 panel 内总计数，与 `fit.py` 的 `o.umi` 语义一致（它只用于 CP10K 归一）。

## 3. 分支划分

13 个分支，名称与 atlas31 相同：B、CD4、CD8、DC、EC、Fib、Gran、Mac、Mono、Mural、NK、Plasma、TNK。

**route 层**直接用 ICI 的 `group`：TNK→TNK，Myeloid→Myeloid，BPlasma→BPlasma，Stromal 与 Endothelial→Stroma。这是两边都有的、定义一致的一层。

**CD4 / CD8 / NK 三支，跑两个版本，都报告：**

- **版本 A（主）**：用 ICI 自己的 `identity_node`（`TNK_CD8_ab` / `TNK_CD4_conv` / `TNK_CD4_Treg` / `TNK_NK_*`）。
- **版本 B（敏感性）**：用 `screen.py` 的 marker 规则逐字照搬——`S[panel] ≥ .35 且 D[panel] ≥ 2 且 S[panel] > .1 + 其余 TNK panel 最大值`。

**为什么主版本不用照搬的那个规则**：用户 2026-12-20 已就这件事做过裁定（ADR-0008 §5）。`TNK.CD4_T` panel 是 `CD4, IL7R, LTB, CD40LG, MAL`，`TNK.CD8_T` 是 `CD8A, CD8B, CCL5, CST7, GZMK`——两边都掺了状态基因，导致初始 CD8 被判成 CD4，当时的处置是改用 `l3_lineage_r1`。照搬这个 panel 会把一个已知并已修正的偏倚重新引进来，而 CD4/CD8 的分法恰好直接决定 Tex 和 Tph 落在哪一支。两版都跑、都报，差异细胞单独列出。

**其余分支**（DC、Mac、Mono、Gran、B、Plasma、Fib、EC、Mural）：atlas31 的正则写在它自己的 `l2_label` 上，ICI 命名不同，无法逐字照搬。用一张映射表从 ICI 的 `l4_name` / `identity` 指派，映射表在运行前随本文件一同冻结，写进 `branch_map.tsv`。

## 4. 采样与划分

**全部照搬 `screen.py`：** rng seed 31；先随机留出 20% 的来源（ICI 16 个来源 → 留 4 个，`split='source'`）；剩下的来源里再按患者留 20%（`split='patient'`）；其余为 `train`；`patient_id` 缺失记 `unknown`。每个分支按 `(split, source)` 分层抽样，上限 `train 150 / source 110 / patient 40 / unknown 0`，不放回。

`grid.py` 只用 `train` 细胞，留出来源与留出患者完全不参与任何选择——这一点与 atlas31 一致，照搬。

说明：Stage 2 曾冻结过另一个 `patient_split`（seed 20261225, fold0=eval）。本轮不使用它，用 `screen.py` 自己的划分，因为本轮的全部要求就是代码一致。两套划分的重叠情况在结果里报告。

## 5. 无法对齐的一处

atlas31 的 `grid.py` 在 `reducedMNN.bin` 存在时会把 MNN 嵌入纳入网格，而 NK 支在 atlas31 上选中的正是 MNN。产生该文件的 R 步骤不在这个目录里。本轮**不重建 MNN**，ICI 侧网格为 PCA2000/3000/4000、Harmony2000/3000/4000、scVI 共 7 个嵌入。因此 **NK 支的 ICI 结果与 atlas31 不可直接比**，结果里单独标注；其余 12 支不受影响。若之后找到该 R 步骤，再补跑 NK。

## 6. 读数与判定

每支记录 `choice.json`（embedding、k、resolution、clusters、J、stable_fraction、agreement、dominance、eligible），与 atlas31 同支的 `choice.json` 并排列出。

**事先声明怎么算「复现」，避免事后挑**：

1. **程序层**：该支在 ICI 上是否产出 `eligible=True` 的解。这是二值的，由 `grid.py` 自己判定，不由我判定。
2. **结构层**：ICI 该支的簇数与 atlas31 同支簇数之比落在 0.5–2.0 之间，记为结构相当。
3. **状态层**（只对 CD8 与 CD4 两支，这是本轮真正要回答的）：用 atlas31 的 `panels.json` 里 `States.*` 面板给 ICI 的每个簇打分，按与 atlas31 相同的 marker 规则命名。若 CD8 支出现一个以耗竭面板为最高分的簇、CD4 支出现一个以 Tph/CXCL13 面板为最高分的簇，且两者均 `J ≥ .6`，记为 **Tex / Tph 在同一程序下于 ICI 上重现**。

第 3 条的判定基因与阈值全部来自 atlas31 已冻结的 `panels.json` 与 `mark()` 规则，本文件不另设数值。

**本轮不做的事**：不跑丰度检验，不跑 CoVarNet，不碰应答分层。那些要等本轮确定了可用的状态空间之后另行预登记。

## 7. 资源与停止条件

每支约 8,000–10,500 细胞（与 atlas31 同量级，因为采样上限相同）。预计每支 `fit` 数分钟、`deep` 数分钟（GPU）、`grid` 为主要开销。13 支串行，预计数小时。按 G-20，启动任何并行前先限制 BLAS 线程为 1。

**停止条件**：若 13 支中 `eligible=True` 的不足 4 支，说明 ICI 数据在这套程序下整体不成形，停下报告，不调参重试。
