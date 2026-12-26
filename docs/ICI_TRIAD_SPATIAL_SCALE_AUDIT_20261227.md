# 三联体空间邻近验证（2026-12-26）的尺度口径审计

> **性质：审计文档，不含任何新计算。** 本轮没有重跑 12-26 的统计，没有读取任何空间坐标，没有改动
> `runs/20261226_ici_triad_spatial_proximity_v1*` 的任何产物，也没有新下载或重注释任何空间数据（G-03、G-25）。
> 所有「这轮实际做法」都来自冻结预登记原文、运行记录原文、`scripts/ici_triad_spatial_v1/` 的代码与
> `runs/snapshots/20261226_ici_triad_spatial_proximity_v1/` 的公开快照。
>
> **已读护栏卡片**（均读自 `origin/main`）：主清单 `GUARDRAILS.md`、`guardrails/stats.md`、
> `guardrails/modules.md`、`guardrails/annotation.md`。本审计援引的条目：G-10、G-11、G-19、G-40、G-43、G-12、G-30。
>
> **文献来源**：下文每条引用给出标题、年份、期刊与具体数字。经 PubMed / PubMed Central 取全文的条目已标注
> DOI 链接（据 PubMed 检索与 PMC 全文）。

---

## 0. 一句话结论

**12-26 那一轮的主判定（30 µm 四级定级，E1 判 D、E2/E3/T3 判 C）可以按原样对外陈述；
但 `200 µm` 网格那一节不可以。** 原因有三，按严重程度排列：

1. **它没有事前判定规则。** 冻结预登记 §4.1–§4.2 的 Level A/B/C/D 只定义在 `r30`、`ring15_50`、
   `r15` 三个尺度上；`200 µm` 网格在 §2.2 里只被登记为一项**要计算的量**，没有任何通过条件。
   运行记录却把它写成"**关键发现**"（§0 第 2 条）并给出跨三癌种的结论。
   这不是 G-11 意义上的"事后改阈值"，而是**把一个无判定规则的探索性读数事后提拔为主要发现**，
   性质更接近 G-11 要防的那件事。
2. **它缺了本项目自己要求的空间对照。** G-43 规定"在成像空间数据里判断两类细胞是否共定位之前，
   先用同谱系内表达阳性比例匹配的随机基因当标志重复同一检验"。代码里 `GRID_PAIRS`（5 项）
   **完全没有匹配随机基因这条臂**——30 µm 那一侧做足了（30 个基因 × 两套零分布 × 全部半径），
   200 µm 这一侧一个都没有。按 G-43 的措辞，这一节的富集**现在无法与"标志阳性细胞本来就彼此靠近"区分**。
3. **它的置换破坏了空间自相关，因此 p 值偏小。** 置换确实是切片内的（见 §3），这一点比预期的好；
   但格子之间的空间自相关没有被保留，零分布的离散度小于真实抽样分布，
   这正是 **G-10 的空间版本**：p 的分母错了，不是效应量错了。

把 `200 µm` 这一节改写成"区域共组织（region-level co-organization）"并加上三项补算之后，它仍然是一个有分量的结果——
见 §6 的尺度—响应曲线方案。**在那之前，`200 µm` 的三条边不应出现在任何对外材料里。**

另外，一个**判别性对照确实缺失**：没有任何读数条件在"这个格子是不是 B 细胞聚集区 / TLS"上。
现有面板能做（`broad_label == "B"` 已注释，`MS4A1`、`CD19` 在三套面板齐全），但做不了严格的 HEV 定义
（`CCL21`、`LTB`、`ACKR1` 三个面板全缺）。详见 §5。

---

## 1. 被审计对象与证据链

| 项 | 位置 | 本审计读到的状态 |
|---|---|---|
| 预登记（冻结） | [`docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md`](ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md)，冻结提交 `51966680` | 按 `git show 51966680:<path>` 读原文，与 `origin/main` 版本逐字一致 |
| 运行记录 | [`runs/20261226_ici_triad_spatial_proximity_v1.md`](../runs/20261226_ici_triad_spatial_proximity_v1.md) | 全文 |
| 代码 | `scripts/ici_triad_spatial_v1/{triad_spatial_lib.py,run_triad_spatial_prox.py,combine_triad_spatial.py,test_triad_spatial_prox.py}` | 全文（520 / 670 / 163 / 231 行） |
| 聚合快照 | `runs/snapshots/20261226_ici_triad_spatial_proximity_v1/` | 7 个文件全部 |
| 上游建议 | [`docs/DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md`](DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md) §3.3 | 全文 |

**G-02 并行会话检查（2026-12-27 当天做）**：

- `git log origin/main --oneline -30`：最近 30 个提交里没有任何尺度审计或 TLS 条件化的条目。
  审计期间 `origin/main` 从 `79c1fef9` 前进到 `6356c04e`（两个提交：`fa6e114c`、`6356c04e`），
  改的是 `docs/ICI_TEXLIKE_INDEPENDENT_EVIDENCE_PREREG_20261227.md` 与
  `runs/20261227_ici_clonal_imaging_family_rescue_scan_v1.md`，与本审计无交集。本文件基于 `6356c04e`。
- `git worktree list`：三个 worktree（主 clone、`wt_l3plan`、`wt_v14`），后两个属别的会话，未动。
- `runs/` 下 2026-12-25 之后 17 份记录逐个看过，没有本题。
- **`tmp-ws2-20261224` 的分工边界**：该分支**不在 `origin/main` 的远端分支列表里**
  （`git ls-remote --heads origin` 只有 `main` 与若干旧的 `claude/*`、`codex/*` 分支），
  其成果已以 [`runs/20261224_atlas31_ws2_spatial.md`](../runs/20261224_atlas31_ws2_spatial.md) 与
  [`logs/codex/2026/2026-12-24_atlas31-ws2-spatial.md`](../logs/codex/2026/2026-12-24_atlas31-ws2-spatial.md) 落库。
  **它做的是 HYPO 与 ISG 两条轴（Track 2A/2B）**，生物学问题与三联体不同；
  但方法学上它已经做了本审计要推荐的两件事之一：**G-43 对照在 15/30/50/80 µm 四个半径上全做**，
  并按平台 × track 分别做 maxT（G-40）。本审计因此**不重复 WS2 已有的方法学工作**，
  只做 12-26 三联体这一轮的口径核对，并在 §6 把 WS2 的四半径对照口径推荐给三联体线。
  另外 §3.3 的 TLS/HEV 掩码在 12-25 被定为"提给 WS2，不另起炉灶"（该文 §7.6 的 P2），
  而 WS2 预登记全文**只出现一次 `B_naive`**（作谱系阴性对照），**没有任何 TLS/HEV 掩码**——
  **这条建议两条线都没有执行**，见 §5。
- 服务器留言板（2026-12-27 读到，9 个话题）：没有尺度审计或 TLS 条件化的话题；
  `20261226_vdj-gse315928-and-triad-spatial` 是 12-26 那轮的通知，"希望对方做什么"只提了 VDJ 连接率与跨平台复现，
  没有认领尺度复核。

---

## 2. Q1 — `30 µm` 主尺度的文献依据，以及"直接接触生态位"是不是过度表述

### 2.1 文献要求

**文献里没有 `30 µm` 这个约定。** 据 PubMed 检索与 PMC 全文，高通量成像与空间转录组的邻域定义分三类，
由使用者自己选参数：

- **Schiller 等 2026，*Nature Communications*，"Comparison and optimization of cellular neighbor preference
  methods for quantitative tissue analysis"**（[DOI](https://doi.org/10.1038/s41467-026-71699-z)）
  把 12 种邻居偏好（NEP）方法拆成三步，第一步就是"邻域定义"，并明确列出三种：
  **Delaunay 三角剖分、k 近邻（kNN）、欧氏半径**，并在图 1a 中把"欧氏半径 r"与"kNN 的 k"标为
  **使用者提供的参数**（原文："Graph (Delaunay triangulation or k-nearest neighbors (kNN)) or distance
  based (Euclidean) neighborhood definition. User-provided parameters for Euclidean radius (r) or kNN (k) in red."）。
  该文自己的基准取值：模拟数据用 Delaunay，生物数据用 **k = 5**；
  稳健性检查用"小邻域（半径 50 像素）"与"较大邻域（kNN，k = 15 与 k = 30）"。
  摘要开门见山说"there is no clear guidance for selecting one over another"。
  **关键的一句**（稳健性一节）：三种邻域定义下 NEP 分数的方向都保留，但
  "the conditional cell ratio as well as the range of z-scores **increases with increasing neighborhood size**"
  ——**效应量的尺度本身是邻域大小的函数**。
- **dos Santos Peixoto 等 2025，*Nature Communications* 16:350，CRAWDAD**
  （[DOI](https://doi.org/10.1038/s41467-024-55700-1)）把"尺度"直接变成扫描轴：邻域用半径定义
  （"CRAWDAD draws a circle (neighborhood distance as the radius) around each cell of the reference cell
  type"），邻域半径取 **50 µm**（乳腺癌 Xenium 用 100 µm），
  **尺度从 100 µm 扫到 1,000 µm，步长 50 µm**（人脾扫到 1,750 µm）。
  它的零分布是**按尺度分格、格内打乱细胞类型标签**（"it shuffles the cell-type annotations for all cells
  within each tile"），格的边长等于当前尺度，并用**多个随机种子与网格偏移**重复、Z 分数跨置换取平均。
  该文报告模拟数据里同一对细胞类型的 Z 分数随尺度**变号**："A 的邻域对 B 的 Z 分数先下降，在更大尺度上转正，
  形成振荡型空间趋势"，A–B 的共定位要到 **约 800 µm** 才出现，而 B–C 在 **约 150 µm** 就出现。
- **Moses 等 2026，bioRxiv，Wayfarer: A multiscale framework for spatial analysis of tumor progression**
  把这件事写成方法学问题：*"spatial autocorrelation and co-localization are functions of scale, and
  conclusions can depend on arbitrary aggregation choices"*，并在 LUAD Xenium 上展示细尺度与粗尺度的
  结构可以并存、单一分辨率会漏掉粗尺度结构。**（注：预印本，未经同行评审。）**
- 另有 **Bull 等 2026，*Nature Communications*，MuSpAn** 与 **Hu 等 2024，*Nature Methods*，CytoCommunity**
  同样以"多尺度 / 可变尺寸邻域"为卖点。
- 作为对照，**Schürch 等 2020，*Cell*** 的 CODEX 细胞邻域（CN）用的是 **每个细胞的 10 个最近邻构成的窗口**，
  不是半径——这是"kNN 流派"在肿瘤免疫学里最被引用的一篇（1,206 次引用）。

**真正的"接触"判定用什么：** 文献里最接近接触的操作化定义是 **Delaunay 三角剖分**（互为几何邻居，
近似膜邻接；Schiller 2026 把它与 kNN 并列为"图式"邻域）或**很短的质心距离**。
Bilous 等 2026（见 §2.2）在 Xenium 上把"空间相邻"定义为
**质心距离 ≤ 15 µm**（"based on centroid distance ≤15 µm"）——注意这正好是本轮用来**剔除**溢出的那条线。

### 2.2 这轮实际做法

- 主尺度固定为 `30 µm`（`0 < d ≤ 30`），另有 `15 µm`、`15–50 µm` 环带、`50 µm`，
  预登记 §2.2 明确"禁止扫半径挑最优"——**这一点做得对，且优于文献里常见的单一半径**。
- 统计量是二值的"至少邻近 1 个 B 细胞的比例"，不是邻居计数。
- 运行记录在 §0 第 1 条、§3.2 标题与 §5 第 1 条里把 `30 µm` 称作
  "**局部接触生态位**"、"`< 30 µm` 直接接触生态位"；预登记 §4.2 的 Level A 名称是
  `Level_A_single_platform_local_contact_niche`。

### 2.3 差距

**把 `30 µm` 称作"直接接触"是过度表述，幅度可以量化。** 用 Barmpoutis 等 2021（*PLoS ONE*，
"Tertiary lymphoid structures (TLS) identification and density assessment on H&E-stained digital slides of
lung cancer"，[DOI](https://doi.org/10.1371/journal.pone.0251227)）实测的淋巴细胞密度换算
（TLS 内 0.0128 个/µm²，TLS 外 0.004 个/µm²）：

| 量 | 算式 | TLS 内 | TLS 外 |
|---|---|---:|---:|
| 每个淋巴细胞占的面积 | 1 / 密度 | 78 µm² | 250 µm² |
| 最近邻中心间距（六方密排近似） | √(2 / (√3 · 密度)) | **≈ 9.5 µm** | ≈ 17 µm |
| `r = 15 µm` 圆盘（707 µm²）内的淋巴细胞数 | 面积 × 密度 | **≈ 9** | ≈ 2.8 |
| `r = 30 µm` 圆盘（2,827 µm²）内的淋巴细胞数 | 面积 × 密度 | **≈ 36** | ≈ 11 |

也就是说，在淋巴细胞聚集处，一个 `30 µm` 半径的邻域里**已经有约 36 个淋巴细胞**，
相当于 **3 个细胞间距**。这既不是膜邻接，也不是"两个细胞在一起"——
它是"同一个小簇内"。运行记录自己在 §5 第 2 条已经写明不把 `r15` 包装成接触证据，
措辞上却仍把 `r30` 叫作"直接接触"，两处不一致。

**Xenium 上这个区间受分割溢出影响有多大：** Bilous 等 2026（*Nature Methods*，
"Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics"，
[DOI](https://doi.org/10.1038/s41592-026-03089-8)，41 张切片 / 27 位供者 / 乳腺与肺）给出三条直接相关的事实：

1. 溢出"**不成比例地影响 RNA 含量低的细胞，例如 T 细胞**"（原文：
   "disproportionately affects low RNA-content cells, such as T cells"）。
2. 在默认的 5 µm 扩张分割下，"**肿瘤区旁的 T 细胞在原始数据里出现恶性与上皮基因签名的虚假富集**"
   （"T cells adjacent to tumor regions exhibited spurious enrichment of malignant and epithelial gene
   signatures in the raw data"）。
3. 它判定"相邻"用的阈值就是**质心距离 ≤ 15 µm**。
4. 关于 **Xenium Prime 5K 面板本身**：该文报告 **约 60% 的 5K 细胞因转录本数过低不通过 QC**
   （"approximately 60% of cells in the 5K dataset fail quality control (QC) owing to low transcript counts"），
   并总结 5K"覆盖更广但**单基因灵敏度更低**"。该文也报告 5K 配合多模态分割时污染低于其他面板，
   但明说这可能是灵敏度低造成的假象。

配套的 **Mitchel 等 2026，*Nature Genetics*，"Impact and correction of segmentation errors in spatial
transcriptomics"** 把结论说得更硬：分割错误"**目前混杂了大多数细胞状态的下游分析**，
包括差异表达、邻居影响与配体–受体相互作用"，而且影响程度"常常主导结果"。

对本轮的具体含义：`CD4_CXCL13` 的定义是 **CD4T 细胞里 `CXCL13` 原始计数 ≥ 1**——
一个低 RNA 含量细胞上的**单转录本阈值**。在 `0–15 µm` 带内，这个阈值最容易被邻居的 `CXCL13` 污染。
`r30` 的圆盘**包含了整个 `0–15 µm` 带**，所以 `r30` 不是"去溢出后的读数"；
真正干净的那一档是 `ring15_50`。而 `ring15_50` 上三条主边**三个癌种 0/3 通过**（E2 的 RCC 一项除外）。

还有一条该写进边界的：运行记录 §5 第 2 条已指出 RCC 的测序深度（中位 584 tx/cell）约为 TNBC（131）的 4.5 倍。
按 Bilous 2026 的"低 RNA 含量细胞最易被污染"，**深度差本身就会让 RCC 与 TNBC/MEL 的 `r15`/`r30` 读数不可直接比较**，
而 RCC 恰好是唯一通过的面板。记录把这写成"可能受影响"，按 G-12 这个措辞是对的，不必加强；
但**不应据此把 RCC 的阳性当成"三癌种里最强的那个"**。

### 2.4 建议改法

1. **停用"直接接触生态位"与"`< 30 µm` 直接接触"这两个说法**，无论判定是正是负。
   `30 µm` 的诚实名字是"**近程邻域（short-range neighbourhood，约 3 个细胞间距）**"。
   Level A 的标签 `Level_A_single_platform_local_contact_niche` 也应改名——
   但按 G-11，**预登记原文不改**，改的是运行记录与对外材料里的叙述，并注明"标签名沿用预登记、语义按本审计重述"。
2. 真要做接触判定，补一档 **Delaunay 互为邻居**（或 `0 < d ≤ 10 µm`）的读数，
   并同时报 Bilous 2026 式的"相邻 vs 不相邻"污染诊断。本轮没有这一档，所以本轮不能谈接触。
3. 把 `ring15_50`（而不是 `r30`）作为"去溢出后的近程读数"在叙述里前置。
   现在 `r30` 排在 `ring15_50` 前面，读者会先看到那个被污染的数。

---

## 3. Q2 — `200 µm` 能支撑什么、不能支撑什么

### 3.1 文献要求

- **TLS 的量级**：Barmpoutis 等 2021（*PLoS ONE*）给出 H&E 定量下 TLS 的**最小淋巴细胞数 45**、
  **最小面积 6,245 µm²**。等效圆直径 = 2·√(6245/π) = **89 µm**。
  一个 `200 µm × 200 µm` 的格子是 40,000 µm²，即 **6.4 倍于最小 TLS**。
  所以 `200 µm` 这个尺度**恰好是"一个小 TLS 整个落进一格"或"一个大 TLS 跨几格"的量级**——
  这是该尺度的生物学含义，也是它的局限。
- **TLS 常为多叶、成熟度连续**：Zhang 等 2026（*Biomarker Research*，"The formation and function of
  tertiary lymphoid structures"）描述 TLS 呈"成熟连续谱"（从初始聚集到带生发中心的成熟结构），
  由 `CXCL13`、`CCL19`、`CCL21` 等局部趋化因子网络与淋巴毒素轴共同调控。
  van Rijthoven 等 2024（*Communications Medicine*，HookNet-TLS，n = 1,019 张 TCGA 切片）与
  Chen 等 2024（*npj Precision Oncology*，Dice 0.91 内测 / 0.866 外测，6,140 位 TCGA 患者 / 16 个瘤种）
  都把 TLS 当成**需要分割的区域**，而不是点。
- **`CXCL13` 是固定化梯度、`CXCL9/10` 成斑块**：Liu 等 2024（*Nature Communications*，鼻咽癌 TLS，
  343,829 个细胞 + 31,316 个空间点）把 `CXCL13⁺` CAF、干样 `CXCL13⁺CD8⁺` T、B 与 Tfh 共同列为 TLS 的必需成分。
  这意味着 `CXCL13` 的空间分布本身就是区域尺度的。

### 3.2 这轮实际做法

运行记录 §3.4 的核心解读原文：

> 三联体三条边在 `200 µm` 微区尺度上跨 3 个癌种全部高度一致**共聚**，且在扣除 200 µm I 型 ISG 场与总免疫细胞密度之后仍然显著存留

以及 §0 第 2 条把整个格局概括为

> `200 µm` 区域微区跨三癌种一致存在 + `< 15 µm` 紧邻信号易受分割溢出/深度影响 + `30 µm` 仅 RCC 独立成立

### 3.3 差距

**措辞层面，这一节总体是克制的，没有把 200 µm 说成"相互作用"。** 逐句扫过运行记录全文，
没有发现"200 µm 上相互作用 / 接触"这类直接越界的句子。真正的问题是三个**名词**：

- "**微区**"与"**区域微区**"——"微区 / microdomain" 在免疫学与膜生物学里通常指亚微米到数微米的结构，
  用在 200 µm 上会让读者系统性低估尺度。
- "**共聚**"——这个词在空间生物学里常与 "co-localization"（共定位）混用，而共定位在读者心里
  默认是显微镜下的像素级重叠。200 µm 格子内两个阳性率的 Spearman 相关，**不是共定位，是共富集**。
- 预登记 §4.2 Level B 的标签是 `Level_B_regional_colocalized_microdomain`，
  把 "regional"、"colocalized"、"microdomain" 三个尺度互斥的词放在一个名字里。

**`200 µm` 能支撑的**：这三类细胞**落在同一个 ~200 µm 微区内的倾向，超出总免疫密度与 I 型 ISG 场能解释的部分**
（前提是 §4、§5 的三项补算通过）。换个说法：**区域层面的共组织（region-level co-organization）**。

**`200 µm` 不能支撑的**：这些细胞直接相互作用、彼此接触、构成一个"生态位"。
按 §2.3 的密度换算，一个 200 µm 格子在淋巴细胞聚集处装得下 **约 512 个淋巴细胞**
（40,000 µm² × 0.0128/µm²），非聚集处约 160 个。两个阳性率在这样一个格子里相关，
与任何一对特定细胞是否挨着没有关系。

### 3.4 建议改法

见 §7 的措辞表。

---

## 4. Q3 — `200 µm` 网格的独立性与置换方案（本审计最要紧的一条）

### 4.1 置换到底在什么范围内打乱

**已查清，结论是：切片内打乱，不是整体打乱。** 证据链：

1. `run_triad_spatial_prox.py` 按 `m.groupby([ucol, scol])` 把数据切成
   **(单元 × 切片) 块**（`sec_groups`），每块一个独立 `SeedSequence`，分发给 `_run_block`。
2. `grid_regional_test()` 只收到该块的坐标与掩码，格子也只在该块内划。
3. 原始相关的零分布是 `spearman(ra_arr, rng.permutation(rb_arr))`——
   在**该切片的合格格子集合内**打乱 B 端阳性率与 A 端阳性率的配对。
4. 偏相关的零分布是 **Freedman–Lane 式**：在秩空间上把 `rb` 对 `Z`（ISG 阳性率、免疫密度）回归，
   打乱残差，再加回拟合值重算——同样只在该切片的格子集合内。
5. 汇总：先取每个单元内各切片的中位数（观测与逐置换各一次），再跨单元取中位数，
   p 由这个合并零分布算（`perm_p`）。

**所以"整体打乱导致 p 虚高"这个具体担心不成立**，应当在记录里写明这一点——
按 G-12，没查过就不该断言原因，查过了就该把查到的写对。预登记 §2.2 写的"WS2 R1 格配对置换"
与代码一致，WS2 R1 的那次修正（格级统计量必须用格级置换、切片内打乱）在这里被正确继承了。

### 4.2 但自相关这一层仍然没做

**格子之间的空间自相关没有被保留。** `rng.permutation(rb_arr)` 把一个切片内全部合格格子的值
自由重排，彻底破坏了两个场各自的空间结构。后果可以写准：

- 设某切片观测 ρ 的真实抽样标准差为 σ_true（含自相关），置换零分布的标准差为 σ_perm。
  正空间自相关使 **σ_true > σ_perm**，因为有效样本量远小于格子数。
- 汇总不救这件事。合并检验是 `median_u(ρ_u)` 对 `median_u(null_u)`。
  在真零假设下两者都以 0 为中心，但前者的离散度 ≈ 1.25·σ_true/√n，后者 ≈ 1.25·σ_perm/√n，
  **比值 σ_true/σ_perm 原封不动地保留下来**。所以合并 p 偏小的幅度等于单切片 p 偏小的幅度。
- 这与 **G-10** 是同一件事：2026-12-06 的 CM07–DDR1 里，GLM 的 SE 比置换分布的离散度小约 50 倍，
  零假设下 z 也能到 16–19。这里是**置换分布自己的离散度**小于真实抽样分布，
  错的是 p 的分母，不是效应量。效应量（偏 ρ = +0.083 至 +0.365）本身不受影响。

**文献对应**：这是 Clifford–Richardson（1989）与 **Dutilleul 等 1993，*Biometrics*，
"Modifying the t Test for Assessing the Correlation Between Two Spatial Processes"**（1,044 次引用）
处理的经典问题——两个各自自相关的空间过程之间的相关检验，需要**有效样本量**而不是格子数。
Dale 等 2025（*Cambridge University Press*，"Spatial Autocorrelation and Inferential Tests"）
把这种"两个变量都自相关"的情形叫 **doubly autoregressive**，并明确把
**受限随机化（restricted randomization）** 列为"其他办法不可用时"的检验途径。
Moses 等 2026（Wayfarer，bioRxiv）的出发点也正是"空间自相关与共定位都是尺度的函数"。

**另外两处在同一节里：**

- **没有 maxT。** 预登记 §3.3 把 maxT 的范围写成"单面板内 4 项主检验"，
  而 `combine_triad_spatial.py` 只对 `r30`/`ring`/`r15` 家族做 maxT，
  `grid200_summary.tsv` 只是逐面板拼接后原样落盘（`grid200_all.tsv`）。
  `200 µm` 这一节是 **5 项检验 × 3 个面板 = 15 行，零多重校正**。按 G-40 这是预登记的范围漏洞，不是代码 bug。
- **合成测试没有覆盖这一节的假阳性率。** `test_triad_spatial_prox.py` 9 个用例里只有 `test_7`
  碰到 `grid_regional_test`，它检查的是"偏相关能去掉植入的 ISG 混杂"（`rho_raw > 0.65`，
  `|rho_partial| < 0.35`）。**没有任何用例生成两个各自空间自相关、真实关联为零的场，
  检查格级置换 p 是否仍然均匀。** `test_1`（零组织无假阳性）与 `test_3`（弥散 200 µm 场在 tile200 下归零）
  覆盖的都是**细胞级**邻近检验，不是格级相关。

### 4.3 有效样本量到底是多少：部分可核，部分不可核

**可核的（公开快照 `grid200_all.tsv`）——单元数：**

| 面板 | 单元类型 | 进入格级检验的单元数（偏相关） | 预登记 §0.2 的切片数 |
|---|---|---:|---:|
| `MEL_Xenium5K` | **区域**（非患者键） | 12–13 | 15 区域 / 15 切片 |
| `TNBC_Xenium5K` | 患者 | 38–42 | 44 患者 / 44 切片 |
| `RCC_Xenium5K` | 患者 | 9 | 9 患者 / **41 切片**（另单报 `DI10`） |

**不可核的——格子数。** `grids` 这一列只写进了服务器上的 `grid200_sections_PRIVATE.tsv`，
**公开快照里没有**（`grid200_all.tsv` 只有 `units_raw`、`median_rho_*`、`frac_pos_*`、`pooled_p_*`）。
所以**本审计无法给出每个癌种有多少格子进入检验，也就无法算有效样本量**。
这是本审计最重要的一处"没做成"，列在 §9。

能说的只有门槛：格内总细胞 ≥ 20、A/B/ISG 三个池各 ≥ 5 个细胞、每切片至少 5 个合格格子（预登记 §2.2 与代码一致）。
**RCC 的 9 个单元摊在 41 张切片上**，意味着同一患者的多张切片先取中位数再进单元——
单元级的 n = 9 是正确的独立性层级，但格级 p 的问题在每张切片内部，与这个无关。

### 4.4 建议改法（按性价比排序）

1. **先补 G-43 的格级匹配随机基因对照**（最便宜、最该先做，而且是本项目自己的硬规则）。
   30 个表达阳性率匹配的随机基因，在同一套格子、同一套置换下跑一遍，
   取基因级中位数的 95 分位作基线。**如果真实三条边的偏 ρ 不明显高于这条基线，
   那么按 G-43 的措辞，这一节只能说"这个量法分不出共组织"**，
   自相关的问题也就不必单独解决了——因为随机基因同样带自相关，这条基线把它一并吸收掉大半。
   WS2 已在 15/30/50/80 µm 四个半径上做过这件事，口径可直接搬。
2. **把置换换成保留自相关的方案**。两种都行，建议都做并两版并报：
   - **环形平移（toroidal shift）**：在切片内把 B 端的格值场相对 A 端整体平移一个随机位移（格点格），
     越界处回绕。两个场各自的自相关结构完全保留，只打断它们之间的配对。这是格点数据的标准做法。
   - **空间块置换**：把格子聚成 3 × 3 的超块，打乱超块而不是单格。
   偏相关一侧把 Freedman–Lane 的残差打乱改成"按同一位移平移残差场"。
3. **把有效样本量当描述性诊断报出来**，不要当推断。按 Clifford–Richardson / Dutilleul 的公式
   或直接报每个场的 Moran's I，让读者看到 n_grids 与 n_eff 差多少。
   **注意 G-10：不要用 Dutilleul 修正 t 的 p 或 CI 当证据**，只用它的 n_eff 作诊断，
   推断仍由置换给出。
4. **把格级家族纳入 maxT**（按 G-40，与主家族分开校正，因为单元数差 4 倍以上）。
5. **补一个格级零模型合成测试**：两个独立的空间自相关场（例如各自用高斯核平滑的白噪声），
   真实关联为零，检查格级置换 p 的分布是否均匀、假阳性率是否 ≈ 0.05。
   这一条应当写进预登记，并在跑真实数据前通过。

---

## 5. Q4 — 缺失的判别性对照：TLS / B 细胞聚集成员资格

### 5.1 文献要求

**TLS 是三条边最明显的共同原因，而且文献已经点名。**

- **Takei 等 2026，*Nature Communications*（Th7R）**：IL-7RʰⁱCCR6⁺ Th1 样 CD4（表达 LTβ 与 `CXCL13`）
  与 Tpex 在数量上、空间上配对，**与 HEV 相关、在 TLS 内共定位**。
  本仓库 [`docs/DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md`](DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md)
  §1 已经把这篇的含义写对了：它"预测空间关系只在 TLS/HEV 邻域成立"。
- **Liu 等 2024，*Nature Communications*（鼻咽癌 TLS）**：`CXCL13⁺` CAF、干样 `CXCL13⁺CD8⁺` T、B 与 Tfh
  共同构成 TLS，且 **`CXCL13⁺` CAF 促进 B 细胞黏附与抗体产生**。
  这给出**第二个独立理由**：`CXCL13` 不只来自 T 细胞，**CAF 是另一个来源**，会混淆 `CXCL13` 信号的归属。
- **Barnes 等 2026，*Frontiers in Immunology***（小鼠黑色素瘤，`Cxcl13`-cre-tdTomato + iDTR 白喉毒素消融）
  把这件事推到因果层：腹腔内 B16-OVA 肿瘤里 **`CXCL13` 由一群 CAF 独家表达**，
  且这些 CAF 是 B 细胞聚集的必要条件。配套的 **Rodriguez 等 2021，*Cell Reports***（317 次引用）
  同样把 TA-TLS 的发育归到 CAF，并报告**免疫治疗诱导更多、更大、更常分 T/B 区的 TA-TLS**。
- **方法学上已有现成做法**：Schiller 等 2026 在讨论里专门介绍 **Ameen 等的 Kontextual 框架**——
  "**context-restricted permutations**"，把"子"细胞类型**只在其"父"类型所占的区域内**随机化，
  原文举的例子是"permuting CD8⁺ cells only within their parent immune cell compartment rather than
  across the entire image"。**这正是 TLS 条件化该用的形式**，而且是已发表的做法，不是本审计的发明。

### 5.2 这轮实际做法

- 格级偏相关控了两个协变量：**格内 I 型 ISG 阳性率**（`Mye_TypeI_ISG` 占 `Myeloid` 的比例）
  与**格内总免疫密度**（`immune_mask[m].mean()`，分母是格内全部细胞）。
- **没有任何读数条件在 B 细胞聚集 / TLS 上。** 预登记全文、WS2 预登记全文、代码里都没有 TLS 或 HEV 掩码。
  `B_naive` 只在 `r30` 的**谱系阴性对照**里出现一次（`LINNEG_CD4_CXCL13__B_naive` 等 4 项）。
- 格级对照只有两项：`G_CTRL_Treg__CD8_Tex` 与 `G_CTRL_CD4_CXCL13__Mye_TypeI_ISG`。

### 5.3 差距

**三处，第一处最重。**

1. **总免疫密度不等于 B 细胞聚集。** 协变量是"免疫细胞占格内全部细胞的比例"，
   而 TLS 格子的特征是 **B 细胞占免疫细胞的比例高**，不只是免疫细胞多。
   一个 T 细胞浸润很重但没有 B 细胞聚集的格子，与一个 TLS 格子，在这个协变量上可以一模一样。
   所以**现在的偏相关没有扣掉 TLS**。既然 §5.1 的四篇文献都把 `CXCL13`、`CXCL9/10` 与 B/Tfh 聚集放在一起，
   **TLS 是三条边最自然的共同原因，而这个共同原因恰恰没被控**。
2. **格级 Treg 对照不完整。** 格级只做了 `Treg ↔ CD8_Tex`，**没有做 `Treg ↔ Mye_CXCL9`**。
   而运行记录 §3.5 第 4 条自己报告：在 RCC 的 `r30 section` 上 `CTRL_Treg__Mye_CXCL9` 是正的（+0.364, 89%, `p < 1/1001`）。
   **所以 30 µm 上已知有一个非特异的 Treg→髓系富集，而 200 µm 上这项对照没做。**
   `G_E2`、`G_E3` 都以 `Mye_CXCL9` 为一端，这是对照里最该补的一项。
   运行记录 §3.4 的"证明 200 µm 尺度的三联体区域微区具有超越泛免疫浸润与 I 型 IFN 场的特异性"，
   其特异性论据只建立在 `Treg ↔ CD8_Tex` 归零这一项上，**不覆盖以 `Mye_CXCL9` 为一端的两条边**。
3. **I 型 ISG 格级对照在偏相关层是空的。** `grid200_all.tsv` 里
   `G_CTRL_CD4_CXCL13__Mye_TypeI_ISG` 的 `units_partial` = **0**（三个面板都是），
   因为 ISG 阳性率正是被扣掉的协变量，扣自己必然退化。原始相关是正的
   （MEL +0.251、TNBC +0.158、RCC +0.094，均 `p < 1/1001`）。
   运行记录 §3.4 的表里只列了原始值、没有说明为什么没有偏相关列——读者会以为这项对照"通过了"。
   实际是**这项对照在偏相关层不可评估**。

### 5.4 现有面板能不能圈出 TLS 区域

**能做 B 细胞聚集，做不了严格的 HEV 定义。** 逐项核过：

| 需要的东西 | 三套 Xenium Prime 5K 面板的状态 | 结论 |
|---|---|---|
| B 细胞身份 | `broad_label == "B"` 已在 `cells_layered_PRIVATE.pkl` 注释（见 `run_triad_spatial_prox.py` 的 `immune_all`）；`fine_label_gated == "B_naive"` 也在 | **可用** |
| B 细胞标志基因 | 预登记 §0.1 实测 `MS4A1`、`CD19` **三套面板全覆盖** | **可用** |
| Tfh | `CXCL13`、`PDCD1`、`ICOS`、`TOX2`、`IL21` 全覆盖 | **可用**（但与候选 A 端重叠，只能作描述） |
| 滤泡/生发中心 | `CCL21`、`LTB` **三套面板全缺**（预登记 §0.1 的 5 个缺失基因里占 2 个）；`CR2`、`AICDA`、`RGS13` 未在本仓库记录中核实 | **部分不可用** |
| HEV | `ACKR1` **三套面板全缺**（同上）；`PECAM1` 未核实 | **不可用** |
| `CXCL13⁺` CAF（第二个混杂源） | `FAP` 在三套 Xenium 5K 上齐全（WS2 阶段 0 实测：`CA9 & FAP` 三套全含）；`COL1A1` 未核实 | **可用**（至少 FAP 一档） |

所以**可行的替代方案**是"**B 细胞聚集掩码**"而不是"TLS 掩码"，并明确只是代理：

- **格级（200 µm）**：把格子按 `B` 细胞占格内全部细胞的比例分档，或按 `MS4A1⁺` 细胞的绝对计数定一个阈值。
  Barmpoutis 2021 给了可引用的标定：TLS 最小 45 个淋巴细胞 / 6,245 µm²，TLS 内密度是 TLS 外的 3 倍以上。
  一个 200 µm 格子是 6.4 倍最小 TLS 面积，所以"格内 B 细胞 ≥ 45"是一个**保守**（偏少）的下限，
  阈值必须写进预登记、不得事后调（G-11、G-49）。
- **细胞级（30 µm / 环带）**：按 Kontextual 的做法，把置换限制在"B 细胞聚集区内"与"区外"分别进行，
  两档分开报。

两个结论都能写，而且都有价值：**掩码外仍在 → 泛在的共组织；掩码外归零 → 这就是一个 TLS 效应**，
后者恰好与 Takei 2026 的预测一致，也解释本仓库记录里 TNBC 全局邻接检验为什么不通过。
**现在分不出是哪一个**，这就是本节的核心结论。

### 5.5 `CXCL13⁺` CAF 这条混杂的边界

需要说清楚**它在本轮里被结构性地限制了多少**：`CD4_CXCL13` 的定义要求 `broad_label == "CD4T"`，
所以 CAF 来源的 `CXCL13` 只能通过**分割溢出**进入候选，不能直接把 CAF 算成 `CXCL13⁺ CD4`。
这比"节点定义没排除 CAF"好。但按 §2.3 的 Bilous 2026 三条事实，
**单转录本阈值 + 低 RNA 含量细胞 + `0–15 µm` 带**正是溢出最容易伪造阳性的组合，
而 `r30` 包含这个带。所以该补的检验是：

- `CD4_CXCL13` 细胞中，**邻近 `FAP⁺` 基质细胞的那部分**，其 `CXCL13` 阳性是否系统性更高
  （Bilous 2026 式的"相邻 vs 不相邻"逻辑回归诊断，相邻定义用质心距离 ≤ 15 µm）；
- 如果是，把"邻近 `FAP⁺` 的 `CD4_CXCL13`"剔除后重算，两版并报。

---

## 6. 建议的主读数重构：从"30 µm 过不过"改成尺度—响应曲线

### 6.1 为什么这样更诚实也更有分量

现在的主读数是一道二值判定题："`30 µm` 上过不过四项判据"。它的问题是：
**`30 µm` 没有文献依据（§2.1），所以这道题的难度是任意的**；
而且它丢掉了本轮**真正站得住的那个发现**——三条边的信号随尺度单调变化，而 Treg 对照不随尺度变化。

改成尺度—响应曲线之后：

- **诚实**：不再宣称一个不存在的"文献标准尺度"，也不再把"没过 30 µm"说成"没有空间结构"。
  按 Schiller 2026 的实测，效应量的范围本来就随邻域大小增长，单点判定本身就是在一条曲线上取一个点。
- **更有分量**：**判别性从"有没有信号"转移到"信号的尺度形状"**。
  三条真实的边在粗尺度上一致为正、细尺度上塌陷，而 `FOXP3⁺` Treg 对照在**每一个尺度上都平**——
  这是一个对照无法伪造的签名，比"RCC 单面板在 30 µm 上通过"强得多。
  CRAWDAD（dos Santos Peixoto 2025）与 Wayfarer（Moses 2026）正是把尺度轴当成信号而不是麻烦，
  CRAWDAD 还在模拟里展示 Z 分数随尺度变号（A–B 约 800 µm，B–C 约 150 µm）。
- **可证伪**：曲线形状给出一个**事前可写的预测**。"局部接触"预测曲线在细尺度最高、随尺度衰减；
  "区域共组织"预测曲线在细尺度平、随尺度升高后饱和。两者形状相反，一次运行就能区分。
  本轮现有的数（`ring15_50` 塌陷、`r30` 弱、`200 µm` 强）已经指向第二种，但这是事后读出的，
  所以要按 G-11 写成预登记再跑。

### 6.2 具体形式

**横轴**：`10, 15, 30, 50, 80, 120, 200, 400 µm`（前五档沿用 WS2 的 15/30/50/80 口径加一档 10 µm 作接触代理，
后三档覆盖 TLS 量级）。细尺度用"至少 1 个邻居的比例"的 `log2_enrich`，
粗尺度用格级偏 Spearman——**两种统计量不同尺度可比性有限，必须在图上分段标注，不要连成一条线**。
更干净的做法是**全程用同一个统计量**：对每个尺度都用"邻域内 B 端阳性率"的格级/细胞级相关，
或照 CRAWDAD 用同一个 Z 分数框架从 10 µm 扫到 400 µm。

**每条曲线要同时画四条线**：
1. 候选边（E1 / E2 / E3 / T3），
2. **G-43 匹配随机基因的基因级 95 分位**（每个尺度一条），
3. **`FOXP3⁺` Treg 对照**（同一尺度、同一零分布），
4. **谱系阴性对照**（`B_naive`、`Str_Pericyte`）。

**判定规则（事前写死）**：不再判"某个尺度过不过"，改判**曲线形状**，例如
"候选边在 ≥ 2 个面板上满足：粗尺度（≥ 120 µm）超 G-43 基线、细尺度（≤ 15 µm）不超，
且 Treg 对照在全部尺度均不超基线" → 判"区域共组织，非接触"。
反向形状 → 判"接触生态位候选"。两者都不满足 → 判"尺度上无一致结构"。

**每个尺度各自做 maxT**（G-40），并报置换下限与 nboot（G-19）。

### 6.3 这个重构同时解决的事

- 取消了"30 µm 是主尺度"这个无依据的设定（Q1）。
- 把 `200 µm` 从"关键发现"降级为"曲线的粗尺度端"，自然带上尺度限定（Q2）。
- 强制 G-43 对照覆盖全部尺度，含 200 µm（Q3 第 1 项、Q4）。
- 让 Treg 对照在每个尺度上都出现，补上 §5.3 第 2 条的缺口。

---

## 7. 需要改写的措辞

| # | 原文（出处） | 建议改法 | 理由 |
|---|---|---|---|
| 1 | "三联体**局部接触生态位**升级（主尺度 `30 µm`…）"（run §0.1 标题） | "三联体**近程邻域（约 3 个细胞间距）**富集检验（主尺度 `30 µm`…）" | `30 µm` 在 TLS 密度下含约 36 个淋巴细胞、约 3 个细胞间距（Barmpoutis 2021 密度换算），不是接触 |
| 2 | "**当前不支持泛癌 `< 30 µm` 直接接触生态位**"（run §0.1） | "当前不支持泛癌**近程（`≤ 30 µm`）邻域富集**；本轮没有任何一档读数可以判断接触" | 本轮没有 Delaunay / `≤ 10 µm` 档，没有接触判据就不能说支持或不支持接触 |
| 3 | "`200 µm` **区域微区**跨三癌种一致存在"（run §0.2） | "`200 µm` **区域尺度共富集**跨三癌种方向一致（待补 G-43 格级基线与保留自相关的置换）" | "微区"在免疫学里指亚微米–数微米；200 µm 是 6.4 倍最小 TLS 面积 |
| 4 | "三条边在 `200 µm` 微区尺度上跨 3 个癌种全部高度一致**共聚**"（run §3.4 核心解读） | "三条边的格内阳性率在 `200 µm` 尺度上跨 3 个癌种**正相关、方向一致**" | "共聚 / co-localization" 暗示像素级重叠；实际量是两个格内阳性率的 Spearman 相关 |
| 5 | "**多尺度结构解析（关键发现）**"（run §0.2 标题） | "多尺度读数（**探索性：预登记 §4 未对 `200 µm` 定义判定规则**）" | 冻结预登记 §4.1–4.2 的 Level A/B/C/D 只覆盖 `r30`/`ring15_50`/`r15`；`200 µm` 无通过条件 |
| 6 | "**证明** `200 µm` 尺度的三联体区域微区具有超越泛免疫浸润与 I 型 IFN 场的**特异性**"（run §3.4） | "`Treg ↔ CD8_Tex` 这一项对照在控制后归零，**与 `E1` 的特异性一致**；以 `Mye_CXCL9` 为一端的 `E2`、`E3` 在格级**没有对应的 Treg 对照**，其特异性尚未检验" | 格级只做了 `Treg ↔ CD8_Tex`；而 `r30` 上 `Treg → Mye_CXCL9` 在 RCC 为正（+0.364） |
| 7 | 表中 `G_CTRL_TypeI_ISG` 只列原始值，未说明无偏相关列（run §3.4） | 加一列注："偏相关不可评估（`units_partial = 0`）——该对照的一端正是被扣除的协变量" | 否则读者会把"没有偏相关值"读成"这项对照通过了" |
| 8 | "用 WS2 R1 **格配对置换**（`1,000` 次）检验"（prereg §2.2，**原文不改**，在 run 记录里补注） | 补注："置换为**切片内**格配对重排（已核代码），**未做空间块置换或环形平移，格间自相关未保留**；按 G-10 的同类问题，该 p 偏小，幅度等于 σ_true/σ_perm" | 预登记措辞正确但不完整；运行记录没有写明自相关这一层 |
| 9 | "`FOXP3⁺` Treg 对照在三癌种**均归零**"（run §0.2） | "`FOXP3⁺ Treg ↔ CD8_Tex` 这一对在三癌种均归零（`p = 0.158–0.404`）" | 只有这一对做了；全称"Treg 对照"会被读成所有 Treg 对照 |
| 10 | 预登记 §4.2 标签 `Level_A_single_platform_local_contact_niche` / `Level_B_regional_colocalized_microdomain`（**原文不改**） | 对外叙述时译为"单平台近程邻域富集候选"／"区域尺度共组织"，并注明"标签名沿用冻结预登记，语义按 2026-12-27 尺度审计重述" | G-11 不许改预登记原文，但可以在后续记录里重述语义 |

**运行记录里没有发现**把区域尺度共富集直接说成"相互作用"或"接触"的句子——
逐句扫过 §0、§3.4、§5 全文。上面 1–4、9 是**名词的尺度暗示**，不是明说越界，但对读者的效果相同。
§5 的六条"不作的主张"本身写得克制且准确，建议保留并补第 7、8 条（见 §8）。

---

## 8. 需要补算的内容：先写预登记，不要直接跑

按 **G-11**，下面三项在跑之前要先把规则写定并提交。本审计已把规则草案写成
[`docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md`](ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md)
并与本文件同一次提交。**本审计不跑任何计算，等用户决定。**

| 优先级 | 补算 | 判定规则写在哪 | 成本 |
|---|---|---|---|
| **P0** | **格级 G-43 匹配随机基因基线**（30 个基因 × 5 项格级检验 × 3 面板） | 预登记草案 §2 | 低：复用 `control_positivity.npz` 与现有置换代码，只在 `grid_regional_test` 外包一层 |
| **P0** | **保留自相关的格级置换**（环形平移 + 3×3 空间块置换，两版并报） | 预登记草案 §3 | 中：要改 `grid_regional_test` 的零分布，并补一个格级零模型合成测试 |
| **P1** | **B 细胞聚集掩码条件化**（格级分档 + 细胞级 Kontextual 式分区置换） | 预登记草案 §4 | 中：掩码阈值必须事前定死，不得看过结果再调（G-11、G-49） |
| **P1** | **补齐格级 Treg 对照**（`G_CTRL_Treg__Mye_CXCL9`、`G_CTRL_T3_Treg_anchor`） | 预登记草案 §2.3 | 低 |
| **P2** | **`CXCL13⁺` CAF 溢出诊断**（`FAP⁺` 相邻 vs 不相邻，≤ 15 µm 质心距离） | 预登记草案 §5 | 低–中 |
| **P2** | **尺度—响应曲线**（8 档，四条线，形状判定） | 预登记草案 §6 | 高：是一次新运行，建议在 P0 两项结果出来之后再定要不要做 |

**不建议现在做的**：重跑 12-26 那一轮的 `r30`/`ring`/`r15` 主判定。那一节的判定规则事前冻结、
事后逐条回对 96 行零不一致、G-43 双层基线与 maxT 都做了，**结论可以按原样陈述**（措辞按 §7 改）。
新的补算写进**新的运行目录与新的记录**，不覆盖 12-26 的任何产物（G-03）。

另外建议在 12-26 运行记录的 §5"不作的主张"里补两条（这属于补注，不是改预登记）：

> 7. **不把 `200 µm` 网格一节作为已判定结果**：冻结预登记 §4 未对该尺度定义任何通过条件，
>    该节为探索性读数；且缺 G-43 格级匹配随机基因基线、缺格级 maxT、格级置换未保留空间自相关。
> 8. **不主张 `200 µm` 的共富集独立于 TLS / B 细胞聚集**：偏相关控制的是格内总免疫密度，
>    不是 B 细胞占比，而 TLS 是三条边文献上最明确的共同原因（Takei 2026、Liu 2024、Barnes 2026）。

---

## 9. 本审计没做成的核对

1. **每个癌种有多少格子进入格级检验、有效样本量是多少。** `grids` 列只在服务器上的
   `grid200_sections_PRIVATE.tsv` 里，公开快照 `grid200_all.tsv` 没有这一列（按 G-30 本应如此）。
   因此 §4.3 只能给出单元数与入格门槛，**给不出格子数，也算不出 n_eff**。
   要补：在服务器上读该文件的 `grids` 列的逐面板分布（纯聚合，不含患者行），
   或在下一轮把 `grids` 的中位数与四分位加进公开快照。
2. **每个场的空间自相关强度（Moran's I）** 从未计算过——12-26 那轮没算，本审计也没算（需要坐标）。
   所以 §4.2 的 σ_true/σ_perm 只能定性论证，**给不出偏小的倍数**。
3. **`CR2`、`AICDA`、`RGS13`、`PECAM1`、`COL1A1` 在三套面板里的覆盖**未核实。
   §5.4 的表只核到本仓库记录里有实测依据的那些（`MS4A1`、`CD19`、`CCL21`、`LTB`、`ACKR1`、`FAP`）。
   要补：读面板 `var` 表（纯基因名，不读坐标）。
4. **`CD4_CXCL13` 细胞里邻近 `FAP⁺` 基质的比例**未知，所以 §5.5 的 CAF 混杂只能说"该查"，
   说不出量级。
5. **Takei 2026 的具体数字**（Th7R–Tpex 配对在 TLS 内的效应量、HEV 距离）本轮未取到原文，
   §5.1 只引了本仓库 12-25 记录里对该文的转述与其公开摘要层面的结论。
   同理 **Bull 2026（MuSpAn）、Hu 2024（CytoCommunity）、Chen 2024、van Rijthoven 2024、Zhang 2026、
   Rodriguez 2021、Schürch 2020、Liu 2024、Barnes 2026** 只读了摘要层面；
   **Schiller 2026、Bilous 2026、dos Santos Peixoto 2025（经预印本）、Barmpoutis 2021（经摘要的具体数字）
   取到了可引用的具体数字**，其余条目在正文中已按摘要层级陈述。
6. **Moses 2026（Wayfarer）是 bioRxiv 预印本**，未经同行评审，本文只用它作"尺度依赖是已知方法学问题"的佐证，
   不作判定依据。
7. **服务器一侧的任何核对都没做**：本审计是纯文档审计，没有在服务器上读过 12-26 的 run 目录
   （留言板可达、已读，但 run 目录按 G-03 不碰，且本轮无需读）。

---

## 10. 要不要写成新的护栏条目

建议写**一条**，放进 [`guardrails/modules.md`](../guardrails/modules.md)（空间共定位专题已在 G-43 那里），
因为它只在"做空间共定位 / 生态位分析"时才会犯：

```
- **G-56 格级或区域级空间相关的置换必须保留空间自相关，并报有效样本量**。切片内自由重排格子会破坏两个场各自的
  自相关结构，零分布的离散度小于真实抽样分布，p 偏小的幅度等于两者之比；按单元取中位数汇总**不能**消除这个比值。
  做法：环形平移或空间块置换（两版并报），并把 Moran's I 或 Clifford–Richardson / Dutilleul 的 n_eff 作为**描述性
  诊断**报出（按 G-10，不得用修正 t 的 p 或 CI 当证据）。原因：2026-12-26 的三联体 `200 µm` 网格读数用切片内格配对
  自由重排，被当成跨三癌种一致的"关键发现"，而该尺度在冻结预登记里既无判定规则，也无 G-43 匹配基因基线。
  这是 G-10 的空间版本。检查方法：报告任何格级 p 之前，先说清打乱的是什么、在什么范围内打乱、自相关有没有保留。
  → `docs/ICI_TRIAD_SPATIAL_SCALE_AUDIT_20261227.md` §4
  - 状态：现行。失效条件：无。
```

另外两件事**不建议**写成新条目，因为现有条目已经覆盖，只是没执行到位：

- "G-43 的匹配随机基因对照要覆盖全部尺度，含区域尺度" ——
  G-43 原文已说"在成像空间数据里判断两类细胞是否共定位之前"就要做，没有尺度限定；
  WS2 也已按四个半径执行。这里是**漏做**，不是规则缺口，写进本审计与运行记录即可。
- "判定规则必须覆盖所有要对外陈述的读数" ——
  G-11 已经管住"先写规则再跑"。本轮的问题是"写了规则但没覆盖这个读数，事后仍然陈述了它"，
  严格说是 G-11 的边界情形。建议在 G-11 的检查方法里加半句（不新增编号）：
  "**运行后逐条回对时，同时列出哪些已产出的读数不在判定规则覆盖范围内，这些读数一律标为探索性。**"
  这条修改按 `AGENTS.md` 的流程单独提交，不在本审计的提交里。

---

## 附：引用文献一览

| 文献 | 年份 | 期刊 | 本文用到的具体数字 |
|---|---|---|---|
| Schiller 等，Comparison and optimization of cellular neighbor preference methods for quantitative tissue analysis（COZI）；[DOI](https://doi.org/10.1038/s41467-026-71699-z) | 2026 | *Nature Communications* | 三种邻域定义（Delaunay / kNN / 欧氏半径）；r 与 k 为使用者参数；基准 k = 5，稳健性用半径 50 像素、k = 15 / 30；z 分数范围随邻域增大而增大；Squidpy 置换 n = 300；Kontextual 的 context-restricted permutation |
| dos Santos Peixoto 等，Characterizing cell-type spatial relationships across length scales（CRAWDAD）；[DOI](https://doi.org/10.1038/s41467-024-55700-1) | 2025 | *Nature Communications* 16:350 | 邻域半径 50 µm（Xenium 100 µm）；尺度 100–1,000 µm，步长 50 µm（脾到 1,750 µm）；格内打乱细胞类型标签、格边长 = 尺度、多网格偏移；Z 随尺度变号，A–B 约 800 µm、B–C 约 150 µm |
| Bilous 等，Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics（SPLIT）；[DOI](https://doi.org/10.1038/s41592-026-03089-8) | 2026 | *Nature Methods* | 41 张切片 / 27 供者；5K 面板约 60% 细胞因转录本过低不过 QC；溢出不成比例影响低 RNA 含量细胞（T 细胞）；默认 5 µm 扩张下肿瘤旁 T 细胞出现恶性/上皮签名虚假富集；"相邻"定义为质心距离 ≤ 15 µm |
| Mitchel 等，Impact and correction of segmentation errors in spatial transcriptomics | 2026 | *Nature Genetics* | 分割错误混杂大多数细胞状态下游分析，含邻居影响与配体–受体；影响常常主导结果 |
| Barmpoutis 等，TLS identification and density assessment on H&E-stained digital slides of lung cancer；[DOI](https://doi.org/10.1371/journal.pone.0251227) | 2021 | *PLoS ONE* | TLS 最小 45 个淋巴细胞、最小面积 **6,245 µm²**（等效直径 89 µm）；TLS 内密度 0.0128 ± 0.0026 个/µm²，TLS 外 0.004 ± 0.001 个/µm²（3 倍以上） |
| Dutilleul 等，Modifying the t Test for Assessing the Correlation Between Two Spatial Processes | 1993 | *Biometrics* | 两个自相关空间过程之间的相关检验需有效样本量；1,044 次引用 |
| Dale 等，Spatial Autocorrelation and Inferential Tests | 2025 | *Cambridge University Press* | doubly autoregressive 情形；受限随机化作为替代检验途径 |
| Moses 等，Wayfarer: A multiscale framework for spatial analysis of tumor progression（**预印本**） | 2026 | bioRxiv | 空间自相关与共定位都是尺度的函数；单一分辨率会漏掉粗尺度结构；LUAD Xenium |
| Bull 等，MuSpAn: a toolbox for multiscale spatial analysis | 2026 | *Nature Communications* | 多尺度空间分析为设计前提（摘要层级） |
| Hu 等，Unsupervised and supervised discovery of tissue cellular neighborhoods from cell phenotypes（CytoCommunity） | 2024 | *Nature Methods* | 可变尺寸 TCN、跨空间尺度（摘要层级） |
| Schürch 等，Coordinated Cellular Neighborhoods Orchestrate Antitumoral Immunity at the Colorectal Cancer Invasive Front | 2020 | *Cell* | CODEX 细胞邻域用 10 最近邻窗口；140 个组织区域 / 35 患者 / 56 标志 |
| Liu 等，Single-cell and spatial transcriptome analyses reveal tertiary lymphoid structures… in nasopharyngeal carcinoma | 2024 | *Nature Communications* | `CXCL13⁺` CAF、干样 `CXCL13⁺CD8⁺` T、B 与 Tfh 构成 TLS；343,829 细胞 + 31,316 空间点 |
| Barnes 等，Characterization of cancer-associated fibroblast populations that promote TLS formation in murine melanoma | 2026 | *Frontiers in Immunology* | 腹腔 B16-OVA 中 `CXCL13` 由一群 CAF 独家表达；白喉毒素消融后 B 细胞不聚集、肿瘤更大 |
| Rodriguez 等，Immune mechanisms orchestrate tertiary lymphoid structures in tumors via cancer-associated fibroblasts | 2021 | *Cell Reports* | CAF 依赖 `CXCL13` 招募 LTα1β2⁺ B 细胞；免疫治疗诱导更多更大的 TA-TLS；317 次引用 |
| Chen 等，Deep learning on TLS in H&E predicts cancer prognosis and immunotherapy response | 2024 | *npj Precision Oncology* | TLS 分割 Dice 0.91 内测 / 0.866 外测；6,140 患者 / 16 瘤种；TLS 比率与 B 细胞水平及 `CXCL13` 表达相关 |
| van Rijthoven 等，Multi-resolution deep learning characterizes TLS and their prognostic relevance | 2024 | *Communications Medicine* | HookNet-TLS，n = 1,019 张手工标注 TCGA 切片，三个瘤种 |
| Zhang 等，The formation and function of tertiary lymphoid structures | 2026 | *Biomarker Research* | TLS 成熟连续谱；`CXCL13`/`CCL19`/`CCL21` 与淋巴毒素轴 |
| Takei 等，Th7R | 2026 | *Nature Communications* | Th7R（IL-7RʰⁱCCR6⁺，表达 LTβ 与 `CXCL13`）与 Tpex 空间配对、与 HEV 相关、TLS 内共定位（**本轮只读到摘要层级与本仓库 12-25 的转述**） |

文献检索经 Consensus 与 PubMed / PubMed Central；标 DOI 链接的条目取到了全文或可引用的具体数字。
