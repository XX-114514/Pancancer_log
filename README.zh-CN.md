<a name="top"></a>

<a name="progress"></a>

# Atlas31｜泛癌髓系与基质特征的预后关联及血管邻域的空间分布

**研究工作稿** · 2026 年 12 月 27 日 · [English](README.md) · [完整英文论文](MANUSCRIPT.md) · [证据核查](VALIDATION.zh-CN.md) · [图表与数据](assets/publication/atlas31_article/README.md)

[图谱](#fig1) · [实质细胞程序](#fig2) · [泛癌预后](#fig3) · [空间邻域](#fig4) · [克隆动态](#fig5) · [治疗队列](#fig6) · [F9 恶性–TME](#f9) · [讨论](#discussion) · [方法](#methods)

<a name="abstract"></a>

## 摘要

**目的**　探究泛癌单细胞图谱中共同变化的细胞状态能否在组织切片、患者随访和治疗前后取样中得到相互印证。

**方法**　合并统计 2,375,295 个微环境细胞与按 Annotation 1 判定的 855,360 个恶性细胞，共计 **3,230,655 个细胞**。以微环境中已定义的 13 个候选模块为基础，分析其与 8 个实质细胞表达程序的相关性。结合 TCGA、三癌种 Xenium、配对免疫治疗图谱及外部免疫检查点抑制剂（ICI）队列，分别评价预后、局部组成、克隆变化和治疗结局。

**结果**　104 项程序比较中，48 项通过置换检验及多重校正。巨噬细胞–成纤维细胞评分 CM08 和内皮–髓系评分 CM04 均与三个不良预后终点相关，总生存风险比分别为 1.169 和 1.105。血管模块与黑色素瘤和肾癌局部邻域的组成相似。71 名患者的肿瘤 CD8 克隆扩增比例变化与 CXCL9 髓系程序变化相关（ρ = 0.474，q = 0.0105）。外部 ICI 队列中，CM03 与较低的合并事件风险相关（HR = 0.838），13 项应答比较均未通过多重校正。

**结论**　髓系与基质评分的预后关联最一致。血管组成和炎症动态分别提供组织和时间维度的证据。现有数据尚不足以据此选择治疗方案。

**关键词**　肿瘤微环境 · 泛癌单细胞图谱 · 空间转录组 · 生存分析 · 免疫检查点抑制剂

## 引言

[泛癌生态型研究](https://doi.org/10.1016/j.cell.2021.09.014)已经发现多种细胞状态会在不同肿瘤中共同出现。[结直肠癌空间研究](https://doi.org/10.1038/s41467-022-29366-6)进一步显示，特定巨噬细胞与成纤维细胞可在组织中相邻。我们关注的是，这类信号跨越测量尺度时，哪些信息还能保留？例如，一块活检组织中只要基质含量高，相关表达评分就可能升高，即使两类细胞分处不同区域。

我们先从单细胞图谱中寻找与实质细胞程序共同变化的细胞状态，再检验相应表达评分与生存结局的关系（图 1–3）。接着回到切片，检查哪些组成确实出现在局部邻域（图 4）。最后利用治疗前后配对取样和外部治疗队列，分别检验免疫状态是否同步变化，以及这些变化或评分能否区分临床结局（图 5–6）。

## 结果

<a name="fig1"></a>

### 1　微环境与恶性细胞共同构成 323 万细胞参照图谱

Atlas31 的十个微环境谱系和 [Tissue 分区](runs/20261219_atlas31_l2_fine_v1.md)分别计数。按 Annotation 1，Tissue 分区中有 855,360 个细胞判为恶性，约占合并图谱的 26.5%。这个比例受各研究的取样和富集策略影响，不能用于估计肿瘤纯度。

[![Atlas31 谱系与细胞状态图谱](assets/publication/atlas31_article/fig1.png)](assets/publication/atlas31_article/fig1.png)

**图 1A｜Atlas31 微环境谱系与细胞状态图谱**　**a**，50 万个抽样细胞的 UMAP，按谱系着色，灰色为主分析排除的簇，图例中的谱系计数对应入选的 136 个簇。**b**，谱系标记基因点图。点面积表示表达该基因的细胞占比，颜色表示平均表达量与该基因最高均值之比。**c**，十个谱系分别降维的结果。沿用发布版原图。

[![Atlas31 · L4 + Tissue](assets/publication/atlas31_article/fig1b.png)](assets/publication/atlas31_article/fig1b.png)

**图 1B｜合并图谱的组成与恶性判定**　左图为微环境和恶性细胞总量。右图将 1,298,452 个 Tissue 细胞分为恶性、不确定、非恶性、未匹配四类，只有红色部分纳入左图。两图的红色部分是同一批细胞。图 1A 的 UMAP 仅覆盖微环境。[SVG](assets/publication/atlas31_article/fig1b.svg)

[Atlas31 L4 v1.4](releases/atlas31_L4_v1.4/README.md) 将 2,375,295 个细胞分为 159 个簇。排除质量等级 Q 和单一来源占比达到一半的簇后，136 个簇、2,333,627 个细胞进入候选集。

进一步要求样本元数据匹配后，[2,152,883 个微环境细胞](runs/20261222_atlas31_v14_downstream.md)进入组成分析，涉及 1,128 个分析单元、913 个患者标识、65 个来源和 34 个癌种代码。后续程序相关分析还需满足实质细胞测量要求，实际可用单元更少。

图 1a 展示各谱系在共同嵌入中的位置。图 1b 需要同时看点的大小和颜色，区分广泛表达与少数细胞高表达。图 1c 中每个谱系单独降维，不同小图之间的距离没有组织空间含义。跨谱系比较因此转向同一样本内各状态的组成。

<a name="fig2"></a>

### 2　哪些微环境特征与实质细胞程序共同变化？

在最多 53 个来源、860 个采样单元中，13 个模块与 8 个实质细胞程序组成 104 项比较，其中 48 项达到置换 q < 0.05。CM03 与实质细胞干扰素程序的相关较强（ρ = 0.413），CM04 和 CM08 与缺氧及部分上皮间质转化（pEMT）正相关，CM06 和 CM07 与 IFN 和 MHC 程序呈较弱负相关。

[![实质细胞程序与表达签名的谱系组成](assets/publication/atlas31_article/fig2.png)](assets/publication/atlas31_article/fig2.png)

**图 2｜实质细胞程序与表达签名的谱系组成**　**a**，13 个模块与 8 个实质细胞程序的偏秩相关，圆点标示 104 项比较中置换 BH q < 0.05 的结果。基于欧氏距离的平均连接聚类仅用于排列行，色条标示原质量检查结果。**b**，每项 30 基因签名中各谱系贡献的基因数。 [SVG](assets/publication/atlas31_article/fig2.svg)

**为什么保留没有通过筛选的模块？** 为了让读者看到完整的事后探索范围。只有 CM01、CM05、CM09、CM10 通过[原始质量检查](runs/20261223_atlas31_v14_cluster13.md)。CM03、06、07 与技术覆盖度相关，原分析按技术伪影处理。CM04、08 对随机种子敏感。下文的表达评分可以单独评价，原始模块能否稳定重建仍待验证。

实质细胞评分混合了恶性与正常成分，不能单独定位到恶性细胞。CM08 和 CM04 与缺氧的偏相关分别为 0.222 和 0.271，在 53 个来源中分别有 46 个和 43 个与合并估计同向。图 2b 显示，整块组织的评分可能同时包含多个谱系的贡献。因此，下一步直接检验评分与生存的关系，缺氧是否诱导了这些状态仍需单独研究。

<a name="fig3"></a>

### 3　髓系与基质评分在三个预后终点上方向一致

在 TCGA 的 9,164 名有评分患者中，只有 **CM08（SPP1/TREM2 巨噬细胞与成纤维细胞）** 和 **CM04（SELE 内皮与髓系细胞）** 在三个终点各自校正后均达到置换 q = 0.013。总生存分析中，评分每升高一个标准差，风险比分别为 1.169 和 1.105。

**表 1｜TCGA 各终点的可分析人群和效应量**　按癌种分层，评分每升高一个标准差对应的风险比（HR）。95% 置信区间仅作描述。最后一列依次给出 CM08 和 CM04 的 HR 大于 1 的癌种数。

| 终点 | 患者数 / 事件数 | 癌种数 | CM08 HR (95% CI) | CM04 HR (95% CI) | HR > 1 的癌种数 |
|---|---:|---:|---:|---:|---:|
| 总生存（OS） | 8,518 / 2,631 | 27 | 1.169 (1.123–1.217) | 1.105 (1.061–1.151) | 20 / 18 |
| 无进展间期（PFI） | 9,051 / 3,006 | 32 | 1.132 (1.091–1.175) | 1.072 (1.032–1.113) | 23 / 23 |
| 疾病特异性生存（DSS） | 7,127 / 1,752 | 24 | 1.212 (1.152–1.274) | 1.130 (1.075–1.188) | 20 / 19 |

[![TCGA 进展与生存结局](assets/publication/atlas31_article/fig3.png)](assets/publication/atlas31_article/fig3.png)

**图 3｜TCGA 进展与生存结局**　**a**，按癌种分层、未调整协变量的 log₂ HR，星号表示各终点内置换 q < 0.05。**b**，年龄与泛免疫评分调整前后的风险比。**c**，按 CM08 效应排序的 27 个癌种总生存风险比及描述性 95% 区间，横轴为对数刻度。 [SVG](assets/publication/atlas31_article/fig3.svg)

三个终点的患者存在重叠，六项检验达到相同的置换分辨率下限，不能视作六次独立验证。CM08 在 27 个癌种中有 20 个 OS 风险比大于 1，癌种间异质性较大（I² = 75%）。分期、肿瘤纯度和通用基质评分能否解释这些关联，是下一步临床验证的重点。

图 3b 中，校正年龄和泛免疫评分后，CM08 对 OS、PFI、DSS 的 HR 依次为 1.290、1.238、1.348，CM04 为 1.168、1.124、1.196。这些是描述性估计，三个终点分别纳入 8,518、9,051、7,127 人。回到黑色素瘤组织，两项评分对应的模块均与富含巨噬细胞的 CN04 相似（余弦分别为 0.865、0.695）。这种重叠提示，仍需将两项评分放进同一模型，检验各自能增加多少预后信息。

<a name="fig4"></a>

### 4　血管邻域提供了最清晰的空间对应

[![TNBC 组织形态、Xenium 生态位和四个视野的细胞状态](assets/publication/atlas31_article/fig4a.png)](assets/publication/atlas31_article/fig4a.png)

**图 4A｜新辅助化疗前 TNBC 的 H&E 与 Xenium 空间图（Yan 等原图节选）**　**g**，每幅苏木精–伊红（H&E）染色图下方为对应的生态位图，黑框定位 W1–W4。**h、i** 从上到下、**j、k** 从左到右依次为组织形态、生态位和细胞状态。旁侧条形图统计目标生态位内各状态的细胞数。比例尺为 100 μm。原图裁切重排，标签与比例尺保留。[图源核查](assets/publication/atlas31_article/README.md#histology)

> Adapted from Yan Y et al., *Nature* (2026), [Fig. 5g–k](https://doi.org/10.1038/s41586-026-10469-9), © The Author(s) 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Panels cropped and rearranged with original labels and scale bars retained.

**同样是密集的小深染细胞，免疫组成有何不同？** W1 和 W2 的 H&E 均可见密集深染的细胞核。沿同一视野向下读，W1 的红色 N2 区域（360 个细胞）可见干扰素相关 T 细胞和巨噬细胞。W2 的橙色 N9 区域（403 个细胞）则以 B 细胞为主，呈淋巴样聚集。区分这两类炎症环境依赖 Xenium 分子注释，单凭核密度无法判定 IFN 活性。

**相似的恶性程序周围有哪些不同细胞？** W3 的 N4 区域（68 个细胞）和 W4 的 N8 区域（45 个细胞）均可见原文标为 M10 的 EMT 相关肿瘤细胞。前者伴血管生成相关巨噬细胞，后者可见癌相关成纤维细胞。两个视野提示同一恶性状态可以出现在不同的局部环境中。图中计数只描述作者选取的局部区域，无法估计队列中的发生率或疗效。

**从局部视野转向全队列。** Yan 等划分了十种生态位（N1–N10）。我们复用同一 TNBC 研究的数据，以每个细胞周围 10 个近邻的组成为基础，在三个癌种内分别聚类，得到 TNBC 8 类、黑色素瘤 12 类、肾癌 8 类细胞邻域（CN）。目前缺少将本次 CN 标签配准至原切片的坐标变换。图 4A 提供组织学参照，图 4B 的统计来自全队列汇总表。两套编号不能直接互换，原图也不能作为独立病理验证。

我们在三阴性乳腺癌（TNBC）、黑色素瘤（MEL）和肾细胞癌（RCC）的 6,531,369 个 Xenium 细胞中分别识别邻域。黑色素瘤周细胞与尖端内皮邻域同 CM06 的余弦为 0.824。黑色素瘤和肾癌的内皮与成纤维细胞邻域同 CM07 的余弦分别为 0.917 和 0.874。

炎症邻域的情况不同。三个癌种都可见 CXCL9 髓系与 T 细胞相关邻域，但与 CM03 的相似度仅为 0.218–0.345，最高匹配分别落在三个不同的模块上。

[![三个癌种的空间细胞邻域](assets/publication/atlas31_article/fig4.png)](assets/publication/atlas31_article/fig4.png)

**图 4B｜三个癌种的空间细胞邻域**　**a**，全部 28 个邻域的标准化程序均值，色标截于 ±2。**b**，与 13 个模块的组成余弦相似度，圆点标示每行最高值。**c**，各组织区室的细胞占比。邻域编号仅在同一癌种内有效。**d、e**，TNBC 化疗应答组间的邻域比例中位数，以及调整后的 pCR 减 RD 差值。 [SVG](assets/publication/atlas31_article/fig4.svg)

**沿图 4B 同一行横向读图。** TNBC 的周血管 CN03 与 CM06、CM07 的余弦分别为 0.664 和 0.648，只看最高值的圆点会掩盖二者接近的程度。CN03 和炎症 CN08 各有 71.5% 和 73.5% 的细胞落在基质或边缘区，CN08 中仅 10.2% 位于 B 细胞聚集区。这说明两类邻域可共享大体解剖区室，区分它们需要看局部细胞组成。[区室统计](runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/TNBC_Xenium5K/cn_centroids_k10.tsv)合并所有细胞，细胞数多的样本贡献更大。图 d、e 则回到患者层面比较应答组。

#### 化疗队列中的两种邻域

[Yan 等人的 TNBC 研究](https://doi.org/10.1038/s41586-026-10469-9)在新辅助化疗前取材。下表比较病理完全缓解（pCR，25 人）与残留病灶（RD，19 人）两组的邻域比例中位数。

| 邻域 | pCR | RD | 协变量调整后 P | BH q |
|---|---:|---:|---:|---:|
| CN08 炎症邻域 | 5.95% | 3.37% | 0.0390 | 0.156 |
| CN03 周血管邻域 | 13.84% | 15.55% | 0.0362 | 0.156 |

两项比较均未通过多重校正。这里复用了已发表的化疗队列，不能据此推断免疫治疗耐药。

<a name="fig5"></a>

### 5　CD8 克隆扩增与 CXCL9 髓系程序同步变化

CM03 与实质细胞 IFN 及 MHC 程序的偏相关分别为 0.413 和 0.236。其 30 个基因来自八个谱系，只有两个归入树突状细胞。由此推算浆细胞样树突状细胞丰度会混入其他谱系的干扰素应答。三个癌种的炎症邻域与 CM03 的匹配较弱，因此我们转向配对取样，检验炎症信号是否随 T 细胞克隆动态共同变化。

配套的免疫治疗图谱包含 16 个队列、400 名患者。具备连续肿瘤取样和相应评分的 5 个来源、71 名患者中，属于扩增克隆的 CD8 细胞比例变化与 CXCL9 髓系程序变化呈正相关（**ρ = 0.474，置换 q = 0.0105**）。这里把出现至少两次的克隆计为扩增克隆。

[![克隆动态与免疫程序](assets/publication/atlas31_article/fig5.png)](assets/publication/atlas31_article/fig5.png)

**图 5｜克隆动态与免疫程序**　**a**，三种 TCR 指标与七种程序变化的相关性，星号表示 21 项比较中 BH q < 0.05。**b**，扩增比例变化、有效患者数及 q 值。**c、d**，影像终点（41–76 对）和病理终点（59–62 对）下应答者（R）与无应答者（NR）的配对变化均值。**e**，混合模型的时间与应答交互系数，两个终点各自的九项比较均未通过 5% FDR。 [SVG](assets/publication/atlas31_article/fig5.svg)

这一分析考察患者内两项变化是否同步。[独立的严格检验](runs/20261227_ici_clonal_multisource_closeout_v1.md)未支持克隆扩增与病理应答的关联，影像终点因有效人数不足而无法评价。

图 5e 中，GZMK 相关状态减去终末耗竭状态的时间与应答交互系数在影像和病理终点同向（q 分别为 0.220、0.080）。图 a 中的正相关可能在应答者和无应答者中同时存在。要判断两组的变化轨迹是否不同，需要看交互项。

<a name="fig6"></a>

### 6　免疫治疗结局的估计受队列构成影响

在 5 个外部免疫检查点抑制剂（ICI）队列中，4 个提供生存记录，4 个提供应答记录。CM03 在 3 个总生存队列中的合并 HR 为 0.835。CM06 在应答者中的评分偏低（Hedges g = −0.307），13 个应答比较均未达到模型 q < 0.05。

**表 2｜外部 ICI 队列中的炎症与血管评分**　生存模型合并三个 OS 队列和一个无进展生存队列。应答模型纳入 107 名应答者和 337 名无应答者，g 表示应答者减去无应答者的标准化差异。每个终点均对全部 13 项评分进行校正。

| 终点 | 评分 | 合并效应 | 95% 模型区间 | 模型 q |
|---|---|---:|---:|---:|
| 生存 | CM03 | HR 0.838 | 0.749 – 0.936 | 0.024 |
| 生存 | CM06 | HR 1.158 | 0.836 – 1.603 | 0.586 |
| 生存 | CM07 | HR 1.079 | 0.903 – 1.290 | 0.586 |
| 应答 | CM03 | g 0.279 | 0.058 – 0.501 | 0.082 |
| 应答 | CM06 | g -0.307 | -0.529 至 -0.086 | 0.082 |
| 应答 | CM07 | g -0.234 | -0.456 至 -0.013 | 0.123 |

[![外部 ICI 队列及敏感性分析](assets/publication/atlas31_article/fig6.png)](assets/publication/atlas31_article/fig6.png)

**图 6｜外部 ICI 队列及敏感性分析**　**a、b**，13 项评分的合并生存 HR 及应答效应量。**c、d**，CM03 与 CM06 的逐队列效应，方块随样本量增大，菱形为合并估计。**e、f**，每行去掉标注的队列。去掉 Jung2019 后仅余 OS。横线为描述性 95% 区间，g 为负表示应答者评分较低。 [SVG](assets/publication/atlas31_article/fig6.svg)

混合生存终点分析纳入 487 人、321 个事件，只有 CM03 的模型 q < 0.05（HR = 0.838，q = 0.024）。仅限总生存时仍保留 460 人、300 个事件，两项估计高度共享数据。CM06 的应答比较 q = 0.082。图 6e、f 逐一剔除队列，用于评估单个来源对这些结论的影响。

IMvigor210 在 CM03 生存与 CM06 应答模型中的权重分别为 72.8% 和 66.3%。去掉该来源后，混合生存终点 HR 为 0.864（0.649–1.151），应答 g 为 −0.206（−0.588 至 0.176）。方向保留，区间均跨越无效值。[全部 130 项估计](assets/publication/atlas31_abc/sensitivity.tsv)

<a name="discussion"></a>

## 讨论｜从组织定位到临床解释

既往研究已报道[多细胞生态](https://doi.org/10.1016/j.cell.2021.09.014)、[巨噬细胞与成纤维细胞的空间关联](https://doi.org/10.1038/s41467-022-29366-6)和[不同治疗方案下的血管生成特征](https://doi.org/10.1038/s41591-018-0053-3)。本研究用同一组候选观察这些证据能否相互印证。组织中容易识别的周血管结构，在 ICI 队列中尚未提供明确的应答信息。预后关联最一致的两项评分，其原始模块仍需要独立重建。

既往免疫聚集区和辅助性 T 细胞生态位研究提示，邻近细胞的身份可能影响局部免疫功能 [4,5,7]。在本研究中，CXCL9 髓系邻域常伴 CXCL13 相关 CD4 或耗竭相关 CD8 信号，但[空间自相关分析](runs/20261227_ici_triad_grid_autocorr_v1.md)与[外部配对分析](runs/20261226_ici_triad_external_validation_v1.md)尚未确认稳定的三细胞结构。现有配体–受体检验中，650 项均未通过伪汇总层面的多重校正，因而无法推断信号传递方向。

**局限性**　原始模块的稳定性和技术覆盖度影响细胞层面的解释。整块组织评分同时受肿瘤转录和细胞比例影响。CM07 与缺氧呈负相关（ρ = −0.241），血管丰富不能直接代表缺氧。ICI 队列缺少可用于估计治疗交互作用的统一对照组，临床获益仍需与已有炎症评分进行比较 [8,11,12]。

要直接验证组织定位，下一步应在同一切片上配准 H&E 与 Xenium 坐标，通过组织标志检查对齐质量，再在基质含量相近的区域内比较巨噬细胞与成纤维细胞的邻近程度。要判断评分能否预测免疫治疗获益，还需要具有对照治疗组的数据，并预先指定评分与治疗的交互检验。

<a name="conclusion"></a>

## 结论

预后、组织定位和克隆动态分别支持髓系–基质、血管和炎症三个研究方向。下一步最有价值的检验是固定 CM04 和 CM08 的基因集合，在分期、肿瘤纯度、免疫及基质含量可比的独立患者中，检验加入内皮–髓系评分后是否改善预后估计。[完整验证计划](VALIDATION.zh-CN.md)

<a name="methods"></a>

## 材料与方法

### 研究设计与恶性细胞计数

本研究为[事后探索性分析](docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md)。依据 [Atlas31 分区](runs/20261220_atlas31_hierarchy_v2.md)，以 group 和 cluster 联合匹配 L4 注释。Tissue 细胞按分析单元与条码末段匹配，未匹配者再按单元内唯一条码核心串匹配。后续 [CNV 重判](runs/20261220_cnv_recall_v1.md)在更广的 integration v2 数据中判定 928,769 个恶性细胞，公开汇总未给出与 Atlas31 Tissue 的精确交集。因此合并计数沿用可追溯的 Annotation 1。此次未重新计算联合 UMAP，也未将恶性细胞加入原 13 个模块重新拟合。

### 实质细胞程序与微环境评分

[表达提取脚本](scripts/atlas31_v14/confound_extract.py)按文库汇总通过基础过滤的上皮、黑色素、肝、神经内分泌和其他恶性细胞。要求至少 50 个实质细胞和 1,000 个实质细胞 UMI。表达量经 log₂(CPM + 1) 转换，每个基因至少在 20 个单元中测得才进行标准化。八个程序各含 12 个候选基因 [9]，按可用基因覆盖度过滤。对模块活性和程序评分取秩，调整来源、癌种、捕获范围和实质细胞测序深度。原表 Mal_ 前缀表示程序定义，细胞提取没有限定恶性判定阳性。

### 统计分析

| 数据 | 分析单位与统计方法 |
|---|---|
| [Atlas31 与 TCGA](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) | 样本内模块活性与实质细胞程序做偏秩相关，来源内置换 2,000 次。TCGA 按癌种分层拟合 Cox 模型，每个终点对 13 项检验做 BH 校正。 |
| [空间邻域](runs/20261227_rerun_trackB_xenium_cn_v1.md) | 基于 10 个近邻的组成按癌种聚类。TNBC 调整测序深度和恶性细胞比例后，按患者比较 8 个邻域。 |
| [CD8 克隆动态](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) | 治疗前后变化分别在来源内中心化，合并计算 Spearman 相关。来源内置换 2,000 次。 |
| [ICI 外部队列](docs/ATLAS31_ABC_AGGREGATE_AUDIT.md) | 用限制最大似然法合并效应量。混合生存分析含 3 个 OS 队列和 1 个无进展生存队列。模型区间及 q 值仅作描述。 |

每个模块选取 30 个谱系相关基因，在癌种或队列内取可用基因标准分的均值。TCGA 各终点要求每个纳入癌种至少有 30 名患者和 10 个事件 [14]。敏感性模型加入年龄及由 PTPRC、CD3D、CD8A、C1QA、MS4A1 构成的免疫评分。空间组成余弦排除恶性和非恶性上皮维度，TNBC 每种设定使用 5,000 次置换。外部 ICI 分析中，IMvigor210、Hugo2016、Rose2021 提供两类结局，Riaz2017 仅纳入应答分析，Jung2019 仅纳入生存分析。各队列对疾病稳定的归类存在差异。

TCGA 实现使用 500 次癌种内置换，协议要求 1,000 次。现有汇总表不能核实成功拟合次数。上述三类特征为事后归纳，不能据此将患者分为互斥亚型。

<a name="data"></a>

## 数据与代码可用性

[六幅主图与源表](assets/publication/atlas31_article/README.md) · [绘图代码](scripts/plot_atlas31_article.py) · [论文参考文献](MANUSCRIPT.md#references) · [研究记录](STATUS.md)

## 声明

本稿基于已存档的汇总分析，未公开患者级记录。投稿前需逐队列补齐原始研究引用、伦理与数据使用依据，核实队列重叠，并由作者确认署名、单位、贡献、经费和利益冲突。

<a name="references"></a>

## 参考文献

1. Luca BA et al. [Atlas of clinically distinct cell states and ecosystems across human solid tumors](https://doi.org/10.1016/j.cell.2021.09.014). Cell (2021).
2. Yang X et al. [Single-cell profiling defines cellular ecosystems and malignant cell state coupling across pan-cancer tumor microenvironments](https://doi.org/10.1186/s12943-026-02741-3). Molecular Cancer (2026).
3. Jerby-Arnon L, Regev A. [DIALOGUE maps multicellular programs in tissue from single-cell or spatial transcriptomics data](https://doi.org/10.1038/s41587-022-01288-0). Nature Biotechnology (2022).
4. Pelka K et al. [Spatially organized multicellular immune hubs in human colorectal cancer](https://doi.org/10.1016/j.cell.2021.08.003). Cell (2021).
5. Cho KS et al. [Pan-cancer spatial atlas of tertiary lymphoid structures](https://doi.org/10.1126/science.adz2742). Science (2026).
6. Bill R et al. [CXCL9:SPP1 macrophage polarity identifies a network of cellular programs that control human cancers](https://doi.org/10.1126/science.ade2292). Science (2023).
7. Magen A et al. [Intratumoral dendritic cell–CD4⁺ T helper cell niches enable CD8⁺ T cell differentiation following PD-1 blockade in hepatocellular carcinoma](https://doi.org/10.1038/s41591-023-02345-0). Nature Medicine (2023).
8. Ott PA et al. [T-cell-inflamed gene-expression profile, programmed death ligand 1 expression, and tumor mutational burden predict efficacy in patients treated with pembrolizumab across 20 cancers](https://doi.org/10.1200/JCO.2018.78.2276). Journal of Clinical Oncology (2019).
9. Gavish A et al. [Hallmarks of transcriptional intratumour heterogeneity across a thousand tumours](https://doi.org/10.1038/s41586-023-06130-4). Nature (2023).
10. Qi J et al. [Single-cell and spatial analysis reveal interaction of FAP⁺ fibroblasts and SPP1⁺ macrophages in colorectal cancer](https://doi.org/10.1038/s41467-022-29366-6). Nature Communications (2022).
11. McDermott DF et al. [Clinical activity and molecular correlates of response to atezolizumab alone or in combination with bevacizumab versus sunitinib in renal cell carcinoma](https://doi.org/10.1038/s41591-018-0053-3). Nature Medicine (2018).
12. Motzer RJ et al. [Molecular subsets in renal cancer determine outcome to checkpoint and angiogenesis blockade](https://doi.org/10.1016/j.ccell.2020.10.011). Cancer Cell (2020).
13. Yan Y et al. [Ecotypes of triple-negative breast cancer in response to chemotherapy](https://doi.org/10.1038/s41586-026-10469-9). Nature (2026). [GSE348499](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348499).
14. Liu J et al. [An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics](https://doi.org/10.1016/j.cell.2018.02.052). Cell (2018).

<a name="extended"></a>
<a name="supplement"></a>

## 扩展结果与前期工作

[全模块临床对照](assets/publication/atlas31_abc/overview.png) · [干扰素专题](IFN_20261227.md) · [双尺度论文](PREPRINT_20261214.zh-CN.md) · [前期进展](docs/homepage/PROGRESS_20261227.md) · [数据目录](docs/homepage/DATA_AND_FIGURES_20261227.md)

<a name="f9"></a>

### 恶性–TME 耦合因子 F9 与三癌种 Xenium 5K 空间验证（`integration_v2`）

在 `integration_v2`（4,720,931 个细胞、1,150 个样本单元、65 个来源）的 6 视图伪批量 MOFAcell 分解中，**F9** 是唯一通过全部预登记门控的恶性–TME 耦合因子（恶性缺氧/p-EMT/鳞状状态 ↔ 炎性 CAF / *SPP1*–*CXCL1–3* 巨噬 / 活化 Treg–*CXCL13* / *PGF* 血管生成内皮），在 CNV `hc`/`strict` 分档复查中保留 94–100% 且在 CNV-strict 全量重拟合中重现（|*r*| = 0.929）。在 TNBC、RCC 与黑色素瘤三套 Xenium 5K 数据上，切片内 100 µm 方格局部共变（**SP1**）与离最近血管距离的缺氧梯度（**SP2**）排除了「纯离体缺血伪影」的解释。**局限**：F9 停留在旧版 `integration_v2`；升级至 Atlas31 L4 v1.4 后，MOFAcell（10 个 TME 视图）仅通过被应激主导的 Factor1/5，尚未接入恶性视图。

[![F9 恶性–TME 耦合与 Xenium 5K 空间验证](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.png)](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.png)

**附图 S-F9. 泛癌恶性–TME 耦合因子 F9 与三癌种 Xenium 5K 空间验证。** **A**，6 视图 × 10 因子方差解释（*R*²）与五项预登记门控。**B**，五个活跃视图的 F9 正/负极载荷及与 Gavish 2023 恶性元程序的关联（*n* = 994 单元）。**C**，应激与共享基因剥离（保留 71–88%）、CNV 置信分档（保留 94–100%）与跨设定/CNV-strict 重拟合匹配。**D**，匿名示例 TNBC 切片的 100 µm 空间网格（标尺 1 mm）。**E**，TNBC（44 例患者）、RCC（10 例患者 / 42 切片）和黑色素瘤（15 切片）的 SP1 局部共变（完整 F9 与谱系特异签名）及敏感性核查。**F**，SP2 离最近内皮细胞距离分档（0–25 至 >200 µm）的恶性缺氧轨迹及恶性特异零分布校正梯度 Δ*ρ*（TNBC 与黑色素瘤通过；RCC 在 VHL/HIF 组成性激活背景下不显著）。[矢量 PDF](assets/publication/f9_malignant_tme_spatial/Figure_F9_Malignant_TME_Spatial.pdf) · [图件来源说明](assets/publication/f9_malignant_tme_spatial/README.md) · [MOFAcell 报告](runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md) · [TNBC 空间检验](runs/20261209_F9_spatial_TNBC_v1.md) · [RCC/MEL 空间重复](runs/20261209_F9_spatial_replication_RCC_MEL_v1.md)
