<a name="top"></a>

<a name="progress"></a>

# Atlas31｜泛癌微环境中的髓系、血管与炎症特征

**研究工作稿** · 2026 年 12 月 27 日 · [English](README.md) · [完整英文论文](MANUSCRIPT.md) · [证据核查](VALIDATION.zh-CN.md) · [图表与数据](assets/publication/atlas31_article/README.md)

[图谱](#fig1) · [恶性程序](#fig2) · [泛癌预后](#fig3) · [空间邻域](#fig4) · [克隆动态](#fig5) · [治疗队列](#fig6) · [讨论](#discussion) · [方法](#methods)

<a name="abstract"></a>

**同一组微环境特征，能否同时解释组织结构和患者结局？** 我们从泛癌单细胞图谱的 13 个候选模块出发，分别考察恶性细胞状态、切片中的细胞邻域，以及患者的随访和治疗记录。

<a name="fig1"></a>

[![Atlas31 谱系与细胞状态图谱](assets/publication/atlas31_article/fig1.png)](assets/publication/atlas31_article/fig1.png)

**图 1｜Atlas31 谱系与细胞状态图谱**　**a**，50 万个抽样细胞的 UMAP，按谱系着色，灰色为主分析排除的簇，图例中的谱系计数对应入选的 136 个簇。**b**，谱系标记基因点图。点面积表示表达该基因的细胞占比，颜色表示平均表达量与该基因最高均值之比。**c**，十个谱系分别降维的结果。沿用发布版原图。

## 1　从 237 万个细胞建立共同参照

[Atlas31 L4 v1.4](releases/atlas31_L4_v1.4/README.md) 将 2,375,295 个细胞分为 159 个簇。排除质量等级 Q 和单一来源占比达到一半的簇后，136 个簇、2,333,627 个细胞进入候选集。

我们在不同数据中保留各自的测量单位。单细胞图谱记录样本内的状态组成，空间数据记录局部邻域，整块组织表达数据用多基因评分近似相关特征。

髓系与基质相关评分在三个预后终点上都与较差结局相关。血管模块在组织中有清晰的组成对应。治疗期间，CD8 克隆扩增比例的变化与 CXCL9 髓系程序同步。**这三项观察分别来自预后、空间和纵向测量，尚不足以指导免疫治疗选择。**

<a name="fig2"></a>

## 2　哪些微环境特征与恶性细胞程序共同变化？

在最多 53 个来源、860 个采样单元中，13 个模块与 8 个恶性程序组成 104 项比较，其中 48 项达到置换 q < 0.05。CM03 与恶性干扰素程序的相关较强（ρ = 0.413），CM04 和 CM08 与缺氧及部分上皮间质转化（pEMT）正相关，CM06 和 CM07 与 IFN 和 MHC 程序呈较弱负相关。

[![恶性细胞程序与表达签名的谱系组成](assets/publication/atlas31_article/fig2.png)](assets/publication/atlas31_article/fig2.png)

**图 2｜恶性细胞程序与表达签名的谱系组成**　**a**，13 个模块与 8 个恶性程序的偏秩相关，圆点标示 104 项比较中置换 BH q < 0.05 的结果。基于欧氏距离的平均连接聚类仅用于排列行，色条标示原质量检查结果。**b**，每项 30 基因签名中各谱系贡献的基因数。 [SVG](assets/publication/atlas31_article/fig2.svg)

**为什么保留没有通过筛选的模块？** 为了让读者看到完整的事后探索范围。只有 CM01、CM05、CM09、CM10 通过[原始质量检查](runs/20261223_atlas31_v14_cluster13.md)。CM03、06、07 与技术覆盖度相关，原分析按技术伪影处理。CM04、08 对随机种子敏感。下文的表达评分可以单独评价，原始模块能否稳定重建仍待验证。

<a name="fig3"></a>

## 3　髓系与基质评分在三个预后终点上方向一致

在 TCGA 的 9,164 名有评分患者中，只有 **CM08（SPP1/TREM2 巨噬细胞与成纤维细胞）** 和 **CM04（SELE 内皮与髓系细胞）** 在三个终点各自校正后均达到置换 q = 0.013。总生存分析中，评分每升高一个标准差，风险比分别为 1.169 和 1.105。

[![TCGA 进展与生存结局](assets/publication/atlas31_article/fig3.png)](assets/publication/atlas31_article/fig3.png)

**图 3｜TCGA 进展与生存结局**　**a**，按癌种分层、未调整协变量的 log₂ HR，星号表示各终点内置换 q < 0.05。**b**，年龄与泛免疫评分调整前后的风险比。**c**，按 CM08 效应排序的 27 个癌种总生存风险比及描述性 95% 区间，横轴为对数刻度。 [SVG](assets/publication/atlas31_article/fig3.svg)

三个终点分别为总生存（OS）、无进展间期（PFI）和疾病特异性生存（DSS），患者存在重叠。CM08 在 27 个癌种中有 20 个 OS 风险比大于 1，癌种间异质性较大（I² = 75%）。分期、肿瘤纯度和通用基质评分能否解释这些关联，是下一步临床验证的重点。

<a name="fig4"></a>

## 4　血管邻域提供了最清晰的空间对应

我们在三阴性乳腺癌（TNBC）、黑色素瘤（MEL）和肾细胞癌（RCC）的 6,531,369 个 Xenium 细胞中分别识别邻域。黑色素瘤周细胞与尖端内皮邻域同 CM06 的余弦为 0.824。黑色素瘤和肾癌的内皮与成纤维细胞邻域同 CM07 的余弦分别为 0.917 和 0.874。

炎症邻域的情况不同。三个癌种都可见 CXCL9 髓系与 T 细胞相关邻域，但与 CM03 的相似度仅为 0.218–0.345，最高匹配分别落在三个不同的模块上。

[![三个癌种的空间细胞邻域](assets/publication/atlas31_article/fig4.png)](assets/publication/atlas31_article/fig4.png)

**图 4｜三个癌种的空间细胞邻域**　**a**，全部 28 个邻域的标准化程序均值，色标截于 ±2。**b**，与 13 个模块的组成余弦相似度，圆点标示每行最高值。**c**，各组织区室的细胞占比。邻域编号仅在同一癌种内有效。**d、e**，TNBC 化疗应答组间的邻域比例中位数，以及调整后的 pCR 减 RD 差值。 [SVG](assets/publication/atlas31_article/fig4.svg)

### 化疗队列中的两种邻域

[Yan 等人的 TNBC 研究](https://doi.org/10.1038/s41586-026-10469-9)在新辅助化疗前取材。下表比较病理完全缓解（pCR，25 人）与残留病灶（RD，19 人）两组的邻域比例中位数。

| 邻域 | pCR | RD | 协变量调整后 P | BH q |
|---|---:|---:|---:|---:|
| CN08 炎症邻域 | 5.95% | 3.37% | 0.0390 | 0.156 |
| CN03 周血管邻域 | 13.84% | 15.55% | 0.0362 | 0.156 |

两项比较均未通过多重校正。这里复用了已发表的化疗队列，不能据此推断免疫治疗耐药。

<a name="fig5"></a>

## 5　CD8 克隆扩增与 CXCL9 髓系程序同步变化

配套的免疫治疗图谱包含 16 个队列、400 名患者。具备连续肿瘤取样和相应评分的 5 个来源、71 名患者中，属于扩增克隆的 CD8 细胞比例变化与 CXCL9 髓系程序变化呈正相关（**ρ = 0.474，置换 q = 0.0105**）。这里把出现至少两次的克隆计为扩增克隆。

[![克隆动态与免疫程序](assets/publication/atlas31_article/fig5.png)](assets/publication/atlas31_article/fig5.png)

**图 5｜克隆动态与免疫程序**　**a**，三种 TCR 指标与七种程序变化的相关性，星号表示 21 项比较中 BH q < 0.05。**b**，扩增比例变化、有效患者数及 q 值。**c、d**，影像终点（41–76 对）和病理终点（59–62 对）下应答者（R）与无应答者（NR）的配对变化均值。**e**，混合模型的时间与应答交互系数，两个终点各自的九项比较均未通过 5% FDR。 [SVG](assets/publication/atlas31_article/fig5.svg)

这一分析考察患者内两项变化是否同步。[独立的严格检验](runs/20261227_ici_clonal_multisource_closeout_v1.md)未支持克隆扩增与病理应答的关联，影像终点因有效人数不足而无法评价。

<a name="fig6"></a>

## 6　免疫治疗结局的估计受队列构成影响

在 5 个外部免疫检查点抑制剂（ICI）队列中，4 个提供生存记录，4 个提供应答记录。CM03 在 3 个总生存队列中的合并 HR 为 0.835。CM06 在应答者中的评分偏低（Hedges g = −0.307），13 个应答比较均未达到模型 q < 0.05。

[![外部 ICI 队列及敏感性分析](assets/publication/atlas31_article/fig6.png)](assets/publication/atlas31_article/fig6.png)

**图 6｜外部 ICI 队列及敏感性分析**　**a、b**，13 项评分的合并生存 HR 及应答效应量。**c、d**，CM03 与 CM06 的逐队列效应，方块随样本量增大，菱形为合并估计。**e、f**，每行去掉标注的队列。去掉 Jung2019 后仅余 OS。横线为描述性 95% 区间，g 为负表示应答者评分较低。 [SVG](assets/publication/atlas31_article/fig6.svg)

IMvigor210 在 CM03 生存与 CM06 应答模型中的权重分别为 72.8% 和 66.3%。去掉该来源后，混合生存终点 HR 为 0.864（0.649–1.151），应答 g 为 −0.206（−0.588 至 0.176）。方向保留，区间均跨越无效值。[全部 130 项估计](assets/publication/atlas31_abc/sensitivity.tsv)

<a name="discussion"></a>

## 讨论｜从组织定位到临床解释

既往研究已报道[多细胞生态](https://doi.org/10.1016/j.cell.2021.09.014)、[巨噬细胞与成纤维细胞的空间关联](https://doi.org/10.1038/s41467-022-29366-6)和[不同治疗方案下的血管生成特征](https://doi.org/10.1038/s41591-018-0053-3)。本研究用同一组候选观察这些证据能否相互印证。组织中容易识别的周血管结构，在 ICI 队列中尚未提供明确的应答信息。预后关联最一致的两项评分，其原始模块仍需要独立重建。

<a name="conclusion"></a>

**下一步最有价值的检验**是固定 CM04 和 CM08 的基因集合，在分期、肿瘤纯度、免疫及基质含量可比的独立患者中，检验加入内皮–髓系评分后是否改善预后估计。[完整验证计划](VALIDATION.zh-CN.md)

<a name="methods"></a>

## 方法与复现

| 数据 | 分析单位与统计方法 |
|---|---|
| [Atlas31 与 TCGA](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) | 样本内模块活性与恶性程序做偏秩相关，来源内置换 2,000 次。TCGA 按癌种分层拟合 Cox 模型，每个终点对 13 项检验做 BH 校正。 |
| [空间邻域](runs/20261227_rerun_trackB_xenium_cn_v1.md) | 基于 10 个近邻的组成按癌种聚类。TNBC 调整测序深度和恶性细胞比例后，按患者比较 8 个邻域。 |
| [CD8 克隆动态](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) | 治疗前后变化分别在来源内中心化，合并计算 Spearman 相关。来源内置换 2,000 次。 |
| [ICI 外部队列](docs/ATLAS31_ABC_AGGREGATE_AUDIT.md) | 用限制最大似然法合并效应量。混合生存分析含 3 个 OS 队列和 1 个无进展生存队列。模型区间及 q 值仅作描述。 |

TCGA 实现使用 500 次癌种内置换，协议要求 1,000 次。现有汇总表不能核实成功拟合次数。上述三类特征为事后归纳，不能据此将患者分为互斥亚型。

<a name="data"></a>
<a name="references"></a>

[六幅主图与源表](assets/publication/atlas31_article/README.md) · [绘图代码](scripts/plot_atlas31_article.py) · [论文参考文献](MANUSCRIPT.md#references) · [研究记录](STATUS.md)

<a name="extended"></a>
<a name="supplement"></a>

## 扩展结果与前期工作

[全模块临床对照](assets/publication/atlas31_abc/overview.png) · [干扰素专题](IFN_20261227.md) · [双尺度论文](PREPRINT_20261214.zh-CN.md) · [前期进展](docs/homepage/PROGRESS_20261227.md) · [数据目录](docs/homepage/DATA_AND_FIGURES_20261227.md)
