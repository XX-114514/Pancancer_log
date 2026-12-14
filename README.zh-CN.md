# PanCancer · 肿瘤微环境中的细胞模块

**2026 年 12 月 14 日 · 整合预印本工作稿**　 [English PDF](assets/publication/preprint-20261214/PanCancer-EN.pdf) · [中文 PDF](assets/publication/preprint-20261214/PanCancer-ZH.pdf)

两份 PDF 均含 11 张主图与 18 张补图。下方网页导读对应 11 月版本。

[English](README.md) · **简体中文**　|　[Fig. 1](#atlas) · [Fig. 2–4](#modules) · [Fig. 5](#spatial) · [Fig. 6](#tex) · [Fig. S1](#bulk) · [数据与代码](#data)

*Pan-cancer single-cell atlas defines cellular modules and exhausted CD8⁺ T-cell coupling in tumour microenvironments*
Xin Xiong, Kun Wang, Haoyang Cai · 预印本 v4 · 2026 年 11 月 29 日

不同患者的肿瘤中，哪些细胞状态的比例会一起升高或降低？我们发现，耗竭 CD8⁺ T 细胞（Tex）占比较高的患者，往往也有较高比例的 FOXP3⁺ 调节性 T 细胞（Treg）和 CXCL13⁺ 外周辅助样 T 细胞（Tph）。**这两种 CD4⁺ 状态各自与 Tex 相关，彼此之间却没有稳定的相关性。**

两个未参与发现的队列重现了这一结构。患者层面 Treg 与 Tex 的合并相关系数为 **ρ = 0.53（95% CI 0.17–0.76）**。另用 bulk RNA 检验时，未发现联合评分与免疫治疗应答有明确关联。

<a id="atlas"></a>
## 1 · 每一步分析用了哪些细胞？

我们先用发现集估计细胞模块，再统一处理全组织数据，在非恶性肿瘤微环境（TME）参考集中区分出 44 种细胞身份。图 1a 展示统一图谱覆盖的 28 个癌种标签。图 1b、c 将同一批参考细胞分别按 8 个大类和 44 种身份着色。各数据集有重叠，细胞数不能相加。

| 资源 | 细胞数 | 来源／分析单位 |
| --- | --- | --- |
| 泛癌发现数据集 | 4,676,787 | 54个GEO系列；1,322个样本 |
| 统一处理的泛癌图谱 | 4,720,931 | 72个来源；1,258个单位；1,014名患者 |
| 非恶性TME图谱 | 3,347,659 | 70个来源（另有2个在来源层面排除） |
| TME细胞身份参考集 | 1,974,309 | 70个来源；1,196个单位 |
| 免疫治疗汇编 | 2,670,057 | 9个集合；400个文库 |
| 经人工审校的T细胞状态 | 276,787 | 6个来源 |

[![图 1｜组织覆盖、参考集 UMAP 与 RNA 标记](assets/publication/preprint-v4/Fig1.png)](assets/publication/preprint-v4/Fig1.png)

[Table 1 · 处理方法与对应图号](assets/publication/preprint-v4/Main_Table_1_zh.tsv) · [S2 · 72 个来源](assets/publication/preprint-v4/Table_S2_source_registry.tsv) · [S3 · 44 种身份编号](assets/publication/preprint-v4/Table_S3_Figure1_identity_number_key.tsv)

<a id="modules"></a>
## 2 · 什么样的模块能重复观察到？

**图 2｜数据来源的影响**
CoVarNet 将跨样本比例共同变化的细胞状态归为一个模块。即使限定在同一癌种，不同研究得到的结果也可能不同。对 34 组有多个来源可比较的细胞状态配对，14 组描述性区间高于零，2 组低于零，18 组跨零。因此，我们在各来源内估计关联，再逐一剔除来源重新拟合。

[![发现模块与同癌种内的来源差异](assets/publication/preprint-v4/Fig2.png)](assets/publication/preprint-v4/Fig2.png)

**图 3｜从细胞比例到模块成员**
分选实验没有捕获某一谱系时，频率矩阵里也可能出现零。模拟中，对每种状态分别做最小–最大缩放，使稀有噪声节点的权重从 0% 升至 2.7–5.4%。在免疫治疗汇编的 TM2 中，7 个网络成员有 5 个的因子权重 ≤ 0.007。逐项核对权重并复查注释后，我们还发现，以 CTLA4 命名的细胞群混合了 Treg 和 CXCL13⁺ CD4⁺ 细胞。

[![缩放、秩选择、节点权重与重新注释](assets/publication/preprint-v4/Fig3.png)](assets/publication/preprint-v4/Fig3.png)

[Table 2 · 七项检查及处理方法](assets/publication/preprint-v4/Main_Table_2_zh.tsv)

**图 4｜如何读模块目录**
DM01–09、RM01–15 和 TM1–4 分别来自发现集、TME 参考集和免疫治疗汇编的独立拟合。下图每行代表一个参考模块。在默认筛选下，Treg 和 Tex 同时出现在全部 15 个模块里，仅凭成员名单无法判断配对是否特异。接下来分别考察组织中的空间位置和患者间的比例变化。

[![15 个参考模块的谱系组成与来源分布](assets/publication/preprint-v4/Fig4.png)](assets/publication/preprint-v4/Fig4.png)

[S1a · 模块概览](assets/publication/preprint-v4/Table_S1a_reference_module_summary.tsv) · [S1a · 成员明细](assets/publication/preprint-v4/Table_S1a_reference_module_members.tsv)

<a id="spatial"></a>
## 3 · 空间数据能否找回已知的血管细胞配对？

**图 5｜血管模块阳性对照**
RM12 将 ESM1⁺ 尖端样内皮细胞与 RGS5⁺ 周细胞配为一组。在乳腺癌和肾透明细胞癌各两张 Visium 切片上，校正总细胞和上皮细胞丰度后，两者推断丰度仍呈正相关（偏 ρ = 0.443–0.569）。单细胞分辨率成像只提供部分支持，13 项有方向的邻近检验中仅 3 项通过联合校正（q < 0.05）。这一对照只检验血管细胞配对。

[![血管细胞丰度共变与成像邻近检验](assets/publication/preprint-v4/Fig5.png)](assets/publication/preprint-v4/Fig5.png)

<a id="tex"></a>
## 4 · 与耗竭 CD8⁺ T 细胞分别相关的两种 CD4⁺ 状态

**图 6｜患者层面的复现**
我们重新审校了 6 个来源的 276,787 个 T 细胞。每个样本中，Treg 和 Tph 分别以全部 CD4⁺ 细胞为分母，Tex 以全部 CD8⁺ 细胞为分母。逐一剔除来源后，关联结构仍然保留。在验证队列中从头拟合模块，也找到了同样的结构。另行注释的 TME 参考集与免疫治疗汇编共享 3 个 GEO 系列，因此用于交叉核对注释。

[![各队列相关系数、模块权重与校正来源后的网络](assets/publication/preprint-v4/Fig6.png)](assets/publication/preprint-v4/Fig6.png)

| 分层 | 分析单位 | Treg–Tex ρ（P） | Tph–Tex ρ | Treg–Tph ρ |
| --- | --- | --- | --- | --- |
| HNSCC治疗前（发现） | 26名患者 | 0.42 (0.031) | 0.25 | −0.27 |
| ccRCC原发肿瘤（发现） | 13名患者 | 0.61 (0.027) | 0.53 | 0.45 |
| TNBC（发现） | 32个单位 | 0.31 (0.088) | 0.61 | 0.09 |
| TNBC治疗前（验证） | 13名患者 | 0.63 (0.021) | 0.69 | 0.25 |
| NSCLC肿瘤（验证） | 15名患者 | 0.43 (0.11) | 0.46 | 0.09 |
| 相邻正常肺组织（对照） | 12名患者 | −0.11 (0.73) | 0.15 | 0.34 |

表 3 列出 Spearman 相关系数。发现集的三阴性乳腺癌（TNBC）包含 32 个样本单位，无法确认独立患者数。验证集包括 TNBC 和非小细胞肺癌（NSCLC），其中 NSCLC 单队列估计仍有较大不确定性。癌旁正常肺组织中未观察到明确的 Treg–Tex 相关。细胞是否直接接触、因果方向如何，仍待验证。

[Table 3 · 完整估计](assets/publication/preprint-v4/Main_Table_3_zh.tsv) · [S1b · 因子权重](assets/publication/preprint-v4/Table_S1b_curated_CoVarNet_W_shares_SUPPLEMENT_ONLY.tsv) · [S1c · 校正后的网络边](assets/publication/preprint-v4/Table_S1c_curated_source_adjusted_edges_SUPPLEMENT_ONLY.tsv)

<a id="bulk"></a>
## 5 · 能否用这一关联预测免疫治疗应答？

**补图 S1｜组织整体 RNA 测序**
没有 Tph 标记基因通过 bulk RNA 的特异性筛选。在两个留出的抗 PD-1 治疗黑色素瘤队列（Liu 2019、Gide 2019）中，Treg × Tex 评分对应的合并应答比值比为 **1.34（95% CI 0.68–2.65）**。区间包含 1，现有证据不足以将该评分用作疗效预测标志物。

[![各队列的治疗应答比值比](assets/publication/preprint-v4/FigS1.png)](assets/publication/preprint-v4/FigS1.png)

<a id="data"></a>
## 数据、代码与项目记录

- [原图与汇总表](assets/publication/preprint-v4/) · 细胞级对象、患者级记录与完整拟合对象可向通讯作者合理申请。
- [制图与制表脚本](https://github.com/XX-114514/Pancancer_code/tree/1e2a2ee140bb22399fcc35c2144ab0701eaf36ef/preprint_v3) · [分析快照](https://github.com/XX-114514/Pancancer_log/tree/54b3003cfa120bf34185471a5b26862c0f041dff) · v4 沿用 v3 绘图脚本，复图需要对应的冻结输入。
- [后续 UMAP 与整合方法评估](assets/publication/20261214_umap_integration/README.md) · [进展](STATUS.md) · [路线图](ROADMAP.md) · [历史首页](https://github.com/XX-114514/Pancancer_log/blob/16cdea22512d99565d57138c365242ef28a22ba9/README.zh-CN.md)
