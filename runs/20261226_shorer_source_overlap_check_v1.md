# Shorer 2025 来源重叠核对（2026-12-26）

执行的是[多来源克隆预登记](../docs/ICI_ATLAS_V2_CLONAL_MULTISOURCE_PREREG_20261226.md) §9 的第一条：**查 Shorer 2025 的输入队列里有哪几个是本项目的来源。** 只查文献，不跑分析。

读过的卡片：主清单、`guardrails/stats.md`。

**结论：按 §9 的规则执行下来，基线的两个终点家族都不成立，没有独立队列可用。**

---

## 1. Shorer 2025 的输入队列（原文 Key Resources Table）

Shorer、Pinhasi、Yizhak，*Single-cell meta-analysis of T cells reveals clonal dynamics of response to checkpoint immunotherapy*，*Cell Genomics* 5(5):100842, 2025。DOI `10.1016/j.xgen.2025.100842`，PMID 40187353，PMC12143341（开放获取，经 PubMed 取全文）。

STAR★Methods 的 Key Resources Table「Deposited data」一节列全了它用的数据，共 14 个 scRNA/TCR 队列加 1 个 bulk 验证集：

| 癌种 | 原研究 | 登记号 | 是本项目来源？ |
|---|---|---|---|
| RCC | Au 等 | UCL figshare `10.5522/04/16573640.v1` | 否 |
| NSCLC | Caushi 等 | **GSE176021** | **是** |
| RCC | Krishna 等 | SRA `SRZ190804` | 否 |
| NSCLC | Liu 等 | GSE179994 | 否 |
| HNSCC | Luoma 等 | **GSE200996** | **是** |
| NSCLC | Pai 等 | GSE185206 | 否 |
| TNBC | Shiao 等 | **GSE246613** | **是** |
| BCC | Yost 等 | **GSE123813** | **是** |
| SCC | Yost 等 | **GSE123813**（同一登记号） | **是** |
| TNBC | Zhang 等 | **GSE169246** | **是**（图谱来源，但 GEO 上无 TCR） |
| BC 两队列 | Bassez 等 | lambrechtslab 站点 | 否 |
| 黑色素瘤 | Barras 等 | GSE222448 | 否 |
| 胶质母细胞瘤 | Bagley 等 | GSE242790 | 否 |
| MCC | Reinstein 等 | GSE235090 | 否 |
| NSCLC（bulk 验证） | Ganesan 等 | GSE90728 | 否 |

这是它的「用了什么数据」表，不是参考文献，所以重叠是确定的，不是推测。

## 2. 与本项目 9 个有 TCR 的来源逐一核对

**重叠 4 个：GSE176021、GSE200996、GSE246613、GSE123813。**
不重叠 5 个：GSE236581、GSE286827、GSE241934、GSE206325、GSE235863。

另有 GSE169246 也在 Shorer 的输入里。它是本项目的图谱来源，但 GEO 上没有 TCR 文件，本来就不在这 9 个之内。顺带确认了一件事：**它的 TCR 数据确实存在**（Shorer 用到了），只是不在 GEO，要另找库。

## 3. 按 §9 执行的后果：基线两个家族都塌了

§9 规定重叠来源「单独标为阳性对照，并逐个剔除重跑；若去掉重叠来源后不再有 ≥ 2 个贡献来源，该家族的结论只能写成『未能独立复现』」。

预登记 §3.2 的基线构成，标上重叠：

| 终点家族 | 来源 | R | NR | Shorer 重叠 |
|---|---|---:|---:|---|
| pathological | GSE246613 | 24 | 9 | **是** |
| pathological | GSE286827 | 7 | 21 | 否（但是另一类阳性对照，见 §9） |
| pathological | GSE200996 | 1 | 3 | **是**（本就因 R 仅 1 人出局） |
| imaging_clinical | GSE236581 | 19 | 3 | 否 |
| imaging_clinical | GSE123813 | 7 | 7 | **是** |
| imaging_clinical | GSE235863 | 5 | 4 | 否 |

- **pathological 家族**：剔除重叠后只剩 GSE286827 一个来源，不满足「至少 2 个贡献来源」。而 GSE286827 本身就是 §9 列的另一类阳性对照（原文主张 4-1BB⁺ Treg 与祖细胞耗竭 T，与克隆维度相邻），再剔除就什么都不剩。**家族不成立。**
- **imaging_clinical 家族**：剔除 GSE123813 后剩 GSE236581 与 GSE235863，2 个来源，合计 **24 R / 7 NR**。NR = 7，不满足「两臂各 ≥ 8」。**家族不成立。**

**所以预登记 §9 的防护条款在执行第一步时就触发了：基线设计下，没有一个家族能给出独立于 Shorer 的结论。**

### 3.1 顺带说明第一阶段

第一阶段用的 GSE246613 正是 Shorer 的输入队列之一（Shiao 等的 TNBC 队列）。也就是说，**即使第一阶段没有落 D、给出了阳性结果，那也会是循环论证**。第一阶段按判定 D 没有计算任何效应量，所以实际上没有产生被污染的数字，但这一点要记在案。

## 4. 不重叠的来源还剩什么（只报计数，不改规则）

5 个与 Shorer 不重叠的 TCR 来源，按 `ici_arm_admissible = True` 的全部时相计：

| 终点家族 | 来源 | R | NR | 时相 |
|---|---|---:|---:|---|
| pathological | GSE286827 | 7 | 22 | pre 28 / post 28 |
| pathological | GSE241934 | 17 | 28 | 全部 post |
| imaging_clinical | GSE236581 | 19 | 3 | pre 22 / post 22 |
| imaging_clinical | GSE206325 | 7 | 17 | 全部 unknown |
| imaging_clinical | GSE235863 | 7 | 7 | pre 9 / post 13 / unknown 2 |

合计 57 R / 77 NR；pathological 2 个来源 24 R / 50 NR，imaging 3 个来源 33 R / 27 NR。两个家族都能过「≥ 2 个来源、两臂各 ≥ 8」——**但只有放开基线限制才行**，因为 GSE241934 全是治疗后、GSE206325 时相未知。

**这不构成改规则的授权。** 把主分析从基线移到治疗后是换了一个生物学问题（治疗前的预测 vs 治疗中的动态），需要用户决定，并且要么写修订、要么另立预登记。本记录只报这组计数，不动预登记（G-11）。写本记录时仍未计算任何效应量，所以若决定修订，修订仍然是对效应盲的。

## 5. 顺带发现：Shorer 组 2026 年的后续

同组的 scXpand（Shorer、Amit、Yizhak，*Cell Genomics* 6(9):101328, 2026，DOI `10.1016/j.xgen.2026.101328`，PMID 42567166）用机器学习**从 scRNA-seq 直接预测克隆扩增，不需要配对 TCR**，训练集是他们自建的 260 万 T 细胞配对库。

它表面上能解锁本项目 5 个没有 TCR 的来源。但要注意：**那个 260 万细胞的训练库很可能包含本项目的来源**，用它预测再去检验同一批来源的应答，是换了一层的同一个循环。若要用，必须先核它的训练集清单，并且只能用在训练集之外的来源上。本轮不展开。

---

据 PubMed。本记录引用的两篇：[10.1016/j.xgen.2025.100842](https://doi.org/10.1016/j.xgen.2025.100842)、[10.1016/j.xgen.2026.101328](https://doi.org/10.1016/j.xgen.2026.101328)。
