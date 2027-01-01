# ICI 免疫组成图谱：与 Lin 2026 的来源对照与扩充检索 v1（2027-01-01）

本轮**只做文献核对与库检索，没有下载任何表达矩阵，没有运行任何分析，没有改动任何准入表**。
所有数字分三类标注：`[已核实]` 有可直接检查的输出支持；`[解释]`；`[未核实]`。

对照对象：Lin Z、Chandra M、Srinivas N、Ugurel S、Becker JC、Aran D，
*Tumor immune microenvironment remodeling predicts response to checkpoint inhibitor therapy*，
*Cancer Cell* 44:1847–1861, 2026。DOI `10.1016/j.ccell.2026.08.007`，PMID 42679812。
该文**无 PMCID，非开放获取**，因此正文细节取自用户提供的 PDF 与补充表，不是从公开全文抓的。

队列清单取自其 **Table S2A（16 个 scRNA 队列）/ S2B（20 行 bulk 队列）**，由用户提供的 `mmc2.xlsx` 读出，
**不是推断**。逐行见 [lin2026_scrna_cohorts.tsv](lin2026_scrna_cohorts.tsv) 与 [lin2026_bulk_cohorts.tsv](lin2026_bulk_cohorts.tsv)。

我方计数取自 `inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cohort_design_summary.tsv`
的 3-view 免疫核心口径（`*_3v_AB20` 列）与
`inventories/analysis/2026-12-23/p0_p2_recheck_v1/ici_atlas_v2_L4_v1/cohort_admission_summary.tsv`。

---

## 0. 结论

1. **重合度高**：3-view 免疫核心口径下，患者重合 **97/225 = 43%**，配对患者重合 **68/102 = 67%**，
   bulk 层 **6/6 全部重合**。`[已核实]`
2. **剔除重叠后两个终点家族的配对分析各只剩 1 个来源**，按 `runs/20261226_shorer_source_overlap_check_v1.md`
   已执行过的「≥2 个贡献来源」规则均不成立。与 Shorer 那次是同一个塌方形状，且这次两支同时塌。`[已核实]`
3. 因此**免疫组成图谱不能以「独立复现」立论**。`[解释]`
4. 他们有四处结构性空白（癌种、数据库、检索窗、方案），但本轮核查把其中**空白 3（检索窗）基本证伪**：
   2025-03 之后新增的「肿瘤组织 + 前后配对 + 有应答标签」沉积极其稀少，A 档 17 组**无一存活**。`[已核实，见 §5]`
5. **空白 2（中国库）确证存在**，NGDC 上确有 GEO 没有的 ICI 纵向队列，
   但绝大多数原始数据在 GSA-Human（`HRA*`）下属**受控访问**。`[已核实，见 §6]`

---

## 1. scRNA 层逐队列对照

全 16 行见 [lin2026_scrna_cohorts.tsv](lin2026_scrna_cohorts.tsv)。与我方重叠的 6 个 + 待纳入候选 1 个：

| 他们的队列 | 癌种 | 登录号 | 他们标的 Subset | 我方身份 | 3v 患者 | 3v 配对 |
|---|---|---|---|---|---:|---:|
| Yost | BCC | GSE123814 | All TME | 重叠 · query | 8 | 6 |
| Zhang | TNBC | GSE169246 | CD45+sorted | 重叠 · query | 4 | 2 |
| Luoma | HNSCC | GSE200996 | CD45+sorted | 重叠 · query | 19 | 6 |
| Chen | CRC | GSE236581 | All TME | 重叠 · **骨架** | 22 | 20 |
| Shiao | TNBC | GSE246613 | All TME | 重叠 · **骨架** | 35 | 29 |
| Guo | HCC | GSE235863 | CD45+sorted | 重叠 · query | 9 | 5 |
| vanderLeun | HNSCC | GSE232240 | CD45+sorted | 重叠 · **待纳入候选** | （未纳入） | （14/11 名义，`[未核实]`） |

### 1.1 核对过程中纠正的两处自身错误

本轮在核 Table S2 之前先做了推断，两处推错，以补充表为准纠正，按 AGENTS.md §8 保留原始背景：

- **`CRC_Li` = GSE205506（我方无）；`CRC_Chen` = GSE236581（我方骨架）**。先前把两者弄反。
  一致性核对：Chen 2024 摘要写 22 名患者，我方 GSE236581 正好 22 人。`[已核实]`
- **`HCC_Guo` = GSE235863**，是我方来源，先前误列为「不重叠」，并据此算过剩余配对，该算法已作废。`[已核实]`

### 1.2 附带查出我方一处元数据缺口（待修）

Table S2 与原文把 Guo 队列的方案写为 anti-PD-1 **plus lenvatinib**（TKI）。
独立旁证：PMID 41916996 的正文把 GSE235863 称为 "HCC patients treated with anti–PD-1 in combination with lenvatinib"。`[已核实]`

而我方 `cohort_design_summary.tsv` 对 GSE235863 的 arm 标注是 `ICI_mono_or_combo__AntiPD1_HCC`，
**未记录 TKI 联用**。按 §9.5 的非 ICI/联用臂口径，这一列需要修订。本轮**没有改表**。

### 1.3 我方未与其重叠的来源

| 来源 | 终点家族 | 3v 患者 | 3v 配对 | 备注 |
|---|---|---:|---:|---|
| GSE241934 | pathological | 43 | 0 | 最大病理骨架，全部治疗后 |
| GSE286827 | pathological | 29 | 26 | **剔除重叠后唯一的病理配对来源** |
| GSE206325 | imaging_clinical | 24 | 0 | 无 pre |
| GSE266919 | imaging_clinical | 12 | 8 | **剔除重叠后唯一的影像配对来源**；含化疗 |
| GSE294109 | pathological | 10 | 0 | transfer_only |
| GSE294273 | imaging_clinical | 8 | 0 | |
| GSE176021 | pathological | 2 | 0 | 淋巴细胞富集，3v 仅 2 人 |
| GSE315928 | imaging_clinical | 0 | 0 | T 分选，3v 不合格；**晚期胃癌，他们无此癌种** |
| GSE314906 | 病理 + 影像 **两类都有** | — | 23 对 | 见下 |
| GSE305078 / GSE256326 / GSE169246(非ICI臂) / GSE266919(非ICI臂) | 非 ICI 或特例 | — | — | 四个**非 ICI 参照臂**，他们零个 |

GSE314906（ESCC，52 人 / 81 样本 / 750,132 细胞）是我方**唯一同一批患者、同一方案下两类终点都有**的来源，
两类终点一致率只有 **0.649**（37 人）。详见
`inventories/source_search/ici_endpoint_expansion_v1/gse314906_obs_check/README.md`。

---

## 2. 重合度量化（3-view 免疫核心）

| 指标 | 合计 | 重叠 | 占比 |
|---|---:|---:|---:|
| 患者 | 225 | 97 | **43%** |
| 其中骨架患者 | 139 | 57 | 41% |
| **配对患者** | **102** | **68** | **67%** |

构成：8 + 4 + 19 + 22 + 35 + 9 = 97 患者；6 + 2 + 6 + 20 + 29 + 5 = 68 配对。`[已核实]`

**剔除重叠后的配对余量 = 34 人**：GSE286827 26（病理）+ GSE266919 8（影像，含化疗）。

- **病理家族配对 → 1 个来源（GSE286827），不成立**
- **影像家族配对 → 1 个来源（GSE266919），不成立**

另注：GSE123813 / GSE169246 / GSE200996 / GSE246613 **四个来源已经是第二次被 meta 分析占用**
（Shorer 2025 与本文各一次）。`[已核实]`

**口径依赖**：以上全部基于 `3v_AB20` 列。改用 4v / 6v / CD8 严格口径数字不同，须重算。`[未核实]`

---

## 3. bulk 验证层

他们用 19 个 bulk 队列、1,383 个基线肿瘤验证 59 基因签名。我方仓库出现过的 6 个 bulk ICI 队列
（IMvigor210、GSE91061、GSE78220、GSE195832、phs002822、GSE218989）**6/6 全部在其 S2B 内**。`[已核实]`
（S2B 的 `IMotion150` 不计入：我方只用过它的 6 基因血管新生签名，没有用其表达数据——该数据在 EGA 受控，
按 `TODO.md` 是否申请仍待用户决定。）

**因此 bulk 层不存在独立验证空间**，除非另找队列。他们 S2B 中我方未用过的 13 个见
[lin2026_bulk_cohorts.tsv](lin2026_bulk_cohorts.tsv) 的 `ours` 列。

---

## 4. 他们的四处结构性空白（本轮已重新评估）

| # | 空白 | 本轮核查后的状态 |
|---|---|---|
| 1 | **癌种**：只有 10 种，完全没有胃/胃食管、膀胱/尿路上皮、宫颈、胆道、食管、胶质瘤、肉瘤、鼻咽、间皮瘤、子宫内膜 | **成立**。我方 GSE315928（胃癌）、GSE314906（ESCC）已在此空白内 |
| 2 | **数据库**：16 个队列全部来自 GEO / Zenodo / Mendeley / Broad SCP / KU Leuven RDR / lambrechtslab，**零个中国库** | **确证成立**，但受控访问，见 §6 |
| 3 | **检索窗**：文献检索截至 2025-03 | **基本证伪**，见 §5 |
| 4 | **方案**：无 PD-1 失败后治疗线、**无非 ICI 对照臂**、ICI+抗血管仅 Guo 一个 | **成立**。我方 4 个非 ICI 参照臂是他们完全没有的结构 |

---

## 5. GEO 新检索（2025-03 之后为主）

检索方式：NCBI E-utilities `db=gds`，四组检索式（纵向/配对 × ICI × 单细胞；新辅助/围手术期；
按他们缺失的癌种逐一检索）。已排除我方 22 个来源、他们 16 个队列、以及
`inventories/source_search/ici_endpoint_expansion_v1/` 在 2026-12-13/14 已处理过的 16 个候选。

对进入 A 档的 17 组（23 个登录号）逐个取 `esummary` 与逐样本 `targ=gsm` 记录核对，
统计 `Sample_source_name` / `Sample_characteristics` 的键值分布与患者×时点。
**未下载任何表达矩阵，细胞数一律未核。** 逐条见
[geo_candidates_a_tier_verified.tsv](geo_candidates_a_tier_verified.tsv)
（17 组 / 23 个登录号，表内 22 行；`GSE295599` 为 `GSE295600` 的 bulk 配套，未单列）。

### 5.1 结论：17 组中 **0 组留在 A 档**

| 淘汰理由 | 组数 | 例 |
|---|---:|---|
| 沉积的是**纯外周血 / PBMC** | 4 | GSE324815（24 样本全 PBMCs）、**GSE317605（168 样本 `cell type` 全为 PBMC）**、GSE316301（24 全 PBMC）、GSE318420/313642 |
| 沉积的是**空间平台或 BCR**，scRNA 未沉积或为公开复用 | 4 | GSE301720、GSE289272、GSE206245、GSE291246 |
| **小鼠** | 2 | GSE284219、GSE325923 |
| **样本数过少（≤6）或无时点/无应答字段** | 4 | GSE287372（scRNA 仅 3）、GSE359017（仅 6）、GSE318418 |

降为 B 档 2 组：

- **GSE317051**（RCC）：185 样本 = **112 PBMC + 73 肿瘤**；肿瘤层 **T0 与 T2 都有的仅 5 人**；
  GEO 特征字段**无应答或 RECIST**；方案 4 种，其中 2 种是 ICI+TKI。
- **GSE320212**（去分化脂肪肉瘤）：23 样本 / 12 患者全为 tumor biopsy，但「前」时点是
  `C1D14 palbociclib alone`，**不是未治基线**。

### 5.2 这一节对选题的直接含义

**2025-03 之后真正可用的新肿瘤组织 ICI 配对队列，本轮一个都没找到。** `[已核实]`

[解释] 这反过来说明 Lin 等停在 15 个研究**不是检索不力，而是这个生态位本身接近枯竭**。
因此「用更新的检索窗扩来源」这条路基本走不通，空白 3 大幅贬值。能扩的方向只剩两个：

1. **他们未纳入的旧来源**：GSE205506、GSE151530、Zenodo 14728962、Broad SCP1288、Mendeley、
   KU Leuven RDR、lambrechtslab，共 7–9 个，**全部可取**。
2. **非 GEO 库**：NGDC OMIX / GSA，见 §6。

### 5.3 两个必须先核的风险项

- **GSE291246 的患者重叠**：35 样本命名为 `su001…`，与 Yost 2019（BCC、aPD-1）的患者编号体系一致，
  **很可能与他们的 `Yost` 队列（也是我方 GSE123813）为同一批患者**。
  这是 `[未核实的推断]`，但按 G-55 命名已足够构成「使用前必须核」的理由。
- **GSE205335**（肺癌）：33 样本中原发灶仅 3 Lung + 2 Bronchus，其余 18 LN、4 肝、1 脑、1 积液，
  按部位规则不能作同组重复 → C 档。**但其 `recist` 字段在 GEO 公开**，值得记录。

### 5.4 本轮唯一确凿的「做了但没公开」新例

**GSE317605**（晚期胆道癌 pembrolizumab + GM-CSF 二期）：论文报告配对肿瘤活检分析，
GEO 168 个样本的 `cell type` 却**全部标注为 peripheral blood mononuclear cells**，
`tissue: Biliary tract cancer` 指的是疾病不是标本。**配对肿瘤活检数据未公开。** `[已核实]`

---

## 6. NGDC（OMIX / GSA-Human）检索

### 6.1 检索方式：NGDC 自身无可用 API

四个端点全部失败：`/search/api/search`（404 JSON）、`/omix/browseList`（HTML）、
`/gsa/search/advanceSearch`（404）、`/search/?format=json`（JS 前端应用）。BIG Search 为前端渲染，无公开 JSON 接口。

**改用 Europe PMC 全文检索反查**：检索正文中同时出现 NGDC 登录号前缀（`OMIX`/`HRA`/`CRA`/`PRJCA`）
与 ICI + 单细胞 + 配对/纵向的论文，再对命中论文取 OA 全文 XML，直接抽取「Data availability」段。
这条路有效，因为 NGDC 沉积的研究必须在论文里写登录号。

（实现注记：Europe PMC 的 `FULL_TEXT:` 字段语法返回 `hitCount = 0`，必须用普通词项；
用 `OMIX005710` 验证得 12 条命中后才开始正式检索。）

### 6.2 结论：空白 2 确证存在，但访问成本高

访问分级：**`HRA*`（GSA-Human）= 受控访问**，按中国人类遗传资源管理规定需申请；
**`OMIX` 常常开放，但多为处理后矩阵，且经常按谱系裁剪**。

四行已核实登录号（取自 OA 全文 Data availability 原文，可信）见
[ngdc_candidates.tsv](ngdc_candidates.tsv) 的 `tier = verified` 行。两个正中靶心的设计：

- **PMID 43014324**（Cell Rep Med 2026，ESCC）：配对 pre/post scRNA+TCR，
  **三臂 NICT vs NCRT vs NICRT**，正对我方的方案混杂问题。
  原始 `HRA012272` 受控，但**处理后的 `OMIX021218` 公开** —— 然而那份**只有 T 细胞计数矩阵**，
  按 L2 分母规则只能做谱系内状态，**不能做组成**。与 GSE315928 是同一个病。
  该文还列出 ESCC 的其他 GSA 队列：`HRA003312`（NICE-1，14 对）、`HRA003591`。
- **PMID 41916996**（Nat Commun 2026，aRCC）：**61 肿瘤样本 / 34 患者，TKI 单药 vs TKI+ICI**，
  同一研究内的 ±ICI 臂对照。原始 `HRA006643` 受控。
  注意该文**复用了 GSE235863 / GSE236581 / SCP1288 / GSE243013**，与两个图谱都有来源重叠。

另两篇已核：**PMID 42901719**（胃癌新辅助免疫化疗 TLS 中 B 细胞成熟受阻，`OMIX020529` / `PRJCA074020`，
原文明写受控）与 **PMID 42826719**（晚期 HCC 的 TACE+ICB 前瞻试验，`PRJCA017273`、
`HRA004695`/`HRA007308`/`HRA007307`、`OMIX018501`）。

### 6.3 癌种空白的候选（**仅标题/摘要，登录号与样本数一律未核**）

出现了两个图谱都没有的四个癌种，全是中国队列：**膀胱癌**（PMID 42994431，时空动态演化）、
**卵巢癌**（42399240，NAIVE 试验）、**宫颈癌**（41530529，PD-1 超进展纵向单细胞+空间，
可与我方 GSE256326 的 RMC 超进展配成第二个来源）、**胃癌**（42686743、42840204）。
连同 NSCLC / 肺鳞癌 / CRC / HCC 共 11 条，逐条见 [ngdc_candidates.tsv](ngdc_candidates.tsv) 的 `tier = title_only` 行。

---

## 7. 对图谱方案的含义

[解释] 空白 2 能否变成资产，取决于 `HRA` 申请这一关。近期可直接取用的只有 OMIX 开放子集，
而那部分常常是谱系裁剪过的处理后矩阵（`OMIX021218` 即为一例），做不了组成、只能做状态。所以：

- `HRA` 申请可行 → 四个新癌种 + 两个正中靶心的臂对照设计，来源规模与方案可识别性都能真正超过他们；
- 不可行 → 图谱只能靠**准入敏感性 + 非 ICI 参照臂 + 终点定义**三样立论，来源规模上赢不了。

另一条独立发现：他们自产的 17 例 SKCM 队列，原始测序在 `EGAS50000000459`（EGA 受控），
但**处理后 scRNA + Visium 在 Zenodo `10.5281/zenodo.19586163` 开放下载**。
连同 §5.2 的清点，**除 EGA 原始数据外他们的图谱在技术上可以完全重建**，
这使「准入敏感性对标」从设想变成可执行，但同时意味着单靠「多几个来源」无法构成差异化。

---

## 8. 未核实清单（不得当作事实引用）

- §5 的 A 档判定全部基于 GEO 的 `source_name` / `characteristics` 字段与样本标题，**未开任何表达矩阵**，细胞数一律未核。
- GSE317051 首次解析得「肿瘤患者 = 39」是标题变体（scTCRseq/WES/空间）造成的虚高；
  按 `source_name = RCC` 过滤后的确定事实是 **73 个肿瘤样本、T0&T2 双时点 5 人**，患者总数未精确去重。
- GSE291246 与 GSE123813 的患者重叠**是推断，未证实**（§5.3）。
- GSE320212 的 12 患者中有多少同时具备两个时点，未统计。
- [ngdc_candidates.tsv](ngdc_candidates.tsv) 的 `title_only` 行**只看过标题与摘要**。
- 本轮 NGDC 检索是**下界不是全集**：未统计「有数据但论文未被 Europe PMC 收录」的情形。
- **`HRA*` 受控访问的申请流程、是否接受本单位申请、周期多长，均未核实。** 这是 §7 的决定性变量。
- 未核这些候选与我方 22 个来源、与 Lin 等 16 个队列的患者重叠（PMID 41916996 已明显复用我方两个来源）。
- EGA 检索未完成：`https://ega-archive.org/metadata/v2/studies` 返回 404，端点已变更。
- §1 中 GSE232240 的名义 14 患者 / 11 配对取自 2026-12-14 的 `gse232240_check`，未按 3v 口径重算。
- **留言板未查**：本机沙箱隐藏 `~/.ssh`，主机别名无法解析，G-02 第 5 步未完成，
  **并行工作查重不完整**。本轮没有改动任何准入表或运行任何拟合，因此撞车风险限于检索本身。

## 9. 本轮附带的一处记录纠正

会话中一度把「GSE314906 的逐患者标签要从论文补充表取」当成待解阻塞，并在找到其论文
（PMID 42768014，Nat Commun 2026，*CX3CR1⁺ CD8⁺ cytotoxic T cells…*，与 GEO 系列标题逐字一致）后
记为「阻塞解除」。**这是错的**：按 `gse314906_obs_check/README.md`，GSE314906 的病理（`mandard_score`、
`tumor_cell_remain`）与影像（`prognosis`）终点**本来就存放在 obs 表里，已核实可用**。
真正卡在逐患者标签上的是 **GSE301741**（公开渠道取不到，应答*定义*已查到），该阻塞维持。
论文编号仍作为 GSE314906 的出处记录保留。
