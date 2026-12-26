# 参考文献的下游分析构思，以及三个前提的核对

- **用户要求：** 广泛读文献，想清楚本项目的下游分析可以怎么接着做；随后指定核对其中三个前提；最后要求把构思文档入库到 `docs/`。
- **事件日期：** 2026-12-25。本文是规划与核对记录，**不是科学运行完成记录**。
- **开工前状态：** 本地 clone 落后 `origin/main` 114–116 个提交，全程以 `origin/main` 为准（G-01）。另有两个会话的 worktree（`tmp-l3-downstream-plan`、`tmp-v14-downstream`）在跑，未触碰。
- **读过的规则：** GUARDRAILS 主清单、`guardrails/modules.md`、`guardrails/stats.md`。

## 检查过的文件

`STATUS.md`、`TODO.md`、`ROADMAP.md`、`docs/PROJECT_OVERVIEW.md`、`docs/NEXT_PHASE_PLAN_20261207.md`、`docs/L4_DOWNSTREAM_PLAN_20261221.md`、`docs/ATLAS31_V14_DOWNSTREAM_PREREG_20261222.md`、`docs/ATLAS31_V14_PANPAIRS_20261223.md`、`docs/ATLAS31_V14_RENAME_PROPOSAL_20261224.md`、`docs/ICI_ATLAS_V2_TEX_FINDINGS_SUMMARY_20261213.md`、`runs/20261209_ici_atlas_v2_freeze_candidate_v2.md`、`runs/20261218_ici_atlas_v2_stage6_fine_annotation_v1.md`、`releases/atlas31_L4_v1.4/atlas31_nodes.tsv`、`inventories/analysis/2026-12-23/p0_p2_recheck_v1/ici_atlas_v2_L4_v1/`（节点表与 `cohort_admission_summary.tsv`）、`inventories/analysis/2026-12-18/stage6_fine_v1/t_nk_cluster_labels_r2.tsv` 与 `t_nk_sub_labels_r2.tsv`、`inventories/tme_v1/dataset_detail_by_source.tsv` 与 `source_decisions_v1.tsv`。

## 文献检索

通过 Consensus 与 PubMed 检索，重点读了摘要（未取全文）：Shi 2025 *Nature* 跨组织多细胞协同、Magen 2023 *Nat Med* mregDC–CXCL13 TH–祖细胞 CD8 三联体、Takei 2026 *Nat Commun* Th7R–Tpex、Shorer 2025 *Cell Genomics* T 细胞克隆 meta 分析、Pai 2023 *Cancer Cell*、Liu 2024 NPC TLS、Barkley 2022 / Gavish 2023 恶性细胞状态、Li 2026 *Cell Rep Med* 泛癌空间、Halter 2026 scECODA、Dimitrov 2022 LIANA、Bareche 2022 predictIO，以及 2026 年的两篇反卷积/生态型竞品（Gu、Yang）。

## 关键发现（核对得到，非推测）

1. **mregDC 节点在，但不在主分析视图**。ICI atlas v2 L4 的 `Myeloid_mregDC_LAMP3` 是 identity 节点但只有 7,878 细胞；Atlas31 L4 v1.4 的成熟 DC 只以 `DC_Maturation`（state，6,615）和 `DC_mregLike_CCL19` / `DC_mregLike_IL2RA`（cluster，4,922 / 1,693）出现，**identity 视图的 50 个节点里没有任何成熟 DC**。
2. **已发布的 ICI 节点表无法表示 Tex / Tph**：identity 视图的 T 细胞只有 `TNK_CD4_conv`、`TNK_CD8_ab`、`TNK_CD4_Treg`。细标签在 2026-12-18 的 Stage-6 注释里：`CD4_Tph_CXCL13` 178,833（high）、`CD8_Tex` 265,385、`CD8_Tex_GZMK` 205,006，18 个 T/NK 节点全部通过 LOSO（r = 0.9643–0.9992）。同日另一会话独立得到同一结论。
3. **`tme_v1` 没有癌旁类别**：`sampling_site` 只有 primary 3,550,842 / metastatic 691,945 / unspecified 472,896 / tumour_thrombus 5,248。癌旁在 ICI atlas v2：有 T/NK 细标签的 337 万细胞分为肿瘤 1,828,131、血 785,676、**癌旁正常 460,002**、**淋巴结 188,751**、未核实 105,457。
4. **VDJ 从未盘点**。对 14 个 `ici_arm_admissible = True` 来源查 NCBI GEO（esummary 标题/摘要）：GSE123813、GSE206325、GSE235863、GSE315928、GSE176021、GSE241934、GSE286827 共 7 个明写 TCR；其余 7 个摘要未提，不等于没有。其中 GSE206325 的标题即「Intratumoral mregDC and Tfh-like niches enable local reinvigoration of CD8 T cells」，GSE286827 的标题涉及 4-1BB⁺ Treg 与祖细胞耗竭 T；两者是三联体假说的出处，只能作阳性对照并单独剔除，否则是循环论证。
5. **并行会话（G-02）**：`tmp-ws1-audit-20261223` 与 `tmp-ws2-20261224` 活跃；WS2 的预登记「spatial separation of shared gradient vs local enrichment」与构思里的 TLS 条件化空间检验是同一件事，应并入而非另起。另有同日的 ICI L4 CoVarNet/DIALOGUE 方案，与通讯层建议相邻。

## 修改过的文件

- 新增 `docs/DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md`：构思与核对结果。入库前按 G-30 把一处服务器主机名改为泛称，并加了指向同日并行方案的交叉引用。

## 验证方式

文中每个计数都来自上列已入库表格，可按路径复查；GEO 结论来自对 `eutils.ncbi.nlm.nih.gov` 的公开查询，可重跑。

## 失败的尝试与未验证内容

- **服务器连不上**：本机到分析服务器的 ssh 在 banner exchange 阶段超时，因此逐单元的 mregDC / Tph / Tex 计数、VDJ 文件实查、留言板都没做。
- 46 万癌旁细胞的来源、患者、癌种分布，以及有无同患者肿瘤配对，未核实。
- 7 个「摘要未提」来源是否确有 VDJ 文件，未核实。
- 三篇 2026 年竞品只读了摘要。

## 建议的下一步

1. 先算 ICI atlas v2 里 mregDC ≥20 细胞的单元数——全库只有 7,878 个 mregDC，这是三联体方案的生死线。
2. 逐样本查那 7 个来源的 GEO 补充文件，补齐 VDJ 清单。
3. 耗竭梯度的连续剖面加浸润量对照；Stage-6 运行记录第 94 行已规定要锚在患者单元连续程序上。
4. TLS / HEV 掩码作为建议提给 WS2。

## 建议的 commit message

`docs: record literature-based downstream ideas and the three premise checks`

## 续：VDJ 清单查到文件一级（同日）

- **用户要求：** 把 VDJ 可得性从 GEO 摘要层推进到文件层。
- **做法：** 对 14 个准入来源逐个拉 `https://ftp.ncbi.nlm.nih.gov/geo/series/<stem>/<GSE>/suppl/` 的目录列表与 `filelist.txt`（`RAW.tar` 成员清单），两处都没有的再拉 `acc.cgi?targ=gsm&form=text&view=brief` 看样本层的 `extract_protocol` 与 `data_processing`。
- **一处自查出的错误：** 第一轮用 `awk -F'\t' '{print $1}'` 取 `filelist.txt` 的文件名，但该文件第 1 列是 `#Archive/File` 类型、第 2 列才是 `Name`，于是 GSE294273、GSE294109 被误判为"0 命中"。改用第 2 列后重跑了全部 14 个来源，结论以重跑为准。

### 结果

- **A 类，GEO 上有克隆型表（9）**：GSE123813、GSE176021、GSE200996、GSE206325、GSE235863、GSE236581、GSE241934、GSE246613、GSE286827。四个骨架来源（GSE236581、GSE241934、GSE246613、GSE286827）全部在内，合计 262 单元 / 131 患者。GSE246613 的表已带扩增判定。
- **B 类，建了 TCR 文库但 GEO 无处理结果（3）**：GSE169246（协议写 5'+VDJ、Cell Ranger 做过 TCR，但 83 个样本 `supplementary_file` 全为 `NONE`）、GSE294273（协议写 TCR 每细胞 5,000 reads，`RAW.tar` 无 TCR 成员）、GSE315928（只有 `Paired_scRNA_TCR-seq_Sample_metadata.xlsx` 这张样本元数据表，克隆型可能在逐样本 `.h5ad` 的 `obs` 里，待查）。
- **C 类，无 TCR 迹象（2）**：GSE266919、GSE294109。

### 修改过的文件

- `docs/DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md`：7.4 节整节改写为文件级证据表；7.6 节把"查 VDJ"一行标为已完成，新增"查 GSE315928 的 `.h5ad` `obs`"；7.7 节相应改写。

### 未验证

A 类文件里有多少细胞能与表达矩阵条码对上、每单元克隆数，都要下载后才知道；B 类三个来源从 SRA 重跑的成本未估算。服务器仍然连不上。

### 建议的 commit message

`docs: resolve the VDJ inventory to file level for all 14 ICI sources`

## 再续：7.4 节改写为指针（2026-12-27）

- **起因：** 并行会话「泛癌项目下游分析」在服务器上做了实盘盘点，发现 GSE315928 的 `.zarr` 里有 66,813 个完整配对 αβ TCR 细胞，而本文件 7.4 节把它划进了「GEO 上没有克隆型表」。该会话据此立了 G-55。反过来，本会话发现对方读 `filelist.txt` 时若按第 1 列取文件名会全军覆没（第 1 列只有 `Archive`/`File` 两种值），提醒后对方回头复核，确认 GSE294273、GSE294109 确实没有受体表，原判断成立，但顺带查出自己的候选排查把 `tissue_use` 限定成 `tumour`、静默丢掉了 `tumour_metastasis`。
- **自己这边的实质错误：** 7.4 的 A/B/C 分类轴选错了。按「GEO 上能不能取到克隆型表」分类，会把盘上已有、能按条码连接的队列判成不可用。正确的轴是「盘上有没有配对 VDJ、能不能按细胞条码连上表达矩阵」。
- **改法：** 7.4 不再维护平行清单，权威盘点指向 `runs/20261226_ici_triad_spatial_proximity_v1.md` §1 与 `runs/20261227_ici_clonal_imaging_family_rescue_scan_v1.md` §3；本节只保留「GEO 补充文件这一层查到了什么」，并按 G-55 把措辞从「这个来源没有 TCR」改成「GEO 补充文件里没有受体表」，同时记下 GSE169246 这个反例（GEO 上没有，但 Shorer 2025 用到了它的 TCR）。
- **分工：** 对方明确表示不碰该文件，由本会话改。

### 修改过的文件

- `docs/DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md`：7.4 整节改写；7.6 销掉两条已答的 P0；7.7 第 3 条改写；头部说明补一句。

### 未验证

除 GSE315928 外，其余有克隆型表的来源的条码连接率与每单元克隆数仍未核；GSE169246 从 SRA 或作者处取 TCR 的成本未估。服务器本会话全程不可达，上述实盘事实均引自对方的运行记录，未独立复核。
