# Task Log: ICI 免疫组成图谱 —— 与 Lin 2026 的来源对照、GEO 扩充检索与 NGDC 检索

- **日期（UTC / UTC+8）**：2027-01-01（会话跨 UTC 与 UTC+8，单条命令的精确时刻未记录，标为 unknown）
- **Agent**：Claude（Opus 5.6）
- **读过的卡片**：`GUARDRAILS.md`（`origin/main`）、`guardrails/modules.md`、`guardrails/stats.md`、
  `guardrails/annotation.md`、`guardrails/publishing.md`
- **性质**：**纯文献核对与库检索。没有下载任何表达矩阵，没有运行任何分析，没有改动任何准入表或冻结拟合。**

## 1. 用户要求

依次为：(1) 读 Lin 等 2026 *Cancer Cell* 的 ICI 图谱文章，分析其数据准入逻辑，思考我方 ICI 图谱如何借鉴；
(2) 三个设计问题——「室内」分母下能否跑 CoVarNet、是否必须强制前后配对与部位匹配、是否需要区分
ICI 单药 / 联合化疗 / 放疗；(3) 起草准入逻辑供审核；(4) 评估「ICI Immune Composition Atlas」方案的创新性与可行性；
(5) 充分探索其实现可能性；(6) 从核对我方可整合数据与他们已整合数据的重合度入手；
(7) 提供该文 Table S2（`mmc2.xlsx`）；(8) 输出详细对照，并检索这段时间发表的、他们未纳入的、
以及「文章有做但没有公开」的数据；(9) 先核对 A 档 17 组；(10) 检索 NGDC OMIX 和 GSA；
(11) 把本次会话关于 ICI 数据的探索全部记录下来并提交。

## 2. 开始前的项目状态

- `origin/main` 为 `5f42beb9`。本机 clone 落后 **18 个提交**，因此按 G-01 全程读远端版本
  （`git show origin/main:...`）；本次写入从 `origin/main` 新开的临时 clone 进行（G-30）。
- 既有 ICI 图谱：`ici_atlas_v2_L4_v1`，16 个准入来源；3-view 免疫核心 364 单元 / 225 患者 / 102 配对。
- 既有来源筛查：`inventories/source_search/ici_endpoint_expansion_v1/`（2026-12-13/14，16 个候选）。
- 既有重叠核对先例：`runs/20261226_shorer_source_overlap_check_v1.md`。

## 3. 检查过的文件

`AGENTS.md`、`GUARDRAILS.md` 与上列卡片、`GUARDRAILS_PRIVATE.md`（本机）、
`docs/ICI_ATLAS_V2_COHORT_EXPANSION_PRESPEC_20261213.md`、
`docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md`、
`docs/ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md`（§5.2 分母、§5.3 拟合、§5.4 稳健性、§9.5 非 ICI 臂）、
`docs/ICI_ATLAS31_IDENTICAL_PIPELINE_PREREG_20261226.md`、
`inventories/analysis/2026-12-23/p0_p2_recheck_v1/.../cohort_admission_summary.tsv`、
`inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cohort_design_summary.tsv`、
`inventories/source_search/ici_endpoint_expansion_v1/{README.md,candidates.tsv,gse314906_obs_check/README.md}`、
`runs/20261226_shorer_source_overlap_check_v1.md`、`TODO.md`、`STATUS.md`。

## 4. 执行过的命令（类别）

- NCBI E-utilities `esearch`/`esummary`（`db=gds`）批量取系列元数据；GEO `acc.cgi?targ=gsm&form=text&view=brief`
  取逐样本记录并统计 `Sample_source_name` / `Sample_characteristics` 键值分布。
  **有意未在请求里带用户邮箱**（用户邮箱属私人信息，不发往外部服务）。
- Europe PMC REST `search`（`resultType=core`）与 `fullTextXML`，用于 NGDC 登录号反查。
- 用标准库自写的 xlsx 解析（本机无 `openpyxl`）读 `mmc2.xlsx`。
- 全部外部下载物按不可信数据处理：各自放独立空目录，解析脚本放另一目录，Python 一律 `-I` 运行。

## 5. 关键发现（已观察事实）

1. **scRNA 重叠 6/16**（Yost GSE123814、Zhang GSE169246、Luoma GSE200996、Chen GSE236581、
   Shiao GSE246613、Guo GSE235863），加待纳入的 vanderLeun GSE232240 为 7。
2. **量化重合度**（3v 口径）：患者 97/225 = 43%；骨架 57/139 = 41%；**配对 68/102 = 67%**。
3. **剔除重叠后配对余量 34 人，两个终点家族各只剩 1 个来源** → 按 Shorer 先例的规则均不成立。
4. **bulk 6/6 全部重合**（`IMotion150` 不计入，我方只用过其基因签名）。
5. **A 档 17 组（23 登录号）无一存活**。淘汰理由集中于四类：纯 PBMC 沉积 4、空间/BCR 或公开复用 4、
   小鼠 2、样本过少或无时点/应答 4。降 B 档 2（GSE317051、GSE320212）。
6. **「做了但没公开」确凿新例：GSE317605**（论文称配对肿瘤活检，GEO 168 样本全标 PBMC）。
7. **NGDC 无公开 JSON API**（四个端点全失败），改用 Europe PMC 全文反查成功。
   **空白 2 确证存在**，但 `HRA*` 原始数据受控、`OMIX` 处理后矩阵常按谱系裁剪
   （`OMIX021218` 只有 T 细胞矩阵，按 L2 分母规则做不了组成）。
8. **查出我方一处元数据缺口**：GSE235863 实为 anti-PD-1 **+ lenvatinib**（Table S2 与 PMID 41916996 正文双重旁证），
   而 `cohort_design_summary.tsv` 的 arm 列未记录 TKI 联用。**本轮未改表。**

## 6. 失败尝试与纠正

**本轮自身的事实性错误，均已自查纠正并保留原始背景（AGENTS.md §8）：**

- 称「病理家族全部是新辅助 chemo+ICI」——**错**。2026-12-14 的 `gse232240_check` 已更正：
  GSE200996 为新辅助 anti-PD-1 或 anti-PD-1/CTLA-4，**无化疗**；只有 GSE241934 含化疗。
  方案与终点家族是**不平衡，不是完全共线**。
- 推断 `CRC_Li` = GSE236581 —— **弄反**。`Li` = GSE205506（我方无），`Chen` = GSE236581（我方骨架）。
- 列 GSE235863 为「不重叠」—— **错**，它是 Table S2 的 `Guo HCC`，此错改变了结论（它是第二个影像家族配对来源）。
- 怀疑 `NSCLC_Yan` = GSE241934 —— **已证伪**：Yan 2025（PMID 39658657）为 19 患者 / 232,080 细胞配对；
  GSE241934 为 45 患者且全部治疗后。
- 称「找到 GSE314906 论文即解除逐患者标签阻塞」—— **错**。按 `gse314906_obs_check/README.md`，
  GSE314906 的病理与影像终点本来就在 obs 表里已核实可用；真正卡标签的是 **GSE301741**，该阻塞维持。
  已在对照稿 §9 专门写明。

**工具与环境失败：**

- `ssh` 到研究服务器：主机名无法解析。原因是本机沙箱隐藏 `~/.ssh`，配置里的主机别名不可见。
  **因此 AGENTS.md 第 5 步的留言板检查（G-02）未能完成**；已告知用户需本人执行，
  **没有为此绕过沙箱**。
- 临时 clone 内 `git fetch origin` 报 `FETCH_HEAD: Operation not permitted`（沙箱）；
  改读已存在的 `origin/main` ref 绕过。`git clone` 首次被沙箱网络名单拒绝，声明目标主机后成功。
- EGA `metadata/v2/studies` 返回 404（端点已变更）→ **EGA 检索未完成**。
- NGDC 四个端点全失败（见 §5.7）→ 改用 Europe PMC 反查。
- Europe PMC 的 `FULL_TEXT:` 字段语法得 `hitCount = 0`，改用普通词项（以 `OMIX005710` 得 12 命中验证后）才可用。
- 本机无 `openpyxl` → 自写标准库 zip+XML 解析。
- 一次 Bash 调用误重新 `source` 了检索脚本，重跑了早先的查询并混了输出；按癌种小节从持久化文件重新取回。
- GSE317051 首次解析得「肿瘤患者 = 39」，系标题变体（scTCRseq/WES/空间）造成虚高；
  按 `source_name = RCC` 过滤后重做，得 **73 个肿瘤样本、T0&T2 双时点 5 人**。
- 本次校验新增文件时，一条 `awk` 用了累计行号 `NR` 而非 `FNR`，把第二个 TSV 整体误报为列数不一致；
  改 `FNR` 后复查全部通过。

## 7. 修改 / 新增的文件

- 新增 `inventories/source_search/ici_composition_atlas_overlap_v1/README.md` —— 主对照稿。
- 新增 `inventories/source_search/ici_composition_atlas_overlap_v1/lin2026_scrna_cohorts.tsv`（17 行）。
- 新增 `inventories/source_search/ici_composition_atlas_overlap_v1/lin2026_bulk_cohorts.tsv`（20 行）。
- 新增 `inventories/source_search/ici_composition_atlas_overlap_v1/geo_candidates_a_tier_verified.tsv`（22 行）。
- 新增 `inventories/source_search/ici_composition_atlas_overlap_v1/ngdc_candidates.tsv`（15 行，4 行已核实 + 11 行仅标题）。
- 新增本日志与 `logs/daily/2027/2027-01-01.md`。
- **未改动**任何准入表、预登记、`STATUS.md` 或既有 run 记录。

**验证**：`git status --short`、`git diff --stat`、`bash scripts/validate_repository.sh`。
验证脚本在 `origin/main` 上**本来就有 12 个失败**（`names_CD8T.tsv` 列数、
`docs/manuscript_upgrade_v1/` 与 `runs/20261220_*` 的断链），与本次无关；
已确认本次新增文件**不增加新的失败项**，且新 TSV 的列数一致性检查通过。

## 8. 对三个设计问题的答复（已交付给用户，记录备查）

1. **分母**：按研究方案 §5.2，我方 CoVarNet 输入**本来就是室内（同单位同 group 全部准入细胞为分母）比例**，
   所以这不是改动。室内分母下的跨室模块回答的是另一个问题（去掉了浸润轴）。
   CD45+ 分选材料只能进 3-view 免疫核心，进不了 4/6-view——那需要补零，而 §5.2 禁止。
   CD3+/T 分选/CAR/血只能用于谱系内状态。浆细胞是 CD45-dim，因此「门控条件」必须是**经验检验**
   （分选 vs 未分选在免疫室内组成上的比较，尤其 B/浆），不能按协议推定。
   任何新样本都会使冻结拟合失效 → 需新预登记（G-11）+ 留言板认领（G-54）。
2. **配对要求**：应放在**来源层而非患者层**。患者层会丢掉 5 个无基线来源的 104 名患者
   （含 GSE241934），直接杀死病理基线家族。部位匹配对配对比较保持硬性。
   与 atlas31 的对比只在**程序/结构/状态**层合法（已冻结于 2026-12-26 预登记），
   组成与模块不可比（atlas31 排除富集材料、横断面、基因面板不同）。
   建议分 `composition_strict`（可跨图谱对比）与 `composition_extended`（含 CD45+，仅 3-view）两支并行。
3. **方案分层**：必须按臂分层（4 档 + `nonICI_ref`），不能只纳入一种。
   GSE246613 的 RTPD1 使方案在来源内与时点共线；GSE232240（nivo±ipi）是设计上的混杂拆解来源；
   我方 4 个非 ICI 参照臂（约 63 例）是该文完全没有的资产，但 §9.5 要求先证明逐患者可比性。

## 9. 未验证内容与未解决的问题

见对照稿 §8 的完整清单。最关键的三条：

- **`HRA*` 受控访问的申请流程、是否接受本单位申请、周期多长，均未核实。** 这是 NGDC 这条路的总闸门。
- `ngdc_candidates.tsv` 的 11 行 `title_only` 候选，登录号与样本数一律未核。
- GSE291246 与 GSE123813 的患者重叠未证实（命名旁证已足以构成必须核的理由，G-55）。

## 10. 建议的下一步（按解决哪个问题排序，不按患者数）

1. 核 `HRA` 申请条件 —— 整条 NGDC 路线的总闸门，不确认就投入核样本数是浪费。
2. 修订准入表：修正 GSE235863 的 TKI 标注；新增 `overlap_Lin2026`、`arm`（4 档）、`neoadjuvant`、
   `cycle`、`subset`、`endpoint_metric`、`site`、`capture_consistent_across_phase` 列，
   并产出 `arm × 终点家族 × 时点 × subset × overlap` 交叉表。零计算。
3. 核 `ngdc_candidates.tsv` 的 11 个 `title_only` 候选。
4. 核 GSE291246 与 GSE123813 的患者重叠。
5. 取 Zenodo `10.5281/zenodo.19586163`（他们自产 SKCM 的处理后对象），作为准入敏感性对标的锚。
6. 待用户决定：图谱的主框架取 **ICI 特异性（非 ICI 参照臂）** 还是 **对标他们的「转变→应答」主张**；
   本会话建议前者为主、后者为次。另需决定是否采纳其样本层门槛（<200 非恶性 / <50 免疫细胞）。
7. 由用户执行 G-02 第 5 步的留言板检查（本机沙箱无法完成）。

## 11. 建议的 Git commit message

`Record ICI composition atlas overlap check against Lin 2026 and GEO/NGDC source search`
