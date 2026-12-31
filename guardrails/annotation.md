# 注释、标签与细胞比例

> **什么时候读**：准备使用 atlas31 标签、给簇命名、计算细胞比例，或结论涉及 DC、CD4/CD8。
> 其他任务不必读。全局规则见 [GUARDRAILS.md](../GUARDRAILS.md)，新增条目的写法也在那里。文中的仓库路径都从仓库根目录算起。

## 通用

- **G-06 新的 atlas31 分析一律用 L4 v1.4**（ADR-0009，2026-12-22，取代 ADR-0008 的名称与准入规则）：
  - 按 `group` + `cluster` 联合匹配，名称用 `l4_name`；泛癌分析用 `l4_main_analysis=1`（136 簇），不要再用 `unresolved_frac` 或 `marker_check` 额外过滤；
  - 身份主分析用 `identity_node`，状态补充用 `state_node`，精细探索用 `cluster_node`，三种视图不相加；分母是同一单元、同一 group 内的全部准入细胞；
  - 功能差异用连续的 `States.*` 分数，不只看簇名（ADR-0005）；
  - CD4/CD8 比例要另核谱系，**不要用 `parent_label`**，因为 v2e 面板混入了状态基因，会把 naive CD8 判成 CD4；
  - 新矩阵要重新拟合，不沿用旧模块结果。L3 v1.1（`l3_name_v1_1`、`l3_main_analysis`、`l3_lineage_r1`）只用于复现历史结果。
  → `releases/atlas31_L4_v1.4/README.md`、ADR-0005、ADR-0009
  - 状态：现行。失效条件：发布取代 L4 v1.4 的新注释版本。
- **G-07 读 L4（L3 重算）的证据表时，先去代码里确认字段极性，不要按字面理解**。`evidence.tsv` 的 `marker_check` 是 `len(shared) < 2`，**`True` 才是「共享标志基因少于 2 个」的问题标记**，全表 145/159 的 `False` 是正常值。命名规则是 `ok = frac >= .5 and (len(shared) >= 2 or frac >= .8)`，不满足的簇被命名为 `<谱系>_review_c<N>`。原因：2026-12-21，差点把 145 个正常簇读成「标志基因检查未通过」。检查方法：引用任何布尔字段前先 grep 其赋值处。命名和准入现以 L4 v1.4 为准（G-06）。→ `docs/L4_DOWNSTREAM_PLAN_20261221.md` §3.1
  - 状态：现行。失效条件：证据表改版并修正字段名。
- **G-18 选型时报告最大单一来源占比**。≥ 0.5 的簇要标注出来（`_singlesource`），不能把它当成泛癌结论；L4 v1.4 的主分析已直接排除这类簇。→ ADR-0007、ADR-0009
  - 状态：现行。失效条件：无，长期有效。
- **G-36 给簇命名不能只看 one-vs-rest 差异基因，还要看标志基因的绝对阳性率**。原因：某个谱系在群内占多数时，它的共有标志（如 `CD1C`、`FCER1A`、`CLEC10A`）在 one-vs-rest 里会被洗掉，2026-12-21 的审计发现多个高表达 cDC2 核心基因的簇被命名成了 MonoLike 或 MacLike。检查方法：命名表里同时列出谱系面板的检出率。→ `runs/20261221_atlas31_dc_cdc2_disappearance_audit.md`
  - 状态：现行。失效条件：无，长期有效。

- **G-48 引用 L4 v1.4 簇名里的基因或状态前，先看 `marker_support`**。只标“近邻”的簇，命名基因只比最近邻簇高，不代表在整个谱系里突出。主分析中有两个：`B_7`（B_Memory_HOPX）和 `Plasma_1`（Plasma_IEG_NR4A1）。`Plasma_IEG` 节点只含 Plasma_1，不宜解释为浆细胞 IEG 激活。原因：2026-12-24 核对发现，HOPX 和 NR4A1 在这两个簇中都低于同谱系其余细胞。检查方法：同时报告命名基因对最近邻和对其余细胞的 log2FC。→ `logs/codex/2026/2026-12-23_google-drive-share.md`
  - 状态：现行。失效条件：发布取代 L4 v1.4 的新注释版本。

- **G-56 引用 ICI L4 v1 的逐细胞 `tnk_state_node` 之前，先按 `_reclaimed` 后缀把它拆成两部分分开报告**。这一列不是干净的离散状态层：身份节点与旧 Stage-6 细标签一致时沿用该标签，不一致时由 `74b_tnk_identity_cluster_and_validate.py` 按连续程序分数的硬阈值重新认领（`sc_tex ≥ 0.45`、`sc_tph ≥ 0.40`、`sc_naive ≥ 0.65 且 sc_cyto < 0.50`、`sc_cyto ≥ 0.90`、`sc_gzmk ≥ 0.35`），这样来的约 53 万细胞占 T/NK 的约 17%；沿用的那部分自身在 Stage-6 标为 `gradient_or_embedding_sensitive`（`CD8_Tex` 跨嵌入召回 0.525、`CD8_Tex_GZMK` 0.441）。原因：2026-12-26 核对 ICI 侧是否已有 Tex/Tph 离散态时发现，`tnk_state_node` 与 `reclaimed` 在本仓库 docs/runs/decisions/guardrails 下均无记载，阈值未预登记，且与 2026-12-13 冻结的 [连续评分规格](../docs/ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md) 第 34 行「不做阈值、不做二分、不取分位数」直接冲突。检查方法：用这一列前先按后缀统计两部分细胞数并在结果里分列；要离散读数时另给连续程序版本对照。→ [Stage 0 记录第 1 节](../runs/20261226_ici_atlas31_state_transfer_v1.md)
  - 状态：现行。失效条件：该列的阈值获得预登记并完成跨嵌入验收，或该列被移除。

- **G-62 在 ICI 的 UMAP 上展示 T/NK 的 L4 v1 标签时，先确认坐标与标签来自同一个 latent**。Stage-6 已存的 T/NK UMAP 来自早期 30 维 scVI，而 L4 v1 的 T/NK 标签是在后来的 25 维 `scvi_identity` latent 中定的，两者不匹配。原因：2026-12-31 画图时发现标签在 Stage-6 图上混杂，15 个近邻中同标签的比例只有 0.42，匹配 latent 的版本为 0.60（随机期望 0.08）。前者混杂不能直接解释为标签错误，后者更高也不能当作标签的独立验证。检查方法：核对坐标文件与标签各自的 latent 来源，并在图注里写明。→ [图与 QC](../assets/publication/20261231_fig1c_lineage_umap/README.md)
  - 状态：现行。失效条件：ICI T/NK 发布新的标签或官方 UMAP。

## DC 专题

- **G-57 引用 atlas31 的 L4 细标签（`CD8T_TexLike_*` 这类）之前，先确认你用的代码就是产出这些标签的代码**。`atlas31_hierarchy_20261220/` 的 fit/deep/grid 不是：它的 CD8 支把 11 个簇里的 8 个标为 `unresolved`，只给出 `CD8.Temra` 和 `CD8.Tem`，没有任何 Tex 名称，而该支 143,241 个细胞的 l2 标签正是 `CD8_Tex_Trm`；对全部 51 个 CD8 L4 态，它全网格 168 组解的最高 ARI 只有 0.228。L4 细标签来自 L4 v1.4（`master_v14_private.pkl`），而 [ADR-0009](../decisions/ADR-0009-atlas31-l4-v14.md) 所引发布说明写明该次发布「未重新聚类」，159 簇分区继承自更上游：2026-12-27 查清它出自 `atlas31_l3_mainstream_20261220`，Harmony on PCA、batch = source × chemistry、theta=2、nclust=50、seed 31，各组 Leiden 分辨率 0.4/0.8/1.2。**十个组都走 Harmony 臂**，所以拿 Harmony 嵌入去「复现」这些标签是循环的，不能当作独立验证；而且 `l4_name` 与 `cluster` 一一对应，这些细标签是那一次分区的簇身份，不是独立验证过的细胞状态。原因：2026-12-26 为在 ICI 上复现三谱系，照搬了 hierarchy 的代码，跑完才发现它产出的分区与定义 Tex/Tph 的那套分区实质不同，前一轮的「与 atlas31 一致」因此只在流程层面成立，不在标签层面。检查方法：拿标签列的来源文件（哪个 pkl / release）与你要跑的代码目录对一下，两者不是同一条链时，在记录里写明，并且不要用标签级的对应关系做验收。→ [复核记录](../runs/20261226_ici_cd8_tex_substructure_v1.md) 第 1 节
  - 状态：现行。失效条件：查清 L4 v1.4 的 159 簇分区所用代码与嵌入，并在仓库中记录之后，改写本条。
- **G-58 用共检出比（observed/expected）判两个基因是不是标记同一群细胞时，先算算术天花板 `-log2(max(p1,p2))`，并且对照必须做检出率匹配**。原因：2026-12-27 在 Xenium 5K 上检验 ENTPD1 与 HAVCR2 是否同群，预登记把 CD8A~CD8B 设为「应强正」的阳性对照、CD8A~MS4A1 设为「应为负」的阴性对照，两条都失效：CD8A 在 CD8T 细胞里检出率 79%，凡含它的对子天花板只有 +0.32～0.35，阳性对照实测 +0.167 已占掉上限的 52%，数值上不可能大；而细胞已限定在 CD8T 之内，谱系间对比被去掉，MS4A1 阳性只是分割溢出，期望本就是 O/E≈1，把它写成「应为负」是推错了方向。那道门槛对任何基因对都不可满足，等于没测。检查方法：写这类对照前，先列出各基因在目标细胞群里的实测检出率、算出每对的天花板，并把对照的检出率匹配到目标对的量级；判定要靠检出率匹配的基因零分布，不要靠未匹配的单个对照比大小。同时注意匹配零分布的中位数通常不是 0（该平台上为 +0.29～0.30），绝对富集倍数不能当作证据。→ [复核记录](../runs/20261227_atlas31_texlike_independent_v1.md) 第 4 节
  - 状态：现行。失效条件：无。
- **G-37 DC 的簇名只描述表达程序，不能换算成亚型数量**。`DC_3` 是 CD1C 相关程序，cDC2-like 与 DC3-like 并列为候选；不能据此报告两者的细胞数，也不能把六个 DC 簇整体归为 cDC2。旧版 `cDC2_CD1C` 名称消失，可由簇边界变化和迁移门槛解释，不代表这群细胞没了。审计建议的 `cDC2_*` 命名**没有采用**：v1.4 改用中性的程序名（如 `DC_Stress_BAG3`、`DC_CD1Cprog_FCN1`），`identity` 列记为 `Unresolved`；分辨率也暂不切换。以 ADR-0009 为准。→ `releases/atlas31_L4_v1.4/README.md`、ADR-0009
  - 状态：待验证。失效条件：DC 专项验证完成，并发布新版注释。

## Atlas31 细胞总数与实质细胞表达

- [Tissue 分区](../runs/20261219_atlas31_l2_fine_v1.md)与 L4 微环境分开计数。使用 Annotation 1 时仅加 Tissue 内匹配的恶性细胞。切换至 [CNV 重判](../runs/20261220_cnv_recall_v1.md)需先核对同版本分区交集。程序表的 Mal_ 前缀不能证明输入为纯恶性细胞，应核对[提取条件](../scripts/atlas31_v14/confound_extract.py)。
