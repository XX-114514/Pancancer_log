# atlas31 分层精注释：后续计划（TNK/CD8、巨噬 TAM、放宽门控敏感性）

2026-12-20 起草。依据 [ADR-0005](../decisions/ADR-0005-atlas31-hierarchy-downstream-use.md) 和 [v2 run 记录](../runs/20261220_atlas31_hierarchy_v2.md)。下面每一项都先把规则文件写定并提交，再运行。

## 现状（v2e，已观察）
- TNK 1,361,289 个细胞：拒识原因为 panel_conflict 214,205、lineage_gate 181,307、weak_vote 129,136。
- CD8 只命名出 Tem（high 19,689 / medium 240,589），因为面板是通用 CD8 基因。另有 158,115 个细胞因 TNK.CD8_T 父类未通过而被挡在子类之外，71,451 个在不稳定簇。
- Mac 有 360,465 个细胞落在 unnamed_cluster：面板只有器官特异巨噬，肿瘤相关巨噬命名不出。
- 本项目预印本的核心是 Tex–Treg–Tph 模块，所以 CD8 的耗竭和前体程序是下游最直接要用的。

## A. CD8 状态（优先）
目的：把 CD8 从单一的 Tem 拆成可复现的状态，并给所有 CD8 细胞提供连续程序分数。

1. **连续程序**（所有 TNK 细胞打分，测到基因不足 60% 记缺失）：
   - Progenitor：TCF7、SELL、CCR7、LEF1、IL7R；
   - Tpex 附加：TCF7 与 PDCD1、CXCR5、SLAMF6 共检；
   - Exhaustion：PDCD1、HAVCR2、LAYN、TOX、ENTPD1、CXCL13、TIGIT、LAG3；
   - Effector memory：GZMK、CXCR4、CD74、EOMES；
   - TEMRA/细胞毒：CX3CR1、FGFBP2、GZMH、GNLY、FCGR3A；
   - Residency：ZNF683、ITGAE、ITGA1、CXCR6、CD69；
   - 另有 ISG、周期、应激。

   主分析在患者×组织伪批量上比较这些分数。
2. **身份候选**：用上述程序替换 CD8 面板中的通用 Tem 面板，候选名为 Naive_Tcm、Tem_GZMK、Temra_CX3CR1、Trm_ZNF683、Tex_HAVCR2、Tpex_like（仅标为候选）。用 v2d 的同一套机器：簇对比命名、20 次按患者重抽样、多嵌入复现、配对伪批量检验。门槛沿用 v2d，不新增。
3. **父类门控**：CD8 子类目前依赖 TNK.CD8_T 父类通过。计划改为：CD8 分支成员本身已要求 CD8 面板支持，子类通过即可；与 TNK 父类冲突的细胞标为 branch_conflict，不静默合并。这是规则改动，结果须与 v2e 并列报告。
4. **验证**：留出切分复现；与 Zheng 2021 泛癌 T 细胞图谱的状态标记方向一致性；能做精确同义映射的作者标签只作对照。
5. **限制**：没有 V(D)J，无法做 MAIT 和克隆扩增证据。Tpex 只作候选，因为 TCF7 与 PDCD1 共检受测序深度影响大。

## B. 巨噬 TAM 程序
1. **连续程序**（Mac 与 Mono 分支打分）：
   - SPP1：SPP1、FN1、VEGFA、ADM、BNIP3；
   - C1QC：C1QA、C1QB、C1QC、APOE；
   - 脂质相关：TREM2、GPNMB、CD9、FABP5、APOC1；
   - FOLR2/LYVE1 驻留：FOLR2、LYVE1、SELENOP、F13A1；
   - CXCL9/IFN：CXCL9、CXCL10、GBP1、STAT1、IDO1；
   - 炎症：IL1B、CXCL8、EREG、NLRP3；
   - 另有 ISG、周期；
   - 器官背景：肺泡、Kupffer、小胶质，沿用现有面板，按组织分开报告。

   计划要求 SPP1、C1QC、CXCL9、FOLR2 按连续程序和组织来源检验，所以主结果是连续分数。
2. **身份候选**：只有某个程序在簇中占优、稳定、≥3 个来源、留出切分复现时，才给出 Mac.SPP1_like、Mac.C1QC_like、Mac.FOLR2_like、Mac.CXCL9_like、Mac.LA_like 这类候选名。SPP1 与 C1QC 常共存，共存簇保留父类并给出两个分数。
3. **环境 RNA**：C1Q、APOE、SPP1 用 DC 试点的同单元背景法检验，判定代码强制要求 ≥3 个来源（DC 试点里没强制执行）。

## C. 放宽门控敏感性
- 单独一版：投票份额 0.6→0.5，面板领先 0.1→0.05，检出 ≥2→≥1，其余不变。
- 比较内容：
  1. 分支级与子类比例在癌种间的排序和效应方向；
  2. 已登记的下游检验（例如 Tex–Treg–Tph 模块相关）的结论是否改变。
- 只报告一致性，不替换主标签。

## 顺序与交付
A（CD8）→ B（巨噬）→ C（敏感性）。每项交付：
- 规则文件；
- 逐簇证据；
- 逐细胞标签和连续分数，只在服务器；
- 迁移表与留出验证；
- 回填后的校验（行唯一、父子守恒、拒识可追溯）。
