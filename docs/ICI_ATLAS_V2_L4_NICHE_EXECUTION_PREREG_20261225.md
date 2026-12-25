# ICI Atlas v2 L4 v1：CoVarNet / DIALOGUE 与生态位—应答正式执行预登记（P0 冻结版）

- **冻结日期**：2026-12-25（UTC / UTC+8 / UTC+11），基于[调研方案 v1](ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md)（commit `348bd0d0`）。
- **合规状态**：**G-11 / G-17 正式冻结** — 本文件与配套合同 [feature_contract.json](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/feature_contract.json) 及 [cohort_design_summary.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cohort_design_summary.tsv) 在**任何新版 CoVarNet / DIALOGUE 拟合、任何旧候选新版效应计算及任何临床统计检验之前**提交并推送。
- **已读规则卡**：`GUARDRAILS.md`（`origin/main`）、`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`、`AGENTS.md`。
- **远端逻辑运行目录**：`${RUN_ROOT}/20261225_ici_atlas_v2_L4_niche_v1`（全新目录，`G-03`，不改写历史发布包）。

---

## 1. P0 只读计数预检与口径对账（零效应）

### 1.1 发布包与底层矩阵校验
- `ici_atlas_v2_L4_v1` 通过 `verify.py` 及 `SHA256SUMS` 全量校验：`4,757,021` 细胞、`234` 簇、`136` 主分析簇（`4,299,652` 细胞）、`37 / 24 / 136` 三视图节点。
- `cell_ici_atlas_v2_L4_v1_private.tsv.gz` 与 `cell_scope_v3_private.tsv.gz` 实现 `100%`（`4,757,021 / 4,757,021`）逐细胞键对齐；`cell_tnk_rebuilt_identity_and_states_private.tsv.gz` 与 L4 `group == TNK`（`3,079,360` 细胞）`100%` 对齐，10 个正交连续程序全部可按键接入。
- 全部 `24` 个 `counts_panel` 分片指针边界校验通过；`4,757,021 / 4,757,021`（`100%`）细胞均有有效正值全库原始 UMI（`total_counts`）；`DecontX` 仅作为污染 QC 协变量，未替换原始 UMI。
- 真实 ICI 肿瘤样本中 `0` 例未核实患者（`290 / 290` 均为 `patient_verified=True`），`0` 个多部位混合单元（`multi_site_units=0`），`0` 个多单元 `pre` 患者（全部 `44` 组多单元 `(patient, phase)` 均在治疗后阶段：`GSE236581` `II/III/IV` 10 例、`GSE246613` `PD1/RTPD1` 33 例、`GSE286827` `post/post2` 1 例）。
- 16 个图谱来源与 Jerby-Arnon & Regev (2022) 黑色素瘤队列 `GSE120575` / `GSE115978` 重叠为 `0`。

### 1.2 准入层级与口径对账（解决草案 111/133/49/30 vs 发布汇总差异）
- **三档细胞准入分母**（严格分离，不混用）：
  - **A/B 主口径**（`l4_main_analysis=1` 且 `evidence_grade ∈ {A, B}`）：`4,088,193` 细胞。剔除 `L4_main` 内 10 个 C 级簇（`TNK_Stress_HSP_c4/c6` 87,295、`TNK_Prolif_c7` 77,014、`Epi_uncertain_cnv_low` 46,696、`TNK_Unresolved_c21/c32` 393、微小簇 61）。
  - **L4 发布主准入（含 C 敏感性）**（`l4_main_analysis=1`）：`4,299,652` 细胞（恢复 `TNK_Prolif` / `TNK_Stress_HSP` 状态节点）。
  - **nonQ 扩展口径**（`quality_Q=0`）：`4,506,566` 细胞（纳入基质/内皮单来源非 Q 簇，用于 `4view_nonQ` 与 `6view_nonQ` 扩展视图，单独列出分母）。
- **完整口径对账**（见 [cohort_design_summary.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cohort_design_summary.tsv)）：
  - 严格 CD8 配对（`CD8_ab ≥ 100`, `CD4_total ≥ 100`, `TNK ≥ 200`）：**`111`** 例（骨架 `70` + query `41`），与用户草案 `111` 完全吻合；严格基线 `pre` 应答：**`133`** 例（骨架 `74` + query `59`），与用户草案 `133` 完全吻合。
  - **3-view 免疫核心**（`CD8_ab, CD4_total, Myeloid ≥ 20`，A/B）：真 ICI 骨架 `251` 单元 / `139` 患者 / `75` 配对（4 主来源：`GSE236581` 22、`GSE241934` 43、`GSE246613` 35、`GSE286827` 29；小来源 `GSE294109` 10）；query 肿瘤另含 `113` 单元 / `86` 患者 / `27` 配对（仅作外部投影迁移，不混入骨架 CoVarNet/DIALOGUE 发现）。
  - **4-view main vs nonQ 差异**：真 ICI 骨架 `4v_main (AB≥20)` 为 `180` 单元 / `113` 患者 / `41` 配对；`4v_nonQ` 为 `211` 单元 / `126` 患者 / `53` 配对（`31` 个单元依赖 `nonQ` 基质簇，因此主视图与 `nonQ` 视图必须严格分列）。
  - **6-view main vs nonQ 差异**：真 ICI 骨架 `6v_main` 为 `135` 单元 / `96` 患者 / `28` 配对；`6v_nonQ` 为 `166` 单元 / `115` 患者 / `34` 配对。

### 1.3 时点与非 ICI 参照核查
- `pre` vs `on` vs `post` 精确拆分（见 [source_timepoint_arm_site_audit.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/source_timepoint_arm_site_audit.tsv)）：
  - `GSE236581`：`I (pre)` vs `II/III (on_ici)` vs `IV (post_ici)`；
  - `GSE246613`：`Base (pre)` vs `PD1 (pure pembro on_ici)` vs `RTPD1 (pembro+RT post)`（保留 `composition_fraction_caveat` 敏感性）；
  - `GSE286827`：`pre` vs `post` / `post2`；
  - `GSE241934`（45 例）、`GSE294109`（12 例）、`GSE176021`（15 例）、`GSE206325`（24 例）、`GSE294273`（8 例）均**无 `pre` 基线单元**，不进入严格基线应答检验。
- 非 ICI 臂严格隔离为单独参照（不进入真 ICI 发现与主检验分母）：`GSE169246` 紫杉醇单药（7 例）、`GSE266919` Nab-PTX/PTX 单药（17 例）、`GSE305078` 无应答基线骨架（32 例）、`GSE256326` 超进展（9 例）、`GSE294109/GSE294273` 未治/TKI（7 例）。

---

## 2. 作者源码绑定、合成校准与资源基准

- **CoVarNet 作者源码**：固定 commit `e59b314941e73c8a6eb008ee537cfd461c7e10bd`（LF SHA256 `917c60c4...`，LF+尾换行 SHA256 `a5674fe7...` 匹配 `author_source_binding.json`）。环境 `scrna_r`（R 4.3.3, NMF 0.28, psych 2.6.3, igraph 2.2.0）。
- **DIALOGUE 1.0 作者源码**：服务器 `DIALOGUE_slim_noData.tar.gz` 中 `R/DIALOGUE.main.R` SHA256 为 `7eb0c82eacfb261c44cce5d158d71c7c49051cfe8d40fd856ae5b4ccde059e7c`，与 GitHub commit `9c146ccf28d7706aaa60d00947a9126b4e75fd69` **逐字节一致**。环境 `mofacell_dialogue_r`（R 4.4.3, DIALOGUE 1.0, PMA 1.2.4, rhdf5 2.50.0, lme4 2.0.6）。
- **P0-02 合成校准全部通过**：
  1. `CoVarNet` 首列接口检验（`G-14(a)`）：验证带 `majorCluster` 首列时 `freq_normalize`/`pair_correlation` 完整保留全部 30 样本，不带首列则静默丢弃第 1 样本；数值矩阵去首列后送入 `nsNMF` 维度精确对齐。
  2. 固定训练 NNLS 投影检验：验证固定列 L1 归一 `W` 与训练 `min/max` 后，评估集 `<0` 截断并计数、`>1` 外推保留并计数、不重缩放，且未归一 `H` 避免列和=1 闭合伪影。
  3. `G-33` 缺基因反例检验：验证覆盖 `<80%` 或非空侧实测 `<5` 基因时返回 `NaN`，且已补零的未测基因不污染实测均值。
  4. `DIALOGUE k=6` 导出器校准：实测确认官方 `sig2MCP` 默认参数 `k=5` 会静默截断 `MCP6+`；本项目导出器直接读取 `DLG.full.output_*.rds` 的 `R$cca$ws`、`R$gene.pval`（含官方迭代 NNLS `coef`）及 `R$sig1`/`R$sig2`，完整保留全部 `1..k` 个 MCP。
- **P0-03 无临床标签单线程资源基准**（见 [p0_03_benchmark_and_caps.json](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p0_03_benchmark_and_caps.json)）：
  - CoVarNet `37×60` K=8 30 起点：`19.17 s`；`123×60` K=10 30 起点：`32.70 s`；
  - DIALOGUE 3-view `60样本×150细胞×2000基因` k=5：`323.93 s`（~5.4 min）；
  - Python 10,000 次置换 + 1,000 组随机基因集：`0.105 s`。
  - 所有并行任务按 `G-20` 强制 `OPENBLAS/OMP/MKL/NUMEXPR_NUM_THREADS=1`，单批最多 16–24 进程，确保账户总线程远低于 4,096 限额。

---

## 3. 盲患者拆分、功效边界与停止规则（冻结）

- **盲患者拆分**（`patient_split_private.tsv.gz`，SHA256 `53a23f487d14...` 见 `feature_contract.json`，种子 `20261225`）：
  - 仅按 `source` 分层随机分成 3 折（`fold 0` ≈ 1/3 为**主保留评估集 `eval`**，`fold 1, 2` ≈ 2/3 为**主开发集 `dev`**）；不接触应答、时点、表达或程序值；同患者全时点/文库进同一折。
  - 4 个主要骨架来源全部达到 `≥10` 名 `dev` 患者，可做无放回等额来源平衡抽样：
    - `3v_AB20`：每源 `15` 人（`60` 人/次抽样）；`3v_AB50`：每源 `14` 人（`56`/次）；
    - `4v_main20`：每源 `14` 人（`56`/次）；`4v_nonQ20`：每源 `15` 人（`60`/次）；
    - `6v_main20`：每源 `11` 人（`44`/次）；`6v_nonQ20`：每源 `12` 人（`48`/次）。
  - `GSE294109`（`n=12`，仅 3 个 4-view 单元）整体划为 `transfer_only`；全部 9 个 query 肿瘤来源相对骨架拟合模型为 `100%` 外部迁移集（`external_query_transfer`）。
- **功效/MDE 边界**（[power_mde_simulation.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/power_mde_simulation.tsv)，80% 功效、`α=0.05`、Cohen `d`）：
  - **旧固定候选全量检验**：配对变化（`CD8_strict` 8 源 109 人、`3v_AB20` 7 源 100 人）MDE = `0.35`（高功效）；病理基线应答（2 源 52–56 人）MDE = `0.90–1.00`；影像基线应答（`CD8_strict` 2 源 32 人）MDE = `1.10`（`3v_AB20` 为 0 个双臂 ≥5 源，仅描述）；病理变化×应答交互（2 源 50–55 人）MDE = `0.90`；影像变化×应答交互（0 源）仅描述。
  - **新模块主保留集（1/3 `eval`）**：
    - 结构验证与配对变化可检验：`eval_backbone_3v`（3 源 23 人，MDE `0.65`）、`eval_plus_query_3v`（3-view DIALOGUE 外部投影至 7 源 48 人，MDE `0.45`）、`eval_backbone_4v_nonQ`（2 源 13 人，MDE `0.85`）。
    - **新模块基线 R vs NR 与变化×应答交互在 1/3 `eval` 中各来源至少一臂 `<5` 人（0 个合格多来源）**：按预登记规则标为 `underpowered_descriptive_only`（仅报源内描述效应，不做跨来源显著性主张）。
    - **预登记效率扩展（3 折交叉拟合 OOF）**：仅对 3 折模型载荷/带符号基因权重两两一对一余弦均 `≥ 0.90` 的稳定模块，拼接单一 100% 患者 OOF 得分向量后做**一次**来源内置换检验（严禁平均各折 p 值或挑选最优折），与主 `eval` 结果分开列报。

---

## 4. 旧候选（H1–H5 / C0）冻结基因表与 H6 状态

- 所有 H1–H5 与 C0 共 20 组程序基因均已核实 `100%` 位于 16,788 基因面板且 `16/16` 来源可测（详见 `feature_contract.json`；原草案缺失的 `CALHM6`/`SELENOP` 已在冻结前移除或由同谱系面板内标志 `MS4A4A/VSIG4` 补齐，均在首次计算前定稿）。
- **H6（Jerby-Arnon & Regev 2022 黑色素瘤 ICB 耐药 MCP2）**：核实 PMC9547813 附件 `NIHMS1789716-supplement-Supplementary_Tables.xlsx` 受 reCAPTCHA 门控；按规范不绕过验证且不用 `APOE` 单基因替代，H6 标记为 `deferred_awaiting_verified_supp_table_4`（已核实零队列重叠，待人工取得验证表后可直接投影）。

---

## 5. 新发现与检验冻结规则摘要

1. **P1 旧候选全量复核**：H1 结构主家族（`CD8 terminal_exhaustion ↔ CD4_Tph_CXCL13` 及对照）、原用户 CD8 配对主家族（双侧，111 严格配对）、H2–H5 独立探索家族（BH 校正），同时报来源内患者置换 p（10,000 次）与表达/检出匹配基因零分布 p（1,000 组），两者 BH `q < 0.05` 方为确认候选。
2. **P2a CoVarNet**：三套节点视图（`ICI_L4_identity`、`ICI_L4_state`、`ICI_L4_cluster`）分别在 `immune_core_AB`、`4v_main_AB`、`4v_nonQ`、`6v_nonQ`（及 `L4_main` 含 C 敏感性、`pre_only` 敏感性、`author_zero` 历史诊断）上运行；50 次来源平衡抽样、3 种子、全流程留一来源（重做特征筛选/缩放/选秩/拟合）；全部因子报告，满足 5 项稳健门控（≥2 父类、有效成员权重 ≥0.01、抽样/种子余弦 ≥0.90 占 ≥80%、每折 LOSO 余弦 ≥0.80、保留集患者块置换 maxT < 0.05 且 ≥2 源同向、覆盖率 PC `|ρ| < 0.40`）方称稳健组成候选。
3. **P2b DIALOGUE**：主视图 3-view 免疫核心（`CD8_ab, CD4_total, Myeloid`，A/B≥20，≤200 细胞/单元/视图，非负原始 log1p(CP10K) `tpm`，开发集源内患者等权中心化 20 PC，`k=5`，`n.genes=200`，`abn.c=20`，`cellQ/geneQ/decontx` 协变量，主版剔除 G-35 HSP/IEG）；扩展 `4v_main`、`4v_nonQ`、`6v_nonQ` 与 3 对双视图；敏感性包含 `k=3/7`、`30 PC`、`≥50 细胞`、`HSP/IEG 保留诊断`、`去细胞周期`、`已知高污染谱系基因剔除`、`pre_only`、3 种子、平衡重抽样与全流程 LOSO（折内重做 HVG/PCA）；保留集采用训练冻结 signed signature（`up - down`）与 NNLS 加权读出，同时报 `mcp_classify` 技术基因占比及亚群构成标准化得分。
4. **P3–P4 汇合与临床检验**：保留集上输出全量 `CM × MCP × 旧候选` 矩阵及组成标准化检验；临床分终点家族（`pathological` vs `imaging_clinical`，含/去 `GSE266919`）、分问题家族（基线 / 配对 `pre→on`, `pre→post`, `mean_post` / 变化×应答交互）、非 ICI 参照与全量交付图谱，并产出六项交付物与四组图件。
