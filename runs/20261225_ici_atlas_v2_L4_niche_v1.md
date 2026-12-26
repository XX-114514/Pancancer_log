# ICI Atlas v2 L4 v1 — CoVarNet / DIALOGUE 重跑与生态位—应答全流程运行记录（v1）

- **执行日期与完成时间**：2026-12-25 至 2026-12-26（UTC）
- **逻辑运行目录**：`${RUN_ROOT}/20261225_ici_atlas_v2_L4_niche_v1`（新建独立目录，`G-03`）
- **冻结依据**：
  - 调研与设计方案：[docs/ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md](../docs/ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md)
  - 正式执行预登记（首次新拟合与临床检验前冻结提交 `c01f0319`）：[docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md](../docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md)
  - 执行期代码审计与修订指引：[docs/reviews/ICI_L4_GEMINI_EXECUTION_REVIEW_20261225.md](../docs/reviews/ICI_L4_GEMINI_EXECUTION_REVIEW_20261225.md)、[docs/ICI_L4_NEXT_RUN_20261225.md](../docs/ICI_L4_NEXT_RUN_20261225.md)
- **全部六项交付物目录**：[inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/)（含 4 组科研图件与 P4b 审计复核表；所有患者行键与私有表达矩阵仅保留于服务器）
- **归档脱敏脚本**：[scripts/ici_atlas_v2_L4_niche_v1/](../scripts/ici_atlas_v2_L4_niche_v1/)

---

## 1. 一句话总结

在严格执行来源平衡、完整留一来源（重做特征选择/HVG/PCA）、患者级盲法 2/3 开发—1/3 保留拆分、来源内患者置换与表达/检出率匹配随机基因零分布下：**全局无监督模块发现（CoVarNet `0/92`、DIALOGUE `0/35`）均未通过全部预设结构稳定性与留出门槛，`3,190` 对跨方法留出汇合 `0` 对过 BH `q < 0.05`；而预先登记的局部固定生物学轴 H1（`CD8_Tex ↔ CD4_Tph_CXCL13`）、H2（`Mye_CXCL9_IFN` 支，而非 `cDC1`/`mregDC`）和 H5（共享 ISG 与 T 细胞增殖）在跨来源静态与患者内配对变化层面均稳健复现；临床方面，严格配对 CD8 主分析在原始尺度与秩正态尺度均呈阴性（`111` 对/9 源与 `109` 对/8 源全部 `q > 0.14`），分离终点后的基线应答与变化×应答交互无一通过 BH `q < 0.05`，且 H1–H5 伙伴在条件于基线 `CD8_Tex` 后不提供显著额外应答关联。** 本结论与方案 §8 第 4 行及 §11 停止规则完全一致——保留确证局部轴，不宣称全局新模块成立，不事后换秩、换门槛或删来源抢救。

---

## 2. P0 冻结与共享缓存读回校验

- **发布对象校验**：`ici_atlas_v2_L4_v1` 通过 `verify.py` 及 `SHA256SUMS`（`4,757,021` 细胞、`234` 簇、`136` 主分析簇/`4,299,652` 细胞、`37/24/136` 节点）；`100%` 细胞键与 `cell_scope_v3` 对齐，`3,079,360` T/NK 细胞与 10 程序表对齐，`24/24` 计数分片指针合法，`100%` 细胞具有正值全库 `total_counts`。
- **关键数据边界记录**：
  - 四个 legacy-authority 分片（`GSE256326`、`GSE286827`、`GSE294109`、`GSE305078`）上游未计算 `decontx_contam`（`dcx_finite_frac = 0.0`）；在 DIALOGUE 训练中对缺失来源以常值 `0` 填充（不引入来源内伪变差），混杂筛查的 `conf_decontx_rho` 仅在具实测 DecontX 的三个骨架来源（`GSE236581`、`GSE241934`、`GSE246613`）上计算。
  - **6v 命名口径区分**：CoVarNet `identity_6v_nonQ20` 为 6 大类组成（`BPlasma|Endothelial|Epithelial|Myeloid|Stromal|TNK`，合并 `TNK`、含 `Epithelial`），而 DIALOGUE `6v_nonQ` 与 P0 六谱系免疫—基质—内皮门槛为 `CD8_ab, CD4_total, Myeloid, Stromal_nonQ, BPlasma_nonQ, Endo_nonQ`（拆分 `CD8`/`CD4`、不含 `Epithelial`）；两套设计分母单列，不混用。
  - 真实 `main` vs `nonQ` 差距：真 ICI 骨架（`AB>=20`）中 `4v_main = 180` 单元 / `113` 人 vs `4v_nonQ = 211` 单元 / `126` 人（`31` 单元依赖含单来源簇的 `nonQ` 基质）；`6v_main = 135` vs `6v_nonQ = 166`。
  - 严格 T/NK 配对精确复现 `111` 人（9 源；`>=5` 对/源子集 `109` 人 / 8 源），基线二分类应答 `133` 人。
- **共享缓存独立读回**：`${RUN_DIR}/cache/unit_compartment_expr_private.h5`（`607` 肿瘤单元 × `23` 区室 × `16,788` 基因，全库 `total_counts` CP10K + `log1p` + `G-33` 掩码）随机抽检 `30` 个 `(unit, compartment)` 对照原始 `counts_panel`，`max_abs_err = 7.34e-6`（`READBACK PASS`）。
- **作者代码逐字节核验**：`CoVarNet.R`（`e59b3149`）与 `DIALOGUE 1.0` `DIALOGUE.main.R`（`9c146ccf`）均完成 SHA256 绑定；四项 P0-02 合成校准全部通过。
- **H6（Jerby-Arnon & Regev 2022 黑色素瘤耐药 `MCP2`）**：确认本图谱与 `GSE120575` / `GSE115978` 零队列重叠；PMC9547813 `Supplementary Table 4` 下载受 Google reCAPTCHA 门控，严守规程不绕过验证且不用 `APOE` 单基因替代，登记为 `deferred_awaiting_verified_supp_table_4`。

---

## 3. P1 旧候选固定复核（全量合格患者；10,000 次置换 + 1,000 次匹配基因零分布）

完整结果见 [p1_legacy_structural_covariation.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p1_legacy_structural_covariation.tsv)、[p1_legacy_paired_delta_covariation.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p1_legacy_paired_delta_covariation.tsv) 与 [p4b_raw_scale_cd8_paired_primary.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p4b_raw_scale_cd8_paired_primary.tsv)。

### 3.1 静态结构共变（H1–H5 与 C0）
- **确证通过（置换 `q < 0.05` 且匹配基因零分布 `q < 0.05`）**：
  - **H1 主轴**：`CD8_terminal_exhaustion ↔ CD4_Tph_CXCL13` `r = 0.6682`（`n = 283` 人，`14/14` 源同向，LOSO 最小 `0.6468`，`q_perm = 0.00012`，`q_gnull = 0.010`）；严格限定在 `CD4_conv` 内 `r = 0.6872`（`14/14` 源，`q_gnull = 0.010`）。对照程序 `pre_exhaustion_GZMK`（`p_gnull = 0.840`）、`cytotoxic`（`0.413`）、`naive_mem`（`0.562`）均未通过基因零分布。
  - **H2（CXCL9 髓系支）**：`CD8_Tex ↔ Mye_CXCL9_IFN` `r = 0.5543`（`224` 人，`12/12` 源，LOSO `0.4976`，`q_gnull = 0.008`），且在 `Mye_Mac_CXCL9_IFN` 细胞内部仍成立（`r = 0.5638`，`10/10` 源，`q_gnull = 0.0046`）；`CD4_Tph ↔ Mye_CXCL9_IFN` `r = 0.5916`（`12/12` 源，`q_gnull = 0.0046`）；组成比例 `prop_Mye_Mac_CXCL9` 与 `CD8_Tex` 亦通过（`r = 0.233`，`11/12` 源，`q_gnull = 0.028`）。
  - **H3（仅 Treg 组成比例支）**：`CD8_Tex ↔ prop_CD4_Treg_of_CD4` 通过（`r = 0.4638`，`14/14` 源，`q_gnull = 0.0046`），但连续 `CD4_Treg` 基因程序未过基因零分布（`r = 0.541`，`p_gnull = 0.128`，`q_gnull = 0.341`）。
  - **H5（共享刺激参照，非通讯机制）**：`ISG` 三对跨谱系高度协同（`r = 0.803–0.924`，`12/12–14/14` 源，`q_gnull = 0.0046`）；`prolif` 仅在 `CD8 ↔ CD4` 成立（`r = 0.694`，`q_gnull = 0.0046`），与髓系增殖未过基因零分布（`p_gnull = 0.394–0.400`）。
- **探索性（`q < 0.10`）**：`H4_Stromal_CAF_matrix_nonQ ↔ H4_Endo_tip_nonQ`（`r = 0.5759`，`4/4` 源，`p_gnull = 0.017`，`q_gnull = 0.054`）。
- **未通过 / 阴性**：`H2_Mye_cDC1_APC`（`r = 0.0045`）、`H2_Mye_mregDC_LAMP3`（`p_gnull = 0.401` vs Tex、`0.087` vs Tph）、`H3` 增殖–耗竭（`p_gnull = 0.307–0.403`）、全部 `H4` 髓系（`SPP1/TREM2`、`C1Q/FOLR2`）↔ 基质/内皮对（`p_gnull = 0.208–0.960`）。

### 3.2 患者内动态配对变化共变与 P4b 事后三谱系去 ISG 复核
- **P1 预设配对差值共变**：`ΔTex ↔ ΔTph`（`r = 0.6282`，`134` 对/8 源，`q_gnull = 0.013`）、`ΔTex ↔ ΔMye_CXCL9`（`r = 0.5749`，`100` 对/7 源，`q_gnull = 0.003`）、`ΔTph ↔ ΔMye_CXCL9`（`r = 0.6212`，`101` 对/7 源，`q_gnull = 0.002`）全部通过双零分布；`ΔTex ↔ ΔTreg` 未过基因零分布（`q_gnull = 0.076`）。
- **P4b 探索性事后检验（响应 [ICI_L4_NEXT_RUN_20261225.md](../docs/ICI_L4_NEXT_RUN_20261225.md) 优先问题，[表](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p4b_exploratory_trilineage_delta_isg_adjusted.tsv)）**：严格取同一标本、同一时点的三谱系交集（`100` 配对患者 / `7` 源 `>=5` 对），剔除 `Mye_CXCL9_IFN` 与 `ISG` 的唯一重叠基因 `STAT1`（剩余 8 基因 `CXCL9/10/11, GBP1/4/5, IDO1, WARS1`，与 `Tex`/`Tph` 零重叠），并在每个来源内同时回归掉三个谱系的 `ΔISG`（`ΔISG_CD8`, `ΔISG_CD4`, `ΔISG_Myeloid`）后，**三条边全部保持显著正向协同**：
  - `ΔTex ↔ ΔTph`：`r_pooled = 0.5154`、`r_source_eq = 0.7224`、95% 分层自助 CI `[0.404, 0.618]`、`7/7` 源为正、`p_perm_pos = 0.0001`；
  - `ΔTex ↔ ΔMye_CXCL9 (无 STAT1)`：`r_pooled = 0.4652`、`r_source_eq = 0.3914`、CI `[0.286, 0.613]`、`6/7` 源为正、`p_perm_pos = 0.0001`；
  - `ΔTph ↔ ΔMye_CXCL9 (无 STAT1)`：`r_pooled = 0.5667`、`r_source_eq = 0.5461`、CI `[0.398, 0.711]`、`6/7` 源为正、`p_perm_pos = 0.0001`（三边最大单侧 `p = 0.0001`）。
  - *定位说明*：因该 100 人已参与 P1 筛查，此结果为**事后探索性发现**，须在未参与本轮筛查的新队列及组织空间层独立验证。

### 3.3 严格 CD8 配对主分析（原始尺度主口径 + 秩正态敏感性完全一致）
响应审计报告第 4 条，并行交付**原始单位均值差**（[p4b_raw_scale_cd8_paired_primary.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p4b_raw_scale_cd8_paired_primary.tsv)）与**来源内秩正态差**（[p1_legacy_paired_change.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p1_legacy_paired_change.tsv)）：
- **`CD8_terminal_exhaustion`（`mean_post`）**：
  - 原始尺度全 9 源 `111` 对：`+0.01772`（`p_perm = 0.319`，`q_perm = 0.876`，`p_gnull = 0.052`，`q_gnull = 0.150`）；
  - 原始尺度 `>=5` 对 8 源 `109` 对：`+0.01519`（`p_perm = 0.436`，`q_perm = 0.839`，`p_gnull = 0.116`，`q_gnull = 0.232`）；
  - 秩正态敏感性（8 源 `109` 对）：`+0.0790`（`p_perm = 0.509`，`q_perm = 0.764`，`p_gnull = 0.602`）。
- 全部 6 个 CD8 程序（含 `pre_exhaustion_GZMK` 与 `diff_preex_minus_terminal`）在 `mean_post`、`earliest_on`、`latest_post` 三种时点口径、两种尺度与两种源门槛下均**全部阴性**。

---

## 4. P2a CoVarNet 与 P2b DIALOGUE 发现及 P3 留出验证（Deliverables 3 & 4）

完整证据矩阵见 [module_evidence.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/module_evidence.tsv)（`127` 模块）、[candidate_bridge.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/candidate_bridge.tsv)（`2,261` 对）与 [cm_x_dialogue_heldout_convergence.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cm_x_dialogue_heldout_convergence.tsv)（`3,190` 对）。

### 4.1 CoVarNet（14 个设计；8 个主设计共 `92` 个模块 → **`0/92` 通过全部 5 项门槛**）
- **选秩极不稳**：来源平衡多抽样下作者 CCC 局部峰剧烈漂移（`identity_immune_AB20` `K = [17, 11, 5, 7, 18]`，`identity_4v_nonQ20` `K = [12, 8, 4, 5, 7]`，`state_4v_nonQ_AB20` 无合格作者峰 `no_unique_rank_exploratory`，3 折 OOF `K = [12, 15, 19]` 导致 OOF 不满足资格）。
- **身份主层（`0/52` 过发现稳定性）**：典型反例 `identity_4v_nonQ20__K12__CM12`（`Fib_subepithelial + MAIT + Plasma_IgA`）50 抽样 `94% >= 0.90`、3 种子 `0.944`，但留一来源剔除 CRC `GSE236581` 时余弦骤降至 `0.64`（其余三源 `0.93–0.95`），证明其为肠黏膜癌种特异模块。
- **状态层**：唯二通过多谱系 + 50 抽样 + 3 种子 + 4 折 LOSO 的模块为 `state_4v_nonQ_mainC20__K12__CM02`（`Mye_prolif + Mac_SPP1_TREM2 + C 级 TNK_Prolif`，LOSO `>= 0.89`）与 `state_4v_nonQ_AB20__K04__CM02`（`no_unique_rank_exploratory`，LOSO `>= 0.90`），但**二者均未通过保留集患者块 maxT 置换**（`p_maxT = 0.784` 与 `0.968`）。
- **P4b 并集补零全空间余弦审计（响应审计报告第 2 条，[表](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p4b_covarnet_union_zero_cosine_audit.tsv)）**：全量重算 92 个模块的并集补零余弦后，所有身份与状态模块的 `loso_min_retained_mass = 1.0000`，全表最大差值仅 `0.0282`（仅 2 个本已失败的精细簇模块差值超 `0.01`），**0 个模块门控结论改变**。

### 4.2 DIALOGUE 1.0（`75/75` 拟合全部成功；7 个设计共 `35` 个 MCP → **`0/35` 通过全部门槛**）
- **关键工程修复与验证**：发现官方 `DIALOGUE::make.cell.type` 会自动移除细胞类型名称中的下划线（如 `CD8_ab` → `CD8ab`），导致初版导出器只匹配到 `Myeloid`；通过直接从全部 `75/75` 保留在盘的 `DLG.output_dlg_fit.rds` 重导出（`p2b_reexport_from_rds.R`），对 `4,632/4,632` 个 `sig1`/`sig2` 视图-方向子集与 `R$MCPs` / `R$MCPs.full` 完成 `100%` 逐基因一致核验（并正确保留 `k=7` 全部 7 个 MCP）。
- **核心发现——强留出协同 vs 差抽样/留源向量稳定性**：
  - `30/35` MCP 在盲法保留集 `eval` 上展现强跨谱系表达协同（`3v_immune_core` `r = 0.625–0.788`，`p_perm = 0.0005`，`p_gnull <= 0.008`，族内联合 BH `q_joint <= 0.008`，经训练集固定亚群权重组成标准化后仍保持 `r = 0.573–0.779`，且在 9 个完全未见的外部 query 来源上复现 `r = 0.480–0.709`）。
  - **然而全部 `35/35` MCP 均未通过平衡抽样与完整留一来源的带符号权重余弦 `>= 0.80` 门槛**（`draw_med_cos = 0.04–0.73`、`loso_min_cos = 0.001–0.214`；3 折 OOF 最高仅 `0.638 < 0.90`；3 个随机种子 `seed_min_cos = 1.000`，说明不稳定性来自患者抽样与来源异质性而非随机种子）。
  - **机制诊断**：
    1. 各设计主导的 `MCP1`（胞质高表达基因 `ACTB`/`ACTG1`/`ALDOA` vs 长链核转录本 `ANKRD11`/`ANKRD12`/`AKAP9`/`AAK1`）在去除 **`GSE286827`** 时余弦全线崩塌至 **`0.04–0.14`**（其余三源 `0.48–0.76`），精确复现旧试点中 `GSE286827` 主导的失败机制（且 `GSE286827` 缺失 DecontX）。
    2. `3v_immune_core MCP4` 即使在移除 35 基因 G-35 HSP/IEG 列表后，仍与保留集应激参照 `C0_stress_AllBio` 强正相关（`rho = +0.568`；富集 `AREG`, `BCL3`, `CD83`, `CDKN1A`）。
    3. `MCP3` 虽在留出集桥接到 `H1_CD8_Tex`（`rho = +0.616`）、`H3_CD4_Treg`（`+0.813`）、`H4_Mye_SPP1_TREM2`（`+0.569`）、`H4_CAF_matrix_nonQ`（`+0.805`）及共享 ISG 基因（`STAT1/IFI6/LY6E/BST2/GBP1–5`），但在无监督 `k=5` 分解下不同抽样/留源折中发生轴混合与旋转，无法作为稳定独立模块交付。

### 4.3 跨方法汇合（Plan §8）
在保留集 `eval` 上检验全部 `3,190` 对 `(CoVarNet CM × DIALOGUE MCP 视图)`：**`0/3,190` 通过 BH `q_raw < 0.05`**（仅 8 对出现组成驱动标记）。

---

## 5. P4 临床效应检验与图件交付（Deliverable 5 & 4 组图件）

完整结果见 [clinical_evidence.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/clinical_evidence.tsv)（`1,166` 行）与 [exploratory_beyond_cd8_conditional.tsv](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/exploratory_beyond_cd8_conditional.tsv)。

- **全表确证阳性数（`q_perm < 0.05` 且 `q_gnull < 0.05` 且通过结构门槛）**：**`0`**。
- **旧候选全量配对探索性趋势（`q_perm < 0.05` 且 `0.05 <= q_gnull < 0.10`，共 7 条）**：
  - `H1_CD4_Tph_CXCL13` 在 `earliest_on` 上升（`+0.404`，8 源 `135` 对，7/8 源为正，`q_perm = 0.0021`，`q_gnull = 0.091`；非 ICI 化疗对照 `GSE169246/GSE266919` `n = 13` 方向相反 `-0.320`，`p_perm = 0.056`）；
  - `H2_Mye_mregDC_LAMP3` 在全部 3 个配对口径下降（`-0.539` 至 `-0.602`，7 源 `100–103` 对，`q_perm = 0.004–0.014`，`q_gnull = 0.073–0.084`）；
  - `H5_ISG_CD4` 在全部 3 个配对口径下降（`-0.363` 至 `-0.426`，8 源 `135–138` 对，`q_perm = 0.005–0.022`，`q_gnull = 0.073–0.084`）。
- **分终点基线应答（纯 `pre`）与变化×应答交互**：`pathological`（含修正后的 `GSE246613`）与 `imaging_clinical`（报告含与不含 `GSE266919`）严格分开，**零程序通过 BH `q < 0.05`**（病理基线名义最高为 `CD8_Tex +0.605`，`p_perm = 0.033`，`q_perm = 0.195`；病理交互名义最高为 `CD4_Treg -0.779`，`p_perm = 0.017`，`q_perm = 0.138`）。
- **新模块留出临床检验**：因 `0/127` 通过结构门控，全部留出临床检验标记为 `structural_gate_failed_descriptive` 或 `underpowered_descriptive_only`；即使不看结构门控，新模块留出检验中最小 `q_perm = 0.130`、最小 `q_gnull = 0.435`，无任何显著信号。因无模块通过结构门控，按方案 §4 不执行全量图谱交付重拟合。
- **Plan §9.5 超出 CD8 基线条件关联（探索性）**：控制基线 `H1_CD8_terminal_exhaustion` 后，病理终点 5 个伙伴（`p = 0.435–0.856`，`q = 0.856`，2 源 `56` 人）与影像终点 2 个伙伴（`p = 0.432–0.909`，`q = 0.865–0.909`，2 源 `45` 人）均无显著增量关联。
- **四组科研图件（已逐张视觉核验，零重叠与错标）**：
  - [Fig 1: 资格、Main vs nonQ 分母、盲拆分与 MDE](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/figures/fig1_cohort_eligibility_and_missingness.png)
  - [Fig 2: CoVarNet 选秩/稳定性与 DIALOGUE 留出耦合 vs LOSO](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/figures/fig2_module_discovery_and_stability.png)
  - [Fig 3: 旧候选 H1–H5 双零分布复核与留出桥接热图](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/figures/fig3_candidate_bridge_and_convergence.png)
  - [Fig 4: 分终点临床效应、CD8 主分析与非 ICI 化疗对照](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/figures/fig4_clinical_effects_by_endpoint.png)

---

## 6. 对执行期代码审计（`1cc76fac`）逐条回应与复核表

| 审计条目 | 执行前已修复 / P4b 实测复核状态 | 对科学结论的影响 |
|---|---|---|
| 1. P4 verdict 绕过结构门槛 / 缺失 gene-null | **P4 执行前已修复**（`failed:*` 一律标为 `structural_gate_failed_descriptive`，且全表 `0` 条确证阳性） | 无伪阳性 |
| 2. CoVarNet 交集重归一余弦 | **P4b 全量重算 92 模块并集补零余弦**（`max diff = 0.0282`，身份/状态 `retained_mass = 1.000`） | `0/92` 结论完全不变 |
| 3. DIALOGUE 结构 BH / 2D 匹配 / `>=5` 基因侧 / compstd 零分布 | **P2b-AN 执行前已升级 5×5 表达×检出匹配**；P4b 补算族内联合 BH `q_joint` 及 `1–4` 基因侧清单；说明 `compstd_gnull` 未重跑于 compstd 矩阵且 v1.1 须统一 | `0/35` 均败于 LOSO 稳定性，结论不变 |
| 4. CD8 配对原始尺度 vs 秩正态尺度 | **P4b 已补齐原始尺度主表**（`111` 对/9 源与 `109` 对/8 源全三口径，10k 置换 + 1k 原始尺度匹配基因零） | 两尺度完全一致为阴性 |
| 5. 重复完整性与中间文件清理 | 核实 `75/75` 拟合全部成功且全部保留 `DLG.output_dlg_fit.rds`（4,632/4,632 核验通过）；归档脚本已注释自动删除逻辑；记录 v1 LOSO 使用 `hash(source)` 须在 v1.1 改固定映射 | 当前 v1 完整率 100%；未来 v1.1 须按新规范留存输入 H5 与固定种子 |
| 6. 探索性 rank / OOF 三角检查 / P4 绘图异常 / 6v 命名 | 探索性 rank 门控与 P4 绘图已于 P3/P4 前修复；OOF 双方均未达准入；6v 命名在本记录与交付表中已明确分列 | 全部闭环 |

---

## 7. 下一步验证（Deliverable 6）

详见分级验证清单 [next_validation_shortlist.md](../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/next_validation_shortlist.md)：仅推进 **Tier 1A（`CD8_Tex ↔ CD4_Tph_CXCL13`）+ Tier 1B（`Mye_CXCL9_IFN`）** 至独立外部配对队列与正交空间/蛋白验证（固定 `15–30 µm` 接触尺度 vs `100–200 µm` 区域尺度，控 `ISG` 场与 `G-43` 同谱系表达阳性比例匹配随机标志；严格遵循 `G-25` 不在主服务器下载或运行新空间作业，不升级任何 Atlas31 阴性 LR 对）。
