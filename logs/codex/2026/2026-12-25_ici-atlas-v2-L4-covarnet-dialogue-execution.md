# 2026-12-25 ICI Atlas v2 L4 v1 CoVarNet / DIALOGUE 与生态位—应答全流程执行日志

- **事件与取证时间**：开始于 `2026-12-25T02:29:00Z`（`2026-12-25 10:29:00 UTC+8` / `13:29:00 UTC+11`）
- **执行 agent**：Gemini (Antigravity)
- **已读 `GUARDRAILS` 卡片**：`GUARDRAILS.md`（`origin/main`）、`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`、`AGENTS.md`
- **远端逻辑运行目录**：`${RUN_ROOT}/20261225_ici_atlas_v2_L4_niche_v1`（全新目录，`G-03`）

## 1. 用户要求与初始状态
- 用户要求按完整调研方案 [ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md](../../../docs/ICI_ATLAS_V2_L4_COVARNET_DIALOGUE_RESEARCH_PLAN_20261225.md) 推进 ICI Atlas v2 L4 v1 的 P0–P4 全部执行工作（旧候选复核、CoVarNet 重跑、DIALOGUE 重跑、保留集评估、方法汇合、分终点临床检验、图件与下一步验证 shortlist）。
- 初始并行检查（`G-02`）：检查 `origin/main`（`08534d7c`）、服务器留言板与 `squeue` / 进程表，确认无冲突的 ICI L4 下游 CoVarNet/DIALOGUE 作业；另一平行会话仅在进行 `GSE246613` 克隆功效诊断预登记（无重叠）；Slurm `master` 队列因外部无时限依赖作业阻塞（`G-39`），本项目在计算节点按 `G-20` 严格单线程限制直接运行。
- 连接诊断（`AGENTS.md` 2026-10-28）：按顺序检查既定跳板路径时确认本机 `tailscaled` 未运行，未修改任何持久 SSH/代理配置，使用单次 `ProxyJump=none` 直连通过既有密钥与主机校验。

## 2. 阶段节点：P0 零效应计数预检、合成校准、资源/功效基准与执行配置冻结（完成）
- **核验与已观察事实**：
  1. 发布包 `ici_atlas_v2_L4_v1` 通过 `verify.py` 及 `SHA256SUMS` 自检；`4,757,021` 细胞与 `cell_scope_v3` `100%` 键对齐，`3,079,360` T/NK 细胞与 10 程序产物 `100%` 键对齐，`24/24` 计数分片指针边界通过，`100%` 细胞有正值全库原始 UMI。
  2. 口径对账精确复现草稿的 `111` 严格 T/NK 配对与 `133` 基线应答患者；确认骨架 `4v_main (180)` vs `4v_nonQ (211)` 与 `6v_main (135)` vs `6v_nonQ (166)` 的真实分母差；确认 `0` 例多部位混合单元、`0` 例未核实真 ICI 肿瘤患者、`0` 例与 `GSE120575`/`GSE115978` 重叠。
  3. 源码逐字节核验：`frozen_author_CoVarNet_v1.R` 与 `e59b314941e73c8a6eb008ee537cfd461c7e10bd` 一致；服务器已安装 `DIALOGUE 1.0` 的 `DIALOGUE.main.R`（SHA256 `7eb0c82e...`）与 `9c146ccf28d7706aaa60d00947a9126b4e75fd69` 逐字节一致。
  4. P0-02 四项合成校准全部通过（CoVarNet 首列接口、`G-33` 缺基因掩码、固定训练 NNLS 投影、DIALOGUE `k=6` 验证并绕过官方 `sig2MCP` 默认 `k=5` 截断）。
  5. P0-03 盲患者 3 折拆分（仅按 `source` 分层，种子 `20261225`）与 MDE/资源基准完成：4 主骨架来源均达 `≥10` `dev` 患者（3v/4v_nonQ 平衡每源 15 人、4v_main 14 人、6v_nonQ 12 人）；明确记录 1/3 `eval` 集上新模块基线 R vs NR 与交互为 `underpowered_descriptive_only`（0 源双臂 ≥5），配对变化可检出（MDE `0.45–0.85`）。
  6. H6（Jerby-Arnon & Regev 2022 Supp Table 4）：PMC9547813 附件受 Google reCAPTCHA 门控，严守不绕过验证且不用 `APOE` 单基因替代原则，登记为 `deferred_awaiting_verified_supp_table_4`。
- **交付与冻结产物**（提交前零新拟合、零临床效应读取）：
  - [正式执行预登记](../../../docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md)
  - [cohort_design_summary.tsv](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/cohort_design_summary.tsv)
  - [feature_contract.json](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/feature_contract.json)
  - [power_mde_simulation.tsv](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/power_mde_simulation.tsv)
  - [p0_03_benchmark_and_caps.json](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/p0_03_benchmark_and_caps.json)
  - [source_timepoint_arm_site_audit.tsv](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/source_timepoint_arm_site_audit.tsv)
- **未验证 / 下一步**：立即进入共享缓存构建、P1 旧候选复核、P2a CoVarNet 与 P2b DIALOGUE 正式运行，后续阶段持续更新本日志。

## 3. 阶段节点：共享缓存、P1–P4 完整执行与 P4b 审计复核（2026-12-26 完成）
- **运行记录与完整交付物**：[runs/20261225_ici_atlas_v2_L4_niche_v1.md](../../../runs/20261225_ici_atlas_v2_L4_niche_v1.md)、[inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/](../../../inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/)（含 6 项完整交付物与 4 组已视觉核验 PNG 图件）。
- **核心已核验结论**：
  1. **共享缓存**：`unit_compartment_expr_private.h5`（607 肿瘤单元 × 23 区室 × 16,788 基因）对照原始 `counts_panel` 抽检 30 对 `max_abs_err = 7.34e-6` 通过。
  2. **P1 旧候选与 P4b 原始尺度 CD8 主分析**：H1（`CD8_Tex ↔ CD4_Tph_CXCL13` `r = 0.6682`, `14/14` 源, `q_gnull = 0.010`）、H2 CXCL9 支（`r = 0.554–0.592`, `12/12` 源, `q_gnull <= 0.008`；`cDC1`/`mregDC` 均阴性）、H5 共享 ISG/T 增殖稳健复现；动态三边配对差值全部过双零分布（`r = 0.575–0.628`）。严格 CD8 配对主分析在原始尺度（`111` 对/9 源 `+0.0177`, `p = 0.319`; `109` 对/8 源 `+0.0152`, `p = 0.436`）与秩正态尺度（`+0.079`, `p = 0.509`）均全线阴性。
  3. **P2a CoVarNet（14 设计 / 92 主模块）**：`0/92` 通过全部 5 项门槛（仅 `state_4v_nonQ_mainC20__K12__CM02` 与 `state_4v_nonQ_AB20__K04__CM02` 过发现稳定性，均败于保留集 maxT `p = 0.784/0.968`）；P4b 重算全空间并集补零余弦（`max diff = 0.0282`），门控结论零变化。
  4. **P2b DIALOGUE（75/75 拟合成功 / 35 MCP）**：定位并修复 `DIALOGUE::make.cell.type` 自动剥离细胞名下划线导致的导出遗漏，直接从 `75/75` `DLG.output_dlg_fit.rds` 完整重导出（`4,632/4,632` 逐基因一致核验）。`30/35` MCP 留出跨谱系协同强正（`3v r = 0.625–0.788`，外推至 9 个未见 query 来源 `0.480–0.709`），但 `35/35` 均败于抽样/留源向量稳定性（`loso_min_cos = 0.001–0.214`，主导 `MCP1` 在去 `GSE286827` 时崩塌至 `0.04–0.14`，`MCP4` 与 `C0_stress` 相关 `+0.568`）。
  5. **P3 汇合与 P4 临床**：`CM × DIALOGUE` 留出汇合 `0/3,190` 过 BH `q < 0.05`；全临床表 `1,166` 行中 `0` 确证阳性（仅 7 条旧候选配对探索性趋势 `q_perm < 0.05` 且 `q_gnull = 0.073–0.091`：`CD4_Tph` 升、`mregDC`/`ISG_CD4` 降；分终点基线应答、变化×应答及超出 CD8 条件关联全部阴性）。
  6. **P4b 事后探索三谱系去 ISG 检验**：同一标本三谱系交集（`100` 配对/7 源）剔除 `STAT1` 并回归三谱系 `ΔISG` 后，`ΔTex–ΔTph–ΔMye_CXCL9` 三条边全部维持显著（`r = 0.465–0.567`，`p = 0.0001`），作为事后探索转入下一阶段独立队列与空间验证设计。
- **未验证 / 后续动作**：H6 等待用户手工下载 PMC9547813 `Supplementary Table 4` 后接入；P5 仅将 Tier 1A/1B（`Tex–Tph–Mye_CXCL9`）推进至独立空间/蛋白验证（遵循 `G-25` 不在主服务器落盘空间数据）。
