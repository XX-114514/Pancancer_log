# 2026-12-26 配对 VDJ 实盘盘点与三联体空间邻近验证任务日志

- **日期与时间窗**：2026-12-26 05:50–07:35 UTC（13:50–15:35 UTC+8），执行与核查同窗。
- **已读规则与文档**：
  - 远端最新 `origin/main:GUARDRAILS.md` + 全部相关专题卡（`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`[含 G-50]、`guardrails/server.md`）+ 本地私密补充文件 + `Pancancer_log_english/AGENTS.md`。
  - 核对共享留言板、`${RUN_ROOT}`、运行进程及并行会话文档（`runs/20261224_atlas31_ws2_spatial.md`、`runs/20261225_ici_atlas_v2_L4_niche_v1.md`、`runs/20261226_ici_triad_followup.md`、`runs/20261226_ici_clonal_power_diagnostic_v1.md`、`runs/20261226_ici_triad_external_validation_v1.md`、`runs/20261226_shorer_source_overlap_check_v1.md`、`docs/ICI_ATLAS_V2_CLONAL_MULTISOURCE_PREREG_20261226.md` 及其修订 A1），明确 G-02 非重叠边界。

## 1. 配对 VDJ 实盘盘点（零效应）
- 逐一检查主服务器 `${PANCANCER_ROOT}` 下 ICI Atlas v2 `P2_download/{objects/*.zarr,raw/*}`、外部 `wave1/downloads/{GSE232240,GSE314906}` 与 `20261226_ici_clonal_power_diagnostic_v1` 连接诊断表：
  - **关键纠偏**：`GSE315928.zarr/obs` 实测含 **66,813 个完整 scirpy 配对 αβ TCR 细胞**（`has_ir=True` 100%，`TRA+TRB`，`productive=True`，`clonotype_size>=2` 33,229，最大 285），纠正了多份上游文档将该源标为无 TCR 的误判；因全对象 `has_ir=True`，与 L4 v1 CD8 条形码连接率仍待实测验证。
  - **已落盘 5 个 ICI 源**：`GSE246613`（已验 0 错配、87 单元 ≥ 20 细胞）、`GSE315928`（见上）、`GSE123813`（BCC 28,408 + SCC 23,122 细胞条形码行）、`GSE235863`（54,947 + 58,872 细胞条形码行）、`GSE206325`（305,131 行，实测为 immunarch 样本级 clonotype 表，非逐细胞条形码）。
  - **GEO 可获取但未落盘 5 源**：`GSE236581`、`GSE286827`、`GSE241934`、`GSE176021`、`GSE200996`；仅 SRA 2 源（`GSE169246`、`GSE294273`）；无 TCR 2 源（`GSE266919`、`GSE294109`）。
  - **外部三联体队列**：`GSE232240` 元数据含 `pat_clone_ID`；`GSE314906` 的 `TR_info` 仅为谱系标志，无克隆序列。

## 2. 空间数据检索与预登记冻结（G-11、G-25）
- 核对本地空间目录、S0 关口与主服务器 `var` 基因表（零坐标）：3 套 Xenium Prime 5K（`RCC`、`MEL`、`TNBC`）均覆 45/50 核心与对照基因；`CRC_CosMx1k` 覆 41/50 为最优跨平台候选，留待空间服务器（按 G-25 不在主服务器下载/重注释）；`PDAC_CosMx1k` 与 `NSCLC_CosMx960` 缺 `CXCL13`。
- 通过独立临时 git worktree（分支 `tmp-triad-spatial-20261226`）先冻结并推送预登记 [`docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md`](../../../docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md) 与脚本（提交 `51966680`，合并 `3f98713b` 后推送 `origin/main` 于 `ea7f5bd6`），**严格早于读取任何空间坐标**。

## 3. 合成校准、失败尝试与正式运行
- **Bug 捕获与修复（`b959abfe`）**：合成测试 `test_8` 在触碰真实数据前发现 `df.mode`（DataFrame 方法同名遮蔽 `"mode"` 列）及 `np.bool_(True) is True` 错误；全部修复并全文件检索核验。
- **失败尝试与性能优化（`fe328e0c`、`5b704611`）**：初版内层循环超 600s 取消；改用仅对活性列精确超几何抽样 + 向量化 `np.argsort` + 切片级 8 进程并行（`OPENBLAS_NUM_THREADS=1`），通过 `test_9` 精确等价校验，9/9 合成测试在主服务器 `scanpy` 环境 1.54s 全过。
- **正式运行**：新建 `${RUN_ROOT}/20261226_ici_triad_spatial_proximity_v1/`（28 MB），全量跑完 3 面板（6,531,369 细胞，23m33s 退出 0，`COMPLETED.json` 齐全）。
- **独立回对与隐私审查**：按预登记 §4.1–§4.2 独立重算 96 行主家族 `pass_all4` 与 4 项定级（0 不一致）；剔除单患者 `excluded_postICB_descriptive.tsv` 后仅将 7 个多单元聚合文件入库 `runs/snapshots/20261226_ici_triad_spatial_proximity_v1/`，隐私扫描 0 命中。

## 4. 核心结论、未验证项与下一步
- **结论**：主尺度 `30 µm`（Xenium 5K 单一平台）下 `E1` 判 **`Level_D_not_supported`**，`E2`/`E3`/`T3` 判 **`Level_C_single_panel_partial`**（仅 `RCC` 通过，且仅 `RCC E2` 过 `r30 tile200` 与 `ring15_50`）；`200 µm` 网格扣除 I 型 ISG 与总免疫密度后三条边在 3 个癌种全部显著为正（`FOXP3⁺` Treg 归零），而 `MEL`/`TNBC` 近距伙伴指向 `LAMP3⁺` mregDC。详见[运行报告](../../../runs/20261226_ici_triad_spatial_proximity_v1.md)。
- **未验证项**：(1) `GSE315928` 与 L4 v1 的条形码连接率及 `GSE232240` `pat_clone_ID` 非空率；(2) Tph 活性 vs CD8 克隆扩增的跨来源检验（需另行 G-11 预登记）；(3) 第二空间平台（`CRC_CosMx1k` 或多重蛋白成像）跨平台复现（留待空间服务器）。
- **下一步**：留言板通知并行会话 `GSE315928` 纠偏与本轮空间结论；待用户确认后决定先推进多来源「Tph 活性 vs CD8 克隆扩增」预登记检验，或在空间服务器启动 `CRC_CosMx1k` 跨平台验证。
