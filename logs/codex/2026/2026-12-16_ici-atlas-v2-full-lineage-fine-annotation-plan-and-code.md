# 2026-12-16：ICI 图谱 v2 髓系与全谱系细注释事前方案与通用流水线代码（待审核）

- 事件时间：2026-12-16（Australia/Melbourne，UTC+11；UTC 2026-12-16T05:23Z–05:40Z）
- 性质：设计方案 + 通用代码交付 + 合成验证（未启动任何真实数据的远端科学计算）

## 1. 用户要求

- 推进 ICI 图谱 v2 的髓系与全谱系细注释。
- 明确口径：
  1. 输出完整的全谱系事前方案与代码供审核，审核通过后再上机运行真实数据；
  2. 保持原 16 来源（4,933,574 准入细胞）口径不变，不中途并入扩队列新来源；`Mast`（20,234）保留独立大类，仅在髓系子集内排查残余肥大污染；
  3. 优先通过已配置的 Tailscale 跳板核查研究服务器目录、作业、GPU、磁盘与真实面板基因覆盖率。

## 2. 开始前的项目状态（已观察事实）

- 依据 `runs/20261209_ici_atlas_v2_freeze_candidate_v2.md` 第八至十五节与 `inventories/analysis/2026-12-12/tnk_stability_v1/README.md`：
  - ICI 图谱 v2 已完成 v3 大类共识（4,933,574 细胞：`T` 3,011,964、`Myeloid` 533,830、`NK` 356,053、`B` 311,070、`Epithelial_malignant` 302,428、`Plasma` 162,237、`Fibroblast` 155,612、`Endothelial` 60,111、`Mast` 20,234、`ambiguous` 20,035）；
  - 仅完成了 T/NK 细注释 v1（36 标签），暴露出 scVI 30 轮远未收敛、换到 200 轮收敛嵌入后一致率仅 0.621（`CD8_Tex` 0.525、`CD8_Tex_GZMK` 0.441），导致 E3 离散分支对比在连续评分下不成立；
  - 髓系、B/浆、成纤维/壁细胞、内皮及上皮/恶性均尚未启动细注释。

## 3. 远端只读核查结果（经 Tailscale 跳板）

- 跳板连通性：跳板机登录成功，目标研究服务器直通只读命令返回 `TARGET_OK`。
- 资源与运行目录状态：
  - 实际运行目录确认存在，包含 `v2_candidate/`、`v3_annotation/`、`v4_tnk/`、`v5_tex/` 及 `covarnet_pilot/r4_transfer/r4_celltypist.pkl`；
  - 1 张 Tesla V100-PCIE-32GB 当前空闲（0 MiB / 32768 MiB，0%）；数据分区剩余约 2.9 TB（使用率 94%）；当前无 ICI 图谱 v2 细注释运行中作业；
  - 环境核查：`scvi` 环境不含 `harmonypy`，`scanpy` 环境含 `harmonypy 2.0.0`（据此已把 Harmony 对照嵌入拆分至 `scanpy` 环境并行执行）；`scmalignant` 环境可用，`infercnv` 环境未检出 `infercnvpy`/R `infercnv` 包（批 4 上皮/恶性支线启动前需进一步核实具体入口）；
  - `r4_celltypist.pkl` 实测包含 40 个 R4 节点（Myeloid 10、B 4、Stromal 8、Endothelial 6、T/NK 12；不含 Plasma）；
  - `gene_panel_v2.tsv`（16,788 基因）实测覆盖率：
    - Myeloid：候选标志中仅 `SELENOP` 缺失（已移除）；`CD1C`、`LILRA4`、`CLEC9A`、`XCR1`、`LAMP3`、`CXCL9/10/11`、`SPP1`、`TREM2`、`FOLR2`、`MARCO`、`LGMN`、`VCAN`、`CSF3R`、`FCGR3B`、`CXCR2`、`G0S2` 全部存在；
    - B / Plasma：全部候选标志与连续程序基因 0 缺失；
    - Stromal：仅 `RGS5` 缺失（已改用面板内完备的 `PDGFRB`/`MCAM`/`NOTCH3`/`CSPG4`/`NDUFA4L2`/`HIGD1B`/`KCNJ8`/`ABCC9`/`COX4I2`）；
    - Endothelial：全部候选标志与连续程序基因 0 缺失（含 `ACKR1`）；
    - Epithelial / Malignant：`ALB`、`APOA2`、`MUC5AC`、`SCGB1A1`、`SFTPC` 缺失（正常肝/肺上皮参照已改用面板内存在的 `APOA1`、`TTR`、`SERPINA1`、`SFTPB`、`AGER`、`FOXJ1`）。

## 4. 新增文件

- 事前方案：`docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md`
- 谱系配置：`scripts/ici_atlas_v2_full_integration_prep_v1/lineage_specs.json`
- 通用流水线脚本（`scripts/ici_atlas_v2_full_integration_prep_v1/`）：
  - `60_lineage_assemble.py`（子集组装、去技术/应激/周期/性染色体基因重选 HVG、面板覆盖预检）
  - `61_lineage_scvi.py`（收敛 scVI 默认 200 轮 + 早停；支持 `--skip-scvi --alt-harmony` 在 `scanpy` 环境并行跑 Harmony 对照嵌入）
  - `62_lineage_cluster_review.py`（全量或分层抽样 Leiden 聚类、人工复核表、污染标记、种子/重抽样 ARI）
  - `63_lineage_subcluster.py`（混合 `SUB` 父聚类二级重聚）
  - `64_lineage_apply_labels.py`（应用人工定稿标签表与参考一致性验收）
  - `65_lineage_stability.py`（跨分辨率 + 跨嵌入逐标签召回与 `stability_tier` 分级）
  - `66_lineage_unit_programs.py`（单位级无重叠连续基因程序评分与 ±30% 匹配基因零分布候选池审计）
  - `67_merge_atlas_labels.py`（全图谱 4,933,574 细胞细标签无损合并，支持分批合并与 `Mast`/`ambiguous` 保留）
  - `run_lineage_fine.sh` / `run_lineage_finalize.sh`（阶段一聚类复核与阶段二贴标/稳定性/连续程序编排脚本）
  - `test_lineage_pipeline_synthetic.py`（合成计数端到端自测脚本）

## 5. 验证方式与结果

- 语法与配置自检：`python3 -m py_compile`、`bash -n` 与 `lineage_specs.json` 规则/连续程序互不重叠检查全部通过。
- 隐私与路径检查：所有新增文件均不含绝对路径、用户名、主机地址或凭据。
- 远端 `scanpy` 环境一次性 `/tmp` 合成端到端自测（不触碰任何真实数据，退出自动清理 `/tmp`）：
  - 首轮暴露出 `60/63/64/66/67` 在 `usecols=lambda` 读取带命名首列索引表时的边界 bug，已统一改为先读表头第 0 列名，兼容空表头与命名表头；
  - 修正后复跑 `test_lineage_pipeline_synthetic.py`：**全链路 `60 → 61(Harmony) → 62(主+对照) → 63(二级子聚类) → 64(贴标) → 65(稳定性与分级) → 66(连续程序评分与零分布池审计) → 67(全图谱无损合并)` 全部通过（exit 0，`SYNTHETIC_END_TO_END_PASSED`）**。
  - `61_lineage_scvi.py` 的 GPU scVI 分支延用已验证的 `41_tnk_scvi.py` API 并通过语法校验，真实 GPU 训练将在用户审核后先经 Myeloid smoke test（3 epochs）核验。

## 6. 真实数据 smoke test 与 Myeloid 全量启动（2026-12-16T06:32Z–06:43Z）

- **Smoke test 故障与修复**：首轮 `v4_myeloid_smoke` 在 `60_lineage_assemble.py` 的 `seurat_v3(batch_key="source")` 触发 `skmisc.loess` 奇异矩阵报错（T 细胞分选来源仅含极少髓系细胞导致单批 loess 退化）。修复：新增 `--min-hvg-source-cells 200`，仅排除 `<200` 细胞的极小来源不参与 HVG 估计，所有来源细胞仍全量保留进 `counts_<lineage>.h5ad`。
- **Myeloid smoke test 通过**（`v4_myeloid_smoke`，总耗时 ~6 min，exit 0，`STATUS = READY_FOR_MANUAL_LABELS`）：
  - `assemble`：31,545 细胞（`backbone` 14,450、`query_tumour` 8,737、`reference_nontumour` 8,358），3,000 HVG，99 标志基因，`markers_missing = []`，`program_genes_missing = []`（110 s）；
  - `scvi`：Tesla V100 GPU，`scvi-tools 1.4.1`，194 batches，3 epochs，验证 ELBO `1842.7 → 1649.3 → 1617.4`（54 s）；
  - `alt_harmony`：`harmony_source`，16 sources，50 PCs（12 s）；
  - `clusters`：R4 CellTypist 正常回连（`r4: true`），`leiden_r0.8` 23 簇、`leiden_r1.5` 36 簇，种子 ARI 0.5264、重抽样 ARI 0.5516（77 s）。
- **Myeloid 全量已启动**（`v4_myeloid`，533,830 细胞，收敛 scVI `max_epochs=200` + `patience=15` + Harmony 对照 + R4 + Leiden r0.8/1.5/2.5）：
  - 后台脱离会话运行（`setsid nohup`，PID `238380`），启动时间 `2026-12-16T06:42:53Z`，预计总耗时约 30–40 分钟；完成后停在 `READY_FOR_MANUAL_LABELS` 等待人工复核定稿标签表。

## 7. 同步完成空间分层注释计划与代码（2026-12-16T06:45Z–23:45Z）

- 新增方案文档：`docs/SPATIAL_LAYERED_ANNOTATION_PLAN_20261216.md`。
- 核实远端 S0 参考表 `ref_obs.tsv.gz` 恶性癌种实值：`Renal cell carcinoma`（6,000 细胞）、`Cutaneous melanoma`（4,500 细胞），核实 `RCC_Xenium5K`（37/38 可用标签）与 `MEL_Xenium5K`（34/37 可用标签）S0 关口表，并在真实 5,001 基因 Xenium 5K 面板上逐一核实全部 Layer 3 程序与 QC 标志基因（提前规避了 `SPP1/GPNMB/APOE/C1QA-C/ACKR1/ACTA2/MYH11/COL1A1/DCN/CD3D/LYZ/VWF` 不在 5K 面板中的坑）。
- 新增空间分层注释流水线（`scripts/spatial_layered_annotation_v1/`）：
  - `spatial_annotation_specs.json`（面板配置、14 大类映射、6 组谱系 QC 标志、16 项连续程序、6 项二值 marker 阳性定义）
  - `10_annotate_layered.py`（癌种匹配参考裁剪 + S0 关口强制回退 + 单遍扫描同时产出 Layer 1/2/3）
  - `11_qc_and_agreement.py`（6 组谱系内部标志 QC + 单位深度偏差审计 + 可选作者标签 Gate-A 一致性）
  - `12_spatial_axis_validation.py`（免疫 30 µm / 15–50 µm 环 / 200 µm 匹配网格三尺度定位 + 血管–缺氧距离梯度 + 内皮–壁细胞阳性对照，纯置换检验）
  - `run_spatial_layered.sh` / `test_spatial_layered_synthetic.py`
- 远端 `scanpy` 环境一次性 `/tmp` 合成端到端自测（2,020 细胞 / 4 患者，植入免疫趋化区与血管缺氧梯度）：**全链路 `10 → 11 → 12` 通过（`SPATIAL_SYNTHETIC_END_TO_END_PASSED`）**；验证了 `Melanocytic_nonmalignant` 裁剪、`T_NK_other` 关口回退、6/6 谱系 QC 全过、免疫趋化区 30 µm 超额 `+0.350` 在 200 µm 匹配网格归并至 `0.000`、缺氧距离梯度 `rho = +0.954` 与内皮–壁细胞 `+0.285`。

## 8. Myeloid 全量进展更新与下一步

- **Myeloid 全量（`v4_myeloid`，533,830 细胞）已于 `2026-12-16T07:28:49Z` 顺利完成第一阶段**（`STATUS = READY_FOR_MANUAL_LABELS`，零报错）：
  - `60` 组装：`533,830 × 3,006`（223 s）；
  - `61` GPU scVI：200 epochs（1,213 s），验证 ELBO 稳定收敛至 `882.90`（第 195 轮 `883.17`）；
  - `62` 聚类与 R4 回连：`r4 = true`，`leiden_r0.8` 17 簇、`leiden_r1.5` 29 簇、`leiden_r2.5` 42 簇（种子 ARI 0.5965 / 重抽样 ARI 0.5289），且 `clusters_alt_harmony` 对照聚类已完成；V100 当前已重新空闲。
- **下一步**：
  1. **ICI 线**：立即读回 `v4_myeloid/clusters/cluster_review_leiden_r2.5.tsv` 人工定稿 `myeloid_labels_v1/` → 跑 `run_lineage_finalize.sh`，同时启动批 2 `v4_b_plasma`（47.3 万细胞）上 V100；
  2. **空间线**：用户审核 `scripts/spatial_layered_annotation_v1/` 后，在服务器先跑 `RCC_Xenium5K` & `MEL_Xenium5K` smoke test 与全量三层注释（CPU 并行，不抢 GPU）。
