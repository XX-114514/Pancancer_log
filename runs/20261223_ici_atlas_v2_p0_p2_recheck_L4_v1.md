# ICI Atlas v2 P0–P2 全流程核查、T/NK 身份重建与 Atlas31 风格 L4 v1 分级发布（2026-12-23）

- **遵循的 `GUARDRAILS` 专题卡片**：`GUARDRAILS.md`（`origin/main`）、`guardrails/gene-space.md`（`G-33`）、`guardrails/annotation.md`（`G-18`/`G-35`/`G-36`/`G-37`）、`guardrails/stats.md`（`G-38`）、`guardrails/server.md`（`G-20`/`G-22`/`G-39`），以及 `decisions/ADR-0009`（Atlas31 L4 v1.4 三视图架构）。
- **脚本目录**：`scripts/ici_atlas_v2_full_integration_prep_v1/`（`71_p0_1_clinical_reconciliation.py`、`71b_p0_1_canonical_clinical_v2.py`、`72_p0_2_3_masks_qc_and_p1_2_4_fixes.py`、`73_p1_1_scib_updated_broad.py`、`74a_tnk_identity_clean_embed.py`、`74b_tnk_identity_cluster_and_validate.py`、`75_p1_4_epithelial_cnv.py`、`76_p2_atlas31_style_release.py`）。
- **远端运行目录（逻辑路径）**：`${PANCANCER_ROOT}/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1`（只读基线：`${SCRATCH_STAGE6_ROOT}/20261217_ici_atlas_v2_upstream_remediation_v1` 与 `${PANCANCER_ROOT}/runs/20261207_immune_atlas_v2_ici_dedup_qc_v1`）；总占盘 4.9 GB，全部作业以 `0:0` 结束且不覆盖历史目录（`G-03`）。
- **本地脱敏发布包与审计表**：`inventories/analysis/2026-12-23/p0_p2_recheck_v1/`（含 `ici_atlas_v2_L4_v1/{ici_atlas_v2_L4_v1.tsv,ici_atlas_v2_nodes.tsv,cohort_admission_summary.tsv,verify.py,SHA256SUMS,release_receipt.json}`）。

---

## 一、P0 核查与修复（临床准入、基因掩码、双细胞与 `G-35`）

### 1. P0-1 逐患者治疗方案、时点、终点家族与配对关系（`71` / `71b`）
- **16 队列全量核对**：4,757,021 细胞 / 873 样本单元 / 400 患者实现 100% 临床对齐（13 个队列 100% 匹配 P1 v4 临床清单，其余 3 个队列直接以原始 `obs` 与 `cell_scope_v3` 核实）。
- **关键临床口径纠偏**：
  1. `GSE236581`（`G-12`）：查阅官方 GEO 特征表证实 `I = Pre, II = On, III = On, IV = Post`（非肿瘤分期），恢复 **22 例全组织配对 CRC 患者**（其中 20 例双时点均通过 `gate_tnk_ready`）。
  2. `GSE246613`：原始 `pCR` 列与 P1 清单均为 `pathologic_pCR_author`，修正为 **`pathological`** 终点家族（非影像/临床）。
  3. `GSE235863`：从原始 zarr `sample` 名称解析 `pre/post`，恢复 5 例双时点均达标的配对 HCC 患者。
  4. `G-38` 非 ICI 臂隔离：将 **72 例非 ICI / 特殊终点肿瘤患者**严格标记 `ici_arm_admissible=False`，排除出真实 ICI 主分析（`GSE266919` 12 例 `Nab-PTX` + 5 例残留 `PTX`；`GSE169246` 7 例 `Paclitaxel`；`GSE294109` 1 例 `Cabozantinib` + 2 例 `Untreated`；`GSE294273` 4 例 `Untreated`；`GSE305078` 32 例无应答基线；`GSE256326` 9 例全进展超进展队列）。
  5. `GSE266919` `Nab-PTX+Anti-PD-L1`（12 例，9 R / 3 NR）标注 `gse266919_non_recist_sd_caveat=True`（作者 R/NR 将 SD 拆分，非标准 RECIST）。
- **TNBC 跨队列去重验证**：`GSE169246` vs `GSE266919` 16-bp barcode 全两两患者比对确认 `n_patient_pairs_jaccard_ge_0p15 = 0`（`max_jaccard_all = 0.0001`），无活跃重复患者。
- **真实 ICI 肿瘤准入汇总**（见 `cohort_admission_summary.tsv`）：
  - `pathological` 家族：6 队列，**148 例**（`gate_tnk_ready` 达标 **142 例**：63 R / 79 NR；另有 `GSE200996` 7 例 Medium 仅作有序敏感性）。
  - `imaging_clinical` 家族：8 队列，**135 例**（`gate_tnk_ready` 达标 **125 例**：73 R / 52 NR）。
  - 配对患者：9 队列共 **149 例**临床配对真实 ICI 肿瘤患者，其中 **114 例**满足双时点（pre 与 post）均通过 `gate_tnk_ready`（含 70 例全组织骨架配对）。
  - 全组织生态位单元（`backbone`）：真实 ICI **211 / 192 / 161** 单元（4/5/6-view）；含非 ICI 全组织基线骨架 **249 / 225 / 188** 单元。

### 2. P0-2 基因测量掩码与补零审计（`72`，`G-33`）
- 面板 16,788 基因在 16/16 来源级别 100% 测到；补跑本谱系内分片级定量审计（`in_lineage_shard_zerofill_marker_audit.tsv`）证实：在全部 **136 个主分析准入簇 × 本谱系核心 marker** 中，单个 marker 最大未测细胞占比仅 **`0.025%`**（`Myeloid_mregDC_LAMP3_c41 × XCR1`，2/7,878；T/NK 全为 `0.000%`），唯一 ≥0.5% 的 3 项（`Endothelial_30/39`）均已在 `Q` 级双细胞污染簇中。
- 分片级别高未测 HVG 警示已导出（`hvg_unmeasured_by_shard.tsv`）：仅 `GSE123813__GSE123813_scc`（19.2–25.4% HVG 未测）与 `GSE266919` 谱系分片（`NKcell` 19.6–29.7%、`CD8Tcell` 5.8–10.6%）>5%。所有分片×基因掩码已持久化至 `p0_2_masks/panel_v2_gene_masks.npz`。

### 3. P0-3 双细胞、环境 RNA 与 `G-35` HVG 泄漏（`72`）
- 定位出上游 Stage-6 `fail_legacy_doublet_or_excl` 漏筛的精确根因：`cell_scope_v3` 中 `v1_residual_doublet` 与 `v1_annotation_exclude` 存为浮点字符串 `'1.0'`（并集均为 649 细胞），并核实其余旧版列（`v1_ambient_high_loss`, `v1_ex_vivo`）无任何漏筛（均为 0）。全部 **649 个**残留双细胞/排除细胞在 L4 v1 中统一隔离至 `Doublet_Q_Q_residual_doublet`（`Q` 级排除）。
- 明确口径：DecontX 在本版本用于**环境污染评分（`decontx_contam`）与污染细胞/簇 QC 过滤**，未用去污染矩阵替换下游原始 UMI 表达计数；下游 DE/程序分析须纳入污染敏感性核查。
- 量化了 Stage-6 6 个模型的 `G-35` 泄漏（`g35_hvg_leakage_full_list.tsv`）：`broad_v3` 48/4000（1.20%）、`t_nk` 61/3000（2.03%）、`myeloid` 58/3000（1.93%）、`b_plasma` 65/3000（2.17%）、`stromal` 42/2000（2.10%）、`endothelial` 41/2000（2.05%）。

---

## 二、P1 重评与重建（`scIB`、Myeloid/B、T/NK 身份重建、上皮 CNV 与基质）

### 1. P1-1 更新大类标签 `scIB` 基准（`73`，`n = 74,131` 非 `qc_flag` 骨架细胞）

| Embedding | L1 (`batch=source`) Batch / Bio / Total | L2 23 亚区 (`batch=source`) Batch / Bio / Total | L1 (`batch=library`, 323) Batch / Bio / Total |
|---|---:|---:|---:|
| `Unintegrated_PCA` | 0.338 / 0.772 / 0.599 | 0.332 / 0.693 / 0.548 | 0.373 / 0.780 / 0.618 |
| `Harmony_source` | 0.602 / 0.802 / 0.722 | 0.620 / 0.698 / 0.666 | 0.492 / 0.810 / 0.683 |
| `Harmony_library` | 0.607 / **0.811** / **0.730** | 0.628 / **0.711** / **0.678** | 0.585 / **0.814** / **0.722** |
| `scVI_backbone_v3` | **0.619** / 0.748 / 0.696 | **0.636** / 0.686 / 0.666 | **0.621** / 0.751 / 0.699 |

### 2. P1-2 Myeloid 与 B/Plasma 复核（`72`）
- **Myeloid**（50 簇 / 509,767 细胞）：40 簇准入主分析（466,530 细胞 = 91.52%）、4 `Q`（17,257）、6 `G-18` 单来源非 Q（25,980，含 `Mac_MARCO` c40 `57.6%`）。按 `G-36`/`G-37` 将共表达 `CD1C/FCER1A/CLEC10A` 与 `CD14/C1QA` 的 c39（34,820）和 c2（4,548）中性命名为 `Myeloid_CD1Cprog_CLEC10A` / `Myeloid_CD1Cprog_LAMP3` 并仅放 `state_node`；`cDC1`（c42）、`mregDC_LAMP3`（c41）、`pDC`（c44）为 Grade A。
- **B/Plasma**（41 簇 / 460,884 细胞）：34 簇准入主分析（390,524 细胞 = 84.73%）、2 `Q`（11,902）、5 `G-18` 单来源非 Q（58,458，主要为 `GSE236581` CRC 黏膜来源 `Plasma_IgA` c13/29/30/31，保留于 `sensitivity_nonQ=1`）。

### 3. P1-3 T/NK 稳定身份层重建（`74a` / `74b`，3,079,360 细胞）
- **特征净化**：1,534 个身份特征（1,500 净 HVG + 34 经典身份锚点，16/16 来源全测，0 零计数细胞），严格剔除 `G-35`、扩展细胞周期、ISG、应激与耗竭态基因。
- **训练与稳定性**：120 轮 GPU scVI（`val_elbo 445.41 → 344.98`，末 10 轮 -0.27%）；无偏 ARI 分解：同样本 `S1` 原始 Leiden `r=2.0` 换种子 `ARI = 0.5847`（`NMI = 0.6285`），kNN 投票平滑一致率 `0.8960`（`ARI = 0.8092`），独立双子样本 `S1` vs `S2` 投票后全量 `ARI = 0.5269`。
- **身份节点验收**：整体 `Harmony r=2.0` 召回从旧版 `0.463` 升至 **`0.7598`**（+29.7 pts），独立重抽样 `S2` 召回 **`0.8438`**；`CD8_ab`（1,175,259，CD8 纯度 `96.42%`，`Harmony 0.7537`）、`CD4_conv`（927,316，CD4 纯度 `82.17%`，`Harmony 0.9199`）、`CD4_Treg`（249,893，CD4 纯度 `93.83%`，`Harmony 0.7340`）、`NK_CD56dim`（217,105，`Harmony 0.8155`）、`MAIT`（185,077，主分析 175,612，`KLRB1 93.1%`）、`NK_CD56bright`（159,192，`top_source_frac=0.405` 通过 `G-18`）；16 来源 LOSO 最小 `r ≥ 0.9917`；`T_ambiguous_identity`（164,702，含 `TNK_Prolif` 77K / `TNK_Stress_HSP` 87K）仅入 `state_node`；顺带捕获 255 细胞残留上皮/基质污染 `TNK_Q_c23`。同步落盘 **10 个 `G-33` 掩码校正正交连续程序评分** + `Prolif/ISG/Stress` 瞬时标志。

### 4. P1-4 上皮 `infercnvpy` CNV 判定（`75`）与基质/内皮审计（`72`）
- **上皮 CNV**（295,671 细胞，Atlas31 `cnv_recall_v1` 协议 + `G-33` 分片掩码 + 60 个 `normal_adjacent` 对照）：`tumour_metastasis` `91.25% cnv_high`，`tumour` `57.24% cnv_high` / `24.59% cnv_neg`，`blood` `0.0%`，`GSE176021 normal_adjacent` `0.0%`。
- **敏感性与警示**：`epi_cnv_strict_ge2`（≥2 显著臂）将 `GSE236581 normal_adjacent` 假阳性由 `12.31%` 降至 `2.76%`（4.5×）；`GSE206325 normal_adjacent`（HCC 癌旁肝 `73.75%`）标记 `cnv_liver_ref_caveat=1`；按中性原则将节点命名为 `Epithelial_cnv_high_malignant_like` 与 `Epithelial_cnv_negative`（CNV 阴性不单独等同于正常上皮，涵盖 `GSE236581` dMMR/MSI-H CRC 等近二倍体肿瘤）。
- **基质/内皮**：无遗漏大 `CAF_ap`（`Fib_CCL19` c25 5,535 细胞通过 `G-18` 准入主分析）；28 个基质与 19 个内皮非 Q 簇因全组织队列集中 `top_source_share ≥ 0.50` 标 `_singlesource`，保留于 `sensitivity_nonQ=1`。

---

## 三、P2-1 `ici_atlas_v2_L4_v1` 正式发布与验证（`76`，含 Codex 审查反馈修订）

- **体量与准入**：234 簇、4,757,021 细胞（Grade A: 80, B: 104, C: 13, Q: 37；全谱系统一 `Harmony ≥ 0.70` A 级门槛，将 `MAIT` 与 `NK_CD56bright` 调为 Grade B）；主分析准入 **136 簇 / 4,299,652 细胞（90.39%）**；`Q` 排除 37 簇 / 250,455 细胞（5.26%）；`G-18` 单来源非 Q 排除 61 簇 / 206,914 细胞（4.35%）。
- **三套非累加节点视图**：**37 `identity_node` / 24 `state_node` / 136 `cluster_node`**。
- **机器自检结果**：`python3 verify.py` 在服务器端与本地脱敏目录均输出：
  `ICI Atlas v2 L4 v1 OK: 234 clusters, 136 eligible (4,299,652 cells), 37/24/136 nodes`
- **SHA256 校验和**（`inventories/analysis/2026-12-23/p0_p2_recheck_v1/ici_atlas_v2_L4_v1/SHA256SUMS`）：
  - `ici_atlas_v2_L4_v1.tsv`: `99d449d4a94167f2779df19255c66adbc77a5c9b7a1440e2614e8540d0def856`
  - `ici_atlas_v2_nodes.tsv`: `014a5eef0fffc70a63caf375dafb39d09d6560cf385a48b73a2cde6dd199b1c8`
  - `cohort_admission_summary.tsv`: `73b8fb7ff8d797eee54123ee0254f1978e517ce4245bfc4a3608953cd9d0b0a3`
  - `verify.py`: `9d2716d6718a88699bb52a21ea9326fb801fcc05cd6e3821a9412117c6c40d47`
