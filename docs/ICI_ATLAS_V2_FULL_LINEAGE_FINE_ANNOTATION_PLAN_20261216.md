# ICI 图谱 v2：髓系与全谱系细注释方案（2026-12-16，运行前写定）

状态：**运行前方案（待审核）**，写于看到任何非 T/NK 谱系子集聚类结果之前。运行后如需改动规则、标签或参数，另起“运行后改动”一节写明依据，不修改本节。

前置依据：
- 大类共识与输入：[冻结候选版 v2 运行记录第八节](../runs/20261209_ici_atlas_v2_freeze_candidate_v2.md)
- T/NK 细注释范式与稳定性复盘：[T/NK 细注释方案](ICI_ATLAS_V2_TNK_FINE_ANNOTATION_PLAN_20261212.md)、[T/NK 稳定性检查](../inventories/analysis/2026-12-12/tnk_stability_v1/README.md)、[连续耗竭评分规格](ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md)
- 扩队列口径边界：[扩队列事前规格](ICI_ATLAS_V2_COHORT_EXPANSION_PRESPEC_20261213.md)
- 恶性细胞判定参考：[恶性判定 v1 与 TME 整合 v1](MALIGNANCY_TME_V1.md)

---

## 一、范围、输入与口径

- **细胞范围**：保持 ICI 图谱 v2 冻结候选的原 **16 个来源、4,933,574 个准入细胞**（`scope != excluded`，含骨架、查询肿瘤、非肿瘤参考三档），不中途并入扩队列波次一/二的新来源（新来源继续走连续评分预规格，避免中途改变分母与基线）。
- **大类来源**：`${RUN_ROOT}/v3_annotation/consensus/cell_broad_consensus_private.tsv.gz` 的 `final_broad` 列。
- **计数缓存**：`${RUN_ROOT}/v2_candidate/counts_panel/`（16,788 共享基因面板 `gene_panel_v2.tsv`，原始整数计数）。
- **已有参考注释**：
  1. CellTypist `Immune_All_Low`（v3 大类阶段已逐细胞跑完，直接复用）；
  2. 项目 R4 TME 参考模型 `${RUN_ROOT}/covarnet_pilot/r4_transfer/r4_celltypist.pkl`（含 40 个 TME 细节点：Myeloid 10、B 4、Stromal 8、Endothelial 6、T/NK 12；不含 Plasma）；通过既有 `32_celltypist_reference.py --keep-ids` 在各子集上按需预测。
  3. 两者及作者细标签均**只作对照，不直接定标签**。

各 v3 大类的本轮安排：

| `final_broad` | 细胞数 | 本轮批次 | 处理方式 |
|---|---:|---|---|
| `T` + `NK` | 3,368,017 | 已完成（v1） | 保留既有 `v4_tnk/labels_v1`；本轮不覆盖，后续是否重做 v2 另定 |
| `Myeloid` | 533,830 | **批 1（最高优先）** | 通用子集细注释流水线 + 连续程序评分 |
| `B` + `Plasma` | 311,070 + 162,237 = 473,307 | **批 2** | 合并入同一子集细注释 + 连续程序评分 |
| `Fibroblast` | 155,612 | **批 3a** | 独立子集细注释（含拆解大类聚类 26 肌成纤维/周细胞混合）+ 连续程序评分 |
| `Endothelial` | 60,111 | **批 3b** | 独立子集细注释 + 连续程序评分 |
| `Mast` | 20,234 | 保留大类 | 不并入 `Myeloid` 重聚；仅在批 1 内排查残余肥大细胞污染，汇总时并入 `Mast_TPSAB1` |
| `Epithelial_malignant` | 302,428 | **批 4（独立支线）** | **不跨癌种硬聚离散亚型**；按来源/单位做恶性 vs 正常上皮分离 + 泛癌连续元程序评分 |
| `ambiguous` | 20,035 | 保留标记 | 不强分，留作异常簇审计项（含大类聚类 5、13、41） |

---

## 二、吸取 T/NK v1 教训的四项硬性升级

T/NK 细注释稳定性检查发现：scVI 只训 30 轮远未收敛（ELBO 499.1 vs 200 轮 470.8），换成收敛嵌入后细胞一致率仅 0.621，`CD8_Tex`（0.525）与 `CD8_Tex_GZMK`（0.441）是最不稳的锚点，直接导致 E3 离散分支结论被连续评分推翻。本轮全谱系流程强制落入四项改进：

1. **scVI 必须训到收敛**：默认 `max_epochs=200`、早停监控验证集 ELBO（patience=15），在 `receipt.json` 记录每轮 ELBO 与是否触发早停。所有非 T/NK 谱系规模为 6 万–53 万（仅为 T/NK 的 2%–16%），单张 V100 32 GB 上收敛耗时可控。
2. **跨嵌入稳定性内嵌为必检项**：每个谱系除 r1/r2/r3 跨分辨率一致率、换 Leiden 种子 ARI、换抽样 ARI 外，**默认在同批 HVG 上补跑一个独立对照嵌入**（Harmony `batch=source` 或独立随机种子收敛 scVI，批 1 Myeloid 两项都可测），在 `65_lineage_stability.py` 里输出每个细标签的跨嵌入召回率：
   - 跨嵌入召回率 **≥ 0.70** 且 r2 可复现：标记为 `stable_discrete`，可用于离散比例推断；
   - 跨嵌入召回率 **< 0.70**：标记为 `gradient_or_embedding_sensitive`，下游不得仅凭离散标签下生物学结论，必须以对应的连续基因程序评分复核。
3. **双轨产出（离散细标签 + 不重叠连续程序评分）**：每个谱系在看到聚类前写死一套**基因互不重叠**的连续程序表，用与 `53_tex_unit_expression.py` 相同口径（面板 CP10K → log1p → 单位内该谱系均值 → 跨单位标准化）计算单位级程序评分，直接支持置换 p + 匹配基因零分布 p。
4. **面板基因覆盖率预检**：已在 16,788 基因真实面板（`gene_panel_v2.tsv`）上逐一校验全部标志基因与连续程序基因，以下已知缺失已提前规避：
   - **Myeloid**：`SELENOP` 缺失（已去除）；`G0S2`、`CD1C`、`LILRA4`、`CLEC9A`、`XCR1`、`LAMP3`、`CXCL9/10/11`、`SPP1`、`TREM2`、`FOLR2`、`MARCO`、`LGMN`、`VCAN`、`CSF3R`、`FCGR3B`、`CXCR2` **全部在面板内**。
   - **B / Plasma**：全部候选标志基因 **0 缺失**。
   - **Stromal**：`RGS5` 缺失；周细胞改用面板内完备的 `PDGFRB`、`MCAM`、`NOTCH3`、`CSPG4`、`NDUFA4L2`、`HIGD1B`、`KCNJ8`、`ABCC9`、`COX4I2` 与 `ACTA2`/`MYH11` 联合区分。
   - **Endothelial**：全部候选标志基因 **0 缺失**（含面板 v2 找回的 `ACKR1`）。
   - **Epithelial / Malignant**：`ALB`、`APOA2`、`MUC5AC`、`SCGB1A1`、`SFTPC` 缺失；肝细胞/肺上皮正常参照改用面板内存在的 `APOA1`、`TTR`、`SERPINA1`、`SFTPB`、`AGER`、`FOXJ1`、`KRT8/18/19`。

---

## 三、通用子集细注释流程（批 1、批 2、批 3a、批 3b 共用）

代码位置：`scripts/ici_atlas_v2_full_integration_prep_v1/`，采用**谱系配置驱动**（`lineage_specs.json`），避免复制四套硬编码脚本：

| 步骤 | 脚本 | 功能与关键参数 |
|---|---|---|
| 1. 组装与重选 HVG | `60_lineage_assemble.py` | 按 `final_broad` 抽取子集细胞；仅用该谱系细胞按 `seurat_v3`（`batch=source`，每 pointer 最多抽 30,000 细胞）重选 HVG（Myeloid / B_Plasma 3,000；Stromal / Endothelial 2,000）。剔除技术基因（`MT-`、`RPS/RPL`、`TR[ABDG][VDJ]`、`IG[HKL][VDJ]`、`HB*`、`MALAT1`、`ERCC-`）、应激/热休克基因、Tirosh 细胞周期基因、性染色体基因。谱系专属标志基因（含 B/浆恒定区 `IGHG1–4`/`IGHA1–2`/`IGHM`/`IGHD` 与非本谱系污染标志）强制保留在 `var.marker`，不进 HVG 模型。 |
| 2. 收敛 scVI + 独立对照嵌入 + R4 预测 | `61_lineage_scvi.py` + `32_celltypist_reference.py` | **主嵌入**：无标签 scVI（`n_latent=30`、2 层、256 隐单元、NB、layer norm、`encode_covariates=True`、`dropout=0.2`；`batch=library_key`，`<50` 细胞文库按来源合并；`max_epochs=200` + 早停 `patience=15`）。<br>**对照嵌入**（`--alt-harmony`）：在同批 HVG 上算 `CP10K → log1p → PCA 50 → Harmony(batch=source, theta=2)`，用于跨嵌入稳定性检验。<br>**R4 参考**：并行调用既有 `32_celltypist_reference.py --models r4_celltypist.pkl --keep-ids`。 |
| 3. 聚类与人工复核表 | `62_lineage_cluster_review.py` | 细胞数 > 25 万时按 `source × scope` 分层抽 25 万细胞建 kNN（k=15）与 Leiden（`r=0.8, 1.5, 2.5`），其余细胞按 15 近邻投票归类；细胞数 ≤ 25 万时全量建图不抽样。按谱系规则表输出每聚类的标志基因检出比例、均值 log 表达、自动建议标签（仅作提示）、非本谱系污染最高分、`Immune_All_Low` top3、R4 top3、作者细标签 top3、来源/范围/组织混合度、以及 Leiden 换种子与重抽样 ARI。 |
| 4. 混合父聚类二级子聚类 | `63_lineage_subcluster.py` | 对人工复核标记为 `SUB` 的混合父聚类，在同一收敛 scVI 潜空间上局部重聚（默认 `res=0.8–1.0`），输出子聚类复核表。 |
| 5. 应用人工标签与验收 | `64_lineage_apply_labels.py` | 读取人工定稿的 `cluster_labels.tsv`（与可选 `sub_labels.tsv`），生成逐细胞 `cell_<lineage>_fine_private.tsv.gz`（含 `fine_label`、`subcompartment`、`confidence`）及汇总表（细胞数、来源覆盖、与 CellTypist-Low 和 R4 一致率）。 |
| 6. 跨分辨率与跨嵌入稳定性 | `65_lineage_stability.py` | 沿用 `45_tnk_stability.py` 逻辑，同时评估（a）同嵌入 r0.8 / r1.5 / r2.5 多数标签回推一致率；（b）独立对照嵌入（Harmony 或收敛第二随机种子 scVI）上同分辨率聚类的逐标签召回率，自动写出 `stability_tier`（`stable_discrete` vs `gradient_or_embedding_sensitive`）。 |
| 7. 单位级连续程序评分 | `66_lineage_unit_programs.py` | 按单位 × 谱系（肿瘤组织、该谱系细胞数 ≥ 门槛）从 16,788 面板计数算 CP10K → log1p 均值与检出率，导出该谱系无重叠连续程序评分及匹配基因零分布候选池统计（不做任何显著性检验，留给下游预登记检验脚本）。 |
| 8. 全图谱细标签总表合并 | `67_merge_atlas_labels.py` | 合并 T/NK v1、Myeloid、B/Plasma、Stromal、Endothelial、Mast、Epithelial/Malignant 与 ambiguous，生成全图谱 4,933,574 细胞的一致性主表（保留原始来源、范围、置信度、稳定性分级与脚本/输入哈希回执）。 |

---

## 四、各谱系标签字典与判定规则（运行前写定）

规则说明：“高/低”均相对该谱系全部聚类的中位数而言；最终标签由人工结合检出比例、参考对照与来源分布逐簇定稿，证据不足或严重混合的标为 `Unresolved_*`，跨谱系污染标志检出 ≥ 0.30 的标为 `Contam_*`。

### 4.1 批 1：Myeloid（533,830 细胞）

主对照参考：R4（`Mye_Mono_VCAN`、`Mye_Mac_FOLR2`、`Mye_Mac_LGMN`、`Mye_Mac_MARCO`、`Mye_cDC1_CLEC9A`、`Mye_cDC2_CD1C`、`Mye_mregDC_LAMP3`、`Mye_pDC_LILRA4`、`Mye_Neutrophil_G0S2`、`Mye_Mast_TPSAB1`）+ CellTypist `Immune_All_Low`。

| 标签 | 所属区室 | 必需特征 | 支持特征 | 排除特征 | 对应 R4 |
|---|---|---|---|---|---|
| `Mono_CD14` | Monocyte | `CD14`、`VCAN`、`FCN1`、`S100A8`、`S100A9` 高 | `S100A12`、`SELL`、`EREG` | `C1QA`/`C1QB`/`FCGR3A`/`CSF3R` 低 | `Mye_Mono_VCAN` |
| `Mono_CD16` | Monocyte | `FCGR3A`、`FCN1` 高 | `LST1`/`CX3CR1`（可选）、低 `CD14` | `C1QA`/`CSF3R`/`FCGR3B` 低 | `Mye_Mono_VCAN` |
| `Mac_CXCL9_IFN` | Macrophage | `CXCL9`、`CXCL10`、`GBP1`、`STAT1` 高，`CD68` 高 | `CXCL11`、`IDO1`、`ISG15`、`CD274` | `CLEC9A`/`CD1C`/`LAMP3` 低 | `Mye_Mac_LGMN` / `Mye_Mac_FOLR2` |
| `Mac_SPP1_TREM2` | Macrophage | `SPP1`、`TREM2`、`APOE`、`CD68` 高 | `FN1`、`LGMN`、`GPNMB`、`CTSD`、`VEGFA` | `FOLR2`/`MARCO` 低 | `Mye_Mac_LGMN` |
| `Mac_C1Q_FOLR2` | Macrophage | `C1QA`、`C1QB`、`C1QC`、`FOLR2` 高 | `MRC1`、`CD163`、`LYVE1`、`MERTK`、`CCL18` | `SPP1`/`VCAN` 低 | `Mye_Mac_FOLR2` |
| `Mac_MARCO` | Macrophage | `MARCO`、`FABP4` 高（肺泡/脂质型） | `MCEMP1`/`FBP1`/`VSIG4`/`APOC1` | `VCAN`/`CD1C` 低 | `Mye_Mac_MARCO` |
| `Mac_IL1B_inflam` | Macrophage | `IL1B`、`NLRP3`、`CXCL8`、`CCL3` 高，`CD68` 高 | `CCL4`、`CXCL2`、`CXCL3`、`VEGFA` | `CSF3R`/`FCGR3B` 低 | `Mye_Mono_VCAN` / `Mye_Mac_LGMN` |
| `cDC1` | DC | `CLEC9A`、`XCR1`、`CADM1` 高 | `BATF3`、`HLA-DRA` | `CD1C`/`LILRA4`/`CD14` 低 | `Mye_cDC1_CLEC9A` |
| `cDC2` | DC | `CD1C`、`FCER1A`、`CLEC10A` 高 | `HLA-DQA1`、`HLA-DRA`、`CD209` | `CLEC9A`/`LAMP3`/`LILRA4` 低 | `Mye_cDC2_CD1C` |
| `mregDC_LAMP3` | DC | `LAMP3`、`CCR7`、`FSCN1` 高 | `BIRC3`、`CD274`、`CCL19` | `CD14`/`C1QA`/`LILRA4` 低 | `Mye_mregDC_LAMP3` |
| `pDC` | pDC | `LILRA4`、`IRF7`、`TCF4`、`CLEC4C` 高 | `GZMB`、`JCHAIN` | `CD68`/`CD14`/`MS4A1` 低 | `Mye_pDC_LILRA4` |
| `Neutrophil` | Granulocyte | `CSF3R`、`FCGR3B`、`CXCR2`、`G0S2` 高 | `PROK2`、`NAMPT`、`S100A8`、`S100A9` | `CD68`/`C1QA`/`HLA-DRA` 低 | `Mye_Neutrophil_G0S2` |
| `Mye_prolif` | Prolif | `MKI67`、`TOP2A` 高 + `CD68`/`LYZ` 高 | | | — |
| `Mye_ISG` | Macrophage/Mono | `ISG15`、`IFIT1`、`MX1`、`IFI6` 高（但 `CXCL9`/`CXCL10` 不高） | | | — |
| `Contam_mast` | Contamination | `TPSAB1`、`CPA3`、`KIT` ≥ 0.30 | 残余肥大细胞，汇总时单独归档 | | `Mye_Mast_TPSAB1` |
| `Contam_nonmyeloid` | Contamination | `CD3D/E`、`MS4A1/CD79A`、`EPCAM/KRT18`、`COL1A1`、`PECAM1` 任一谱系 ≥ 0.30 | | | — |

**Myeloid 连续基因程序（互不重叠，全部已在面板 v2 核实存在）**：
- `mye_CXCL9_IFN`：`CXCL9, CXCL10, CXCL11, GBP1, STAT1, IDO1`
- `mye_SPP1_TAM`：`SPP1, TREM2, GPNMB, FN1, LGMN, CTSD, FABP5`
- `mye_C1Q_FOLR2`：`C1QA, C1QB, C1QC, FOLR2, MRC1, CD163, MERTK`
- `mye_Mono_classical`：`CD14, VCAN, FCN1, S100A8, S100A9, S100A12`
- `mye_mregDC`：`LAMP3, CCR7, FSCN1, BIRC3, CD274`
- `mye_cDC1`：`CLEC9A, XCR1, CADM1, BATF3`
- `mye_cDC2`：`CD1C, FCER1A, CLEC10A, HLA-DQA1`
- `mye_Neutrophil`：`CSF3R, FCGR3B, CXCR2, G0S2, PROK2, NAMPT`

> **边界提示**：肿瘤相关巨噬细胞（`Mac_CXCL9_IFN`、`Mac_SPP1_TREM2`、`Mac_C1Q_FOLR2`、`Mac_IL1B_inflam`）在组织内常呈连续极化谱，预期部分标签的跨嵌入召回可能低于 0.70；因此下游“CXCL9⁺ 髓系与 Tex–Tph 共变”正式检验必须以**连续程序评分**为主、离散标签为辅。

### 4.2 批 2：B & Plasma（473,307 细胞）

主对照参考：R4（`B_naive_FCER2`、`B_mem_GPR183`、`B_GC_RGS13`、`B_atypical_ZEB2`）+ CellTypist `Immune_All_Low`（含 Plasma cells / Plasmablasts）。

| 标签 | 所属区室 | 必需特征 | 支持特征 | 排除特征 |
|---|---|---|---|---|
| `B_naive` | B | `MS4A1`、`TCL1A`、`IGHD`、`FCER2` 高 | `IL4R`、`SELL`、`CD79A` | `CD27`/`MZB1`/`JCHAIN` 低 |
| `B_mem` | B | `MS4A1`、`CD27`、`TNFRSF13B`、`GPR183` 高 | `AIM2`、`CRIP1` | `IGHD`/`BCL6`/`MZB1` 低 |
| `B_atypical` | B | `MS4A1`、`ITGAX`、`TBX21`、`ZEB2` 高 | `FCRL4`、`FCRL5` | `TCL1A`/`MZB1` 低 |
| `B_GC` | B | `MS4A1`、`BCL6`、`RGS13`、`AICDA` 高 | `MEF2B`、`MKI67` | `MZB1`/`JCHAIN` 低 |
| `B_ISG` | B | `MS4A1`、`ISG15`、`IFIT1`、`MX1`、`IFI6` 高 | | `MZB1` 低 |
| `B_prolif` | Prolif | `MS4A1`、`MKI67`、`TOP2A` 高（无 `BCL6`/`RGS13`） | | `MZB1` 低 |
| `Plasmablast` | Plasma | `MZB1`、`JCHAIN`、`MKI67`、`TOP2A` 高 | `XBP1`、`PRDM1` | `MS4A1` 低 |
| `Plasma_IgG` | Plasma | `MZB1`、`JCHAIN`、`XBP1`、`IGHG1`/`IGHG2`/`IGHG3`/`IGHG4` 高 | `SDC1`、`PRDM1`、`SSR4` | `MS4A1`/`IGHA1` 低 |
| `Plasma_IgA` | Plasma | `MZB1`、`JCHAIN`、`IGHA1`/`IGHA2` 高 | `XBP1`、`SSR4`、`DERL3` | `MS4A1`/`IGHG1` 低 |
| `Plasma_IgM` | Plasma | `MZB1`、`JCHAIN`、`IGHM` 高 | `XBP1` | `MS4A1`/`IGHG1`/`IGHA1` 低 |
| `Contam_pDC_or_other` | Contamination | `LILRA4`、`CD3D/E`、`LYZ/CD68`、`EPCAM`、`COL1A1` ≥ 0.30 | | |

**B / Plasma 连续基因程序（互不重叠，全部在面板 v2 核实存在）**：
- `b_naive`：`TCL1A, IGHD, FCER2, IL4R`
- `b_memory`：`CD27, TNFRSF13B, GPR183, AIM2, CRIP1`
- `b_atypical`：`ITGAX, TBX21, FCRL4, FCRL5, ZEB2`
- `b_GC`：`BCL6, RGS13, AICDA, MEF2B`
- `plasma_core`：`MZB1, JCHAIN, XBP1, SDC1, PRDM1, SSR4, DERL3`
- `plasma_IgG`：`IGHG1, IGHG2, IGHG3, IGHG4`
- `plasma_IgA`：`IGHA1, IGHA2`

### 4.3 批 3a：Fibroblast / Mural（155,612 细胞）

主对照参考：R4（`Str_Fib_PI16`、`Str_Fib_APOD`、`Str_Fib_CCL19`、`Str_Fib-subepithelial_PDGFRA`、`Str_CAF-matrix_COL11A1`、`Str_CAF-inflam_CXCL8`、`Str_Pericyte_RGS5`、`Str_SMC_MYH11`）；CellTypist 仅用于免疫污染提示。

| 标签 | 所属区室 | 必需特征 | 支持特征 | 排除特征 |
|---|---|---|---|---|
| `Pericyte` | Mural | `PDGFRB`、`MCAM`、`NOTCH3`、`NDUFA4L2`/`HIGD1B` 高 | `CSPG4`、`KCNJ8`、`ABCC9`、`COX4I2`、`ACTA2`（注：`RGS5` 缺面板） | `DCN`/`LUM`/`PDGFRA`/`MYH11` 低 |
| `SMC` | Mural | `MYH11`、`ACTA2`、`TAGLN`、`CNN1` 高 | `DES`、`MYL9` | `DCN`/`PDGFRA`/`COL1A1` 低 |
| `CAF_matrix` | CAF | `COL1A1`、`POSTN`、`LRRC15`、`MMP11`、`CTHRC1` 高 | `COL11A1`、`FN1`、`INHBA`、`COMP`、`FAP` | `MYH11`/`PI16` 低 |
| `CAF_inflam` | CAF | `CXCL12`、`CXCL14`、`CFD`、`C3`、`IL6` 高 | `CXCL8`、`LIF`、`HAS1`、`PDGFRA` | `LRRC15`/`MYH11` 低 |
| `CAF_ap` | CAF | `HLA-DRA`、`CD74`、`SLPI` 高 + `COL1A1`/`DCN` 高 | `PDGFRA` | `PTPRC`/`CD68` 低（严查巨噬双细胞） |
| `Fib_PI16` | Fibroblast | `PI16`、`DPT`、`MFAP5`、`CD34` 高 | `DCN`、`LUM`、`FBLN1` | `LRRC15`/`ACTA2` 低 |
| `Fib_APOD` | Fibroblast | `APOD`、`DCN`、`LUM` 高 | `FBLN1`、`CFD` | `LRRC15`/`MYH11`/`PI16` 低 |
| `Fib_CCL19` | Fibroblast | `CCL19`、`CCL21` 高 + `DCN`/`LUM` 高 | 网状成纤维（TLS 相关） | `PECAM1`/`PROX1` 低 |
| `Fib_subepithelial` | Fibroblast | `PDGFRA`、`CXCL14`、`FBLN1` 高 | 上皮下成纤维 | `LRRC15`/`MYH11` 低 |
| `Fib_prolif` | Prolif | `MKI67`、`TOP2A` + `COL1A1`/`DCN` 高 | | |
| `Contam_nonstromal` | Contamination | `PTPRC`/`CD3D`/`LYZ`/`EPCAM`/`PECAM1` ≥ 0.30 | | |

**Stromal 连续基因程序（互不重叠，全部在面板 v2 核实存在）**：
- `str_myCAF_matrix`：`POSTN, LRRC15, MMP11, CTHRC1, COL11A1, INHBA, COMP, FAP`
- `str_iCAF_inflam`：`CXCL12, CFD, C3, IL6, LIF, HAS1, CXCL8`
- `str_Fib_universal`：`PI16, DPT, MFAP5, CD34, FBLN1`
- `str_Pericyte`：`PDGFRB, MCAM, NOTCH3, CSPG4, NDUFA4L2, HIGD1B, KCNJ8, ABCC9, COX4I2`
- `str_SMC`：`MYH11, CNN1, DES, ACTA2, TAGLN, MYL9`
- `str_Fib_CCL19`：`CCL19, CCL21, APOD, CXCL14`

### 4.4 批 3b：Endothelial（60,111 细胞）

主对照参考：R4（`Endo_arterial_GJA5`、`Endo_venous_ACKR1`、`Endo_capillary_CA4`、`Endo_capven_COL15A1`、`Endo_tip_ESM1`、`Endo_lymphatic_CCL21`）。

| 标签 | 所属区室 | 必需特征 | 支持特征 | 排除特征 |
|---|---|---|---|---|
| `EC_arterial` | Vascular_EC | `GJA4`、`GJA5`、`EFNB2`、`SOX17` 高 | `SEMA3G`、`HEY1` | `ACKR1`/`PROX1` 低 |
| `EC_venous` | Vascular_EC | `ACKR1`、`SELP`、`SELE` 高 | `VCAM1`、`MADCAM1`、`IL6R`（含 HEV 样静脉） | `GJA5`/`PROX1`/`ESM1` 低 |
| `EC_capillary` | Vascular_EC | `CA4`、`RGCC`、`CD36` 高 | `KDR`、`FLT1` | `ACKR1`/`PROX1`/`ESM1` 低 |
| `EC_capven_COL15A1` | Vascular_EC | `COL15A1`、`PLVAP` 高 | `KDR`、`VWF` | `PROX1`/`GJA5` 低 |
| `EC_tip` | Vascular_EC | `ESM1`、`ANGPT2`、`PGF`、`APLN` 高 | `INSR`、`DLL4`、`CXCR4`、`KDR` | `ACKR1`/`PROX1` 低 |
| `EC_lymphatic` | Lymphatic_EC | `PROX1`、`PDPN`、`LYVE1`、`CCL21` 高 | `TFF3` | `VWF`/`ACKR1` 低 |
| `EC_ISG` | Vascular_EC | `ISG15`、`IFIT1` + `PECAM1`/`CDH5` 高 | | |
| `EC_prolif` | Prolif | `MKI67`、`TOP2A` + `PECAM1`/`CDH5` 高 | | |
| `Contam_nonendo` | Contamination | `PTPRC`/`CD3D`/`LYZ`/`COL1A1`/`ACTA2`/`EPCAM` ≥ 0.30 | | |

**Endothelial 连续基因程序（互不重叠，全部在面板 v2 核实存在）**：
- `ec_arterial`：`GJA4, GJA5, EFNB2, SOX17, SEMA3G, HEY1`
- `ec_venous_HEV`：`ACKR1, SELP, SELE, VCAM1, MADCAM1, IL6R`
- `ec_capillary`：`CA4, RGCC, CD36, PLVAP, COL15A1`
- `ec_tip_angiogenic`：`ESM1, ANGPT2, PGF, APLN, INSR, DLL4, CXCR4`
- `ec_lymphatic`：`PROX1, PDPN, LYVE1, CCL21, TFF3`

### 4.5 批 4：Epithelial / Malignant（302,428 细胞，独立支线）

- **不走跨癌种无监督离散重聚**（避免得到癌种/患者孤岛）。
- **两步处理**：
  1. **恶性 vs 正常上皮判定**：按来源 × 单位执行，参考 [MALIGNANCY_TME_V1.md](MALIGNANCY_TME_V1.md) 共识框架（使用服务器已有 `scmalignant` / `scatomic_py` 环境 + 基于同单位免疫/基质参考的染色体滑窗 CNV 得分与相关系数），将 `Epithelial_malignant` 拆分为 `Malignant`、`Epithelial_nonmalignant`、`Epithelial_uncertain`，并专门核查已知异常簇（HCC 肝细胞样聚类 3 用 `APOA1`/`TTR`/`SERPINA1`/`KRT8/18` 校验；GSE286827 聚类 49 回溯作者注释与双细胞得分）。
  2. **恶性细胞连续程序评分**：沿用 T4 的 Gavish 泛癌元程序，重点输出与免疫/血管线直接衔接的连续状态（`mal_IFN_MHCII`、`mal_Hypoxia`、`mal_pEMT`、`mal_CellCycle`、`mal_Stress`）。
- 批 4 脚本将在批 1–3 完成并在服务器核查 `scmalignant` / `scatomic_py` 实际入口后再单独落盘运行，不与批 1–3 耦合。

---

## 五、验收与汇报标准

每个谱系交付时必须附以下五项（纯描述，不做显著性检验）：
1. **面板与组装回执**（`assemble/receipt.json`）：细胞数、HVG 数、标志基因缺失列表（应为空）、来源与范围分布；
2. **训练收敛回执**（`scvi/receipt.json`）：验证集 ELBO 曲线、实际运行轮数、是否早停收敛；
3. **复核与标签依据表**：每聚类/子聚类的标志基因检出率、均值 log 表达、CellTypist-Low 与 R4 对照组成、人工定标签理由与置信度；
4. **稳定性报告**（`stability/label_stability_summary.tsv` 与 `label_stability_by_label.tsv`）：r0.8/r1.5/r2.5 跨分辨率一致率、Leiden 种子与重抽样 ARI、跨嵌入（Harmony 对照）逐标签召回率与 `stability_tier`；
5. **连续程序回执**（`programs/receipt.json`）：各程序基因检出率与单位细胞数覆盖表。

---

## 六、计算执行顺序与资源预算（待审核通过后启动）

1. **本地轻量验证（本轮已完成）**：`py_compile` + 合成计数数据端到端跑通 `60 → 61(cpu 2 epochs + harmony) → 62 → 63 → 64 → 65 → 66 → 67`。
2. **服务器执行顺序（`${RUN_ROOT}`，Tesla V100 32 GB）**：
   - 先跑 **Myeloid smoke test**（每 pointer ≤ 3,000 细胞，验证真实数据接口与零报错）；
   - 再跑 **Myeloid 全量（53.4 万）** → 人工读回 `cluster_review` 表定 `myeloid_labels_v1` → 跑二级子聚类、贴标、稳定性与连续程序；
   - 随后按同样流程依次推进 **B/Plasma（47.3 万）→ Stromal（15.6 万）→ Endothelial（6.0 万）**；
   - 全部完成后运行 `67_merge_atlas_labels.py` 输出全图谱细标签总表，再进入批 4（Epithelial/Malignant CNV 支线）。
