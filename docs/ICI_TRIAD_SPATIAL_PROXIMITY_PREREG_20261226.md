# CXCL13⁺ CD4、CXCL9⁺ 髓系与耗竭 CD8 空间邻近验证：预登记规则（2026-12-26）

> **性质：运行前预登记（G-11）。** 写定并提交本文件时，仅核对了面板 `var` 基因表与 `atlas31_v14_spatial_20261223/` 既有分层注释的非坐标细胞计数（阶段 0），**未读取任何空间坐标、未计算任何邻近统计量、未查看任何临床应答分层结果**。本文件提交推送至 `origin/main` 之后才执行真实空间计算；运行后只修代码错误，规则若有缺漏则两版并报并标为 post hoc。
>
> **已读护栏卡片**：主清单（`GUARDRAILS.md`）、`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`。
>
> **协作边界（G-02、G-03、G-25）**：
> - 并行会话已完成 Atlas31 WS2（HYPO 与同程序 ISG 跨谱系空间检验，`runs/20261224_atlas31_ws2_spatial.md`）、P3.5（`CHIT1⁺` 巨噬/`FCN1⁺` 单核两对候选，`runs/20261222_atlas31_v14_downstream.md`）、ICI L4 v1 模块复核（`runs/20261225_ici_atlas_v2_L4_niche_v1.md`）与外部配对验证（`runs/20261226_ici_triad_external_validation_v1.md`）。本分析聚焦三联体（`CXCL13⁺ CD4`、`CXCL9⁺ 髓系`、`耗竭 CD8`）的空间邻近性与三元共现，不重叠。
> - **G-25 执行口径**：**不在主服务器上新下载任何空间数据，也不在主服务器上重新注释任何原始空间对象**。仅只读复用主服务器已由 2026-12-23 会话完成全量三层注释的 3 套 Xenium Prime 5K 产物（`${PANCANCER_ROOT}/atlas31_v14_spatial_20261223/`，原目录只读不改），并将轻量化汇总表（`< 5 MB`）写入新建运行目录 `${RUN_ROOT}/20261226_ici_triad_spatial_proximity_v1/`（G-03）。其余单细胞平台（如 `CRC_CosMx1k`）的跨平台重现留待专用空间服务器执行；因此本轮的最高跨平台结论按 WS2 R6 口径**上限锁定为单一平台（Xenium Prime 5K）多癌种复现**，不得宣称跨平台确证。

---

## 0. 阶段 0 已核实事实（不含任何空间坐标或效应读数）

### 0.1 面板基因覆盖（`var` 表实测）
- **3 套 Xenium Prime 5K**（`RCC_Xenium5K` S-BIAD4387、`MEL_Xenium5K` GSE316387、`TNBC_Xenium5K` GSE348499，均含 5,001 共有面板基因；TNBC 按 `measured_in_all_patients` 口径）：50 个目标与对照基因中 **45/50 齐全**。核心三联体基因（`CXCL13`、`CD4`、`PDCD1`、`ICOS`、`TOX2`、`IL21`、`CXCL9`、`CXCL10`、`CXCL11`、`GBP1`、`IDO1`、`STAT1`、`CD68`、`CSF1R`、`LAMP3`、`CLEC9A`、`CD8A`、`CD8B`、`HAVCR2`、`LAG3`、`TIGIT`、`ENTPD1`、`TOX`、`CTLA4`、`IFNG`、`CXCR3`）与特异性对照基因（`FOXP3`、`IFIT1/2/3`、`MX1`、`RSAD2`、`OAS1`、`MS4A1`、`CD19`）**全部覆盖**；缺失 5 个非核心基因（`SPP1`、`C1QA`、`ACKR1`、`CCL21`、`LTB`）。
- 其他盘上平台说明（本轮不新注释）：`CRC_CosMx1k`（GSE303070，41/50，含 `CXCL13/CXCL9/PDCD1/HAVCR2/LAG3/TOX`）为最优跨平台候选，留待空间服务器；`PDAC_CosMx1k` 与 `NSCLC_CosMx960` 缺失 `CXCL13`，无法检验 `CXCL13⁺ CD4`。

### 0.2 阶段 0 准入单元与细胞计数（`depth >= 40`，排除 RCC Post-ICB `DI10` 作为主集）

| 面板 | 主分析独立单元 / 切片 | `CD4_CXCL13`（≥30 单元） | `Mye_CXCL9`（≥30 单元） | `CD8_Tex`（≥30 单元） | `CD4_FOXP3_no13`（≥30） | `Mye_TypeI_ISG`（≥30） | `Mye_LAMP3`（≥30） |
|---|---:|---:|---:|---:|---:|---:|---:|
| `RCC_Xenium5K` | 9 患者 / 41 切片（另单报 `DI10`） | 1,516（7） | 40,543（9） | 53,386（9） | 7,217（9） | 73,871（9） | 8,479（9） |
| `MEL_Xenium5K` | 15 区域 / 15 切片（非患者键） | 4,256（12） | 36,123（14） | 7,366（12） | 4,856（13） | 17,476（15） | 3,035（13） |
| `TNBC_Xenium5K` | 44 患者 / 44 切片 | 18,004（34） | 121,218（43） | 5,786（24） | 16,139（40） | 81,329（43） | 21,358（40） |

*注*：S0 关口中 `CD8T_Tex` 在 `RCC_Xenium5K`（召回 0.695/精确 0.645）与 `MEL_Xenium5K`（0.717/0.623）通过，在 `TNBC_Xenium5K` 未通过（精确 0.592，回退为 `not_measurable`）；`CD4T_CXCL13` 在三个面板全部通过（0.75–0.82）。故主定义采用全三面板统一的 **Layer 3 谱系内标志定义**，并在 `RCC`/`MEL` 附报 Layer 2 精细身份敏感性。

---

## 1. 细胞群定义（严守双口径命名：标记定义 ≠ 单细胞精细簇）

### 1.1 主定义（三套大谱系严格互斥，消除 `T_NK` 池重叠）
- **`CD4_CXCL13`（Tph 替代定义）**：`broad_label == "CD4T"` 且 `CXCL13 >= 1`（原始计数）。所在置换池 `pool_CD4 = (broad_label == "CD4T")`。
- **`Mye_CXCL9`（纯 `CXCL9⁺` 髓系替代定义）**：`broad_label in ("Mono_Mac", "DC", "Myeloid")` 且 `CXCL9 >= 1`。所在置换池 `pool_Mye = broad_label in ("Mono_Mac", "DC", "Myeloid")`。
- **`CD8_Tex`（耗竭 CD8 替代定义）**：`broad_label == "CD8T"` 且 `LAG3, PDCD1, HAVCR2, TIGIT, ENTPD1, TOX` 6 个基因中至少 **2 个**计数 `>= 1`（即已标注的 `mk_CD8_Tex_mk_pos == 1` 限定在 `broad_label == "CD8T"`）。所在置换池 `pool_CD8 = (broad_label == "CD8T")`。

### 1.2 生物学特异性对照与谱系阴性对照
- **`CD4_FOXP3_no13`（Treg 对照，回应 P5-2）**：`broad_label == "CD4T"` 且 `FOXP3 >= 1` 且 `CXCL13 == 0`。
- **`Mye_TypeI_ISG`（I 型 IFN 髓系对照，回应 P5-1）**：`broad_label in ("Mono_Mac", "DC", "Myeloid")` 且 `IFIT1, IFIT2, IFIT3, MX1, RSAD2, OAS1` 至少 **2 个** `>= 1`。
- **`Mye_LAMP3`（mregDC 伙伴对照，衔接 H2）**：`broad_label in ("Mono_Mac", "DC", "Myeloid")` 且 `LAMP3 >= 1`。
- **谱系阴性对照**：`fine_label_gated == "B_naive"` 与 `fine_label_gated == "Str_Pericyte"`（检验 `CD4_CXCL13`、`CD8_Tex` 对无关谱系的邻近，置换池为 `target | pool_B` 并去除 `A`）。

### 1.3 预设敏感性定义（全部运行并报告，不择优替换主判定）
1. **`Mye_CXCL9_or_10`**：`pool_Mye` 内 `CXCL9 >= 1 or CXCL10 >= 1`（兼容现有 `mk_Mye_CXCL9_10_pos`）。
2. **`MonoMac_CXCL9`**：`broad_label in ("Mono_Mac", "Myeloid")` 且 `CXCL9 >= 1`（剔除 DC，检验单核/巨噬支）。
3. **`L2_fine`（仅 `RCC_Xenium5K` 与 `MEL_Xenium5K`）**：Layer 2 S0 过关身份 `fine_label_gated == "CD4T_CXCL13"` 与 `fine_label_gated == "CD8T_Tex"`。
4. **`TNK_incl`**：沿用 `atlas31_v14_spatial_20261223` 原池口径 `CD4T|T_NK` 与 `CD8T|T_NK`（扩大 TNBC `CD8_Tex` 至 33 患者），同时在置换中严格执行 `pool_mask & ~a_mask`。
5. **对称反向边**：`E1_rev`（`CD8_Tex -> CD4_CXCL13`）、`E2_rev`（`Mye_CXCL9 -> CD8_Tex`）、`E3_rev`（`Mye_CXCL9 -> CD4_CXCL13`）及 `T3_Triad_CD8_anchor`（以 `CD8_Tex` 为锚点同时邻近 `CD4_CXCL13` 与 `Mye_CXCL9`）。
6. **`RCC_DI10_postICB`**：单独描述 `RCC` 唯一治疗后患者 `DI10` 的效应量，不入主分析。

---

## 2. 检验家族与固定空间尺度

### 2.1 主检验家族（每面板 4 项主检验）
1. **`E1_CD4_CXCL13__CD8_Tex`**：`CD4_CXCL13` 细胞在半径/环带内至少邻近 1 个 `CD8_Tex` 的比例。
2. **`E2_CD8_Tex__Mye_CXCL9`**：`CD8_Tex` 细胞至少邻近 1 个 `Mye_CXCL9` 的比例。
3. **`E3_CD4_CXCL13__Mye_CXCL9`**：`CD4_CXCL13` 细胞至少邻近 1 个 `Mye_CXCL9` 的比例。
4. **`T3_Triad_CD4_anchor`（三元共现）**：`CD4_CXCL13` 细胞在同尺度内**同时**至少邻近 1 个 `Mye_CXCL9` **且**至少邻近 1 个 `CD8_Tex` 的比例。

### 2.2 固定多尺度半径（禁止扫半径挑最优）
- **`30 µm`（主尺度，0–30 µm）**：用于主判定。
- **`15 µm`（紧邻接触，0–15 µm）**：紧密接触敏感性。
- **`15–50 µm` 环带（去分割溢出环，严格 `15 < d <= 50 µm`）**：扣除 `< 15 µm` 潜在细胞分割/转录本溢出，作为生态位升级必需门槛之一。
- **`50 µm`（局部扩展，0–50 µm）**：衰减曲线参考。
- **`200 µm` 网格区域分解（`grid200`）**：将切片划分为 `200 µm × 200 µm` 网格（格内总细胞 `>= 20` 且两端大谱系各 `>= 5` 细胞，切片至少 `>= 5` 个合格网格），计算格内两端阳性率 Spearman 相关及**控制格内 I 型 ISG 阳性率（`Mye_TypeI_ISG` 占 `Myeloid` 比例）与总免疫密度后的偏 Spearman 相关**，用 WS2 R1 格配对置换（`1,000` 次）检验。

---

## 3. 零分布与对照设计（严格落实 G-10、G-40、G-43 与 WS2 R3）

### 3.1 两套零分布（区分「全切片共聚」与「超越 200 µm 区域/ISG 场的局部接触」）
- **零分布 1（`null_section`，全切片大谱系内置换）**：在同一切片、同一 B 端大谱系池（严格剔除 A 群自身 `pool_mask & ~a_mask`，消除 WS2 R3 自配对偏倚）内随机置换 B 的标志阳性标签 `NPERM = 1,000` 次。三元检验 `T3` 同时在 `pool_Mye` 与 `pool_CD8` 内各自独立置换 `Mye_CXCL9` 与 `CD8_Tex` 标签。
- **零分布 2（`null_tile200`，200 µm 网格条件化谱系内置换）**：将上述置换**严格限制在每个 `200 µm × 200 µm` 空间网格内部**——保持每个 200 µm 微区内大谱系细胞位置、局部免疫密度以及该微区内 B⁺ 的真实阳性总数完全不变，仅打乱格内哪个 B 谱系细胞为阳性（`NPERM = 1,000` 次）。若富集仅源于 200 µm 尺度的区域性免疫浸润或弥散 IFN/ISG 场，该零分布下 `log2_enrich` 将回落至 0 且检验不显著；只有存在 `< 30 µm` 尺度的局部接触富集才能在 `null_tile200` 下存留。
- **效应量**：`log2_enrich = log2(obs / null_mean)`（`obs > 0` 且 `null_mean > 0`；否则记 `NA`）。

### 3.2 G-43 匹配随机标志对照（所有尺度、两套零分布全部计算）
- 复用 `atlas31_v14_spatial_20261223/{PANEL}/annot/control_positivity.npz` 中的 400 个随机面板基因（剔除全部目标基因、ISG、Treg、LAMP3 与 `STAT1`）。
- 对每条配对检验 `(A -> B in pool_B)`，在 `pool_B` 内选取与 B 阳性率最接近的 **30 个随机基因**，以相同代码、相同尺度、相同两套零分布各跑 `NPERM_CTRL = 200` 次置换。
- 对三元检验 `T3`，分别在 `pool_Mye` 选 30 个匹配 `Mye_CXCL9` 的随机基因、在 `pool_CD8` 选 30 个匹配 `CD8_Tex` 的随机基因，一一配对构成 30 组随机双伙伴，在全部尺度与两套零分布上各跑 `200` 次置换。
- **双层级报告（G-43 / P3.5 修正 9）**：
  - 主基线：**基因级 95 分位（`control_q95_gene`）**——先对每个对照基因取各独立单元中位数，再在 30 个基因中位数上取 95 分位；
  - 严格附报：**（基因 × 单元）级 95 分位（`control_q95_gu`）**。

### 3.3 单元聚合与多重校正（G-40）
- 单切片准入门槛：A 群 `>= 30` 细胞、B 群 `>= 30` 细胞且 `len(pool_B) > n_B`（三元检验要求 `n_A >= 30`、`n_B1 >= 30`、`n_B2 >= 30`）。
- 统计单元为**患者**（`RCC` 9 例、`TNBC` 44 例）或**区域**（`MEL` 15 个区域，显式标注非患者级）。同一患者多切片（如 `RCC`）先对观测值与每次置换 `i = 1..1000` 分别取患者内中位数，再跨患者取中位数得到合并观测值 `pooled_obs` 与合并零分布 `pooled_null`。
- **多重校正（G-40）**：由于 `RCC`（7–9 患者）与 `TNBC`（24–44 患者）样本量悬殊，**主口径采用单面板内 4 项主检验的 `maxT_p_panel`**（防止小样本面板零分布抬高大样本面板阈值），同时附报跨 3 面板 × 4 主检验（12 项）的 `maxT_p_global`。置换 p 触底统一报 `p < 1/1001`（G-19）。

---

## 4. 事前冻结的判定规则（运行后逐条回对原文）

### 4.1 单面板通过条件（4 项全满足）
在主尺度 **`30 µm`**（以及升级检查所需的 `15–50 µm` 环带）上，某项检验在一个面板通过当且仅当同时满足：
1. 可评估独立单元数 `units >= 3`；
2. 单元中位富集 `median_log2_enrich > 0` 且正向单元比例 `frac_units_positive >= 0.60`；
3. `maxT_p_panel < 0.05`；
4. `median_log2_enrich > control_q95_gene`（同尺度、同零分布的 G-43 基因级 95 分位）。

### 4.2 生态位升级四级判定（仅限单一平台 Xenium Prime 5K）
对主家族每条边（`E1`、`E2`、`E3`）及三元共现（`T3_Triad_CD4_anchor`）分别定级：
- **Level A（单平台局部接触生态位候选）**：
  1. 在 `null_section`（`30 µm`）下有 **≥ 2 / 3 个面板**通过 4 项判据；
  2. **且**在 `null_tile200`（`30 µm`，扣除 200 µm 区域与弥散 ISG 场后）仍有 **≥ 2 / 3 个面板**通过 4 项判据；
  3. **且**在 `15–50 µm` 去分割溢出环带（`null_section`）有 **≥ 2 / 3 个面板**通过 4 项判据。
  *边界声明*：即使达到 Level A，因三套队列同属 Xenium Prime 5K 单一平台，结论上限为「**单平台多癌种局部接触生态位支持**」，需在第二平台（如 CosMx / 多重蛋白成像）复现后方可称跨平台确证生态位。
- **Level B（区域共定位微区 / 非局部接触）**：在 `null_section`（`30 µm`）有 **≥ 2 / 3 个面板**通过，但在 `null_tile200` 下不足 2 个面板通过（或在 `15–50 µm` 环带崩塌），说明富集由 ~200 µm 区域共浸润/共享微环境场驱动，不足以定义为 `< 30 µm` 直接接触生态位。
- **Level C（单癌种/部分支持）**：仅在 1 / 3 个面板通过 `null_section`（`30 µm`）。
- **Level D（未获支持）**：0 / 3 个面板通过（或未超过 G-43 匹配随机标志基线）。

---

## 5. 运行前合成校准要求（必须全部通过后方可跑真实数据）

执行 `scripts/ici_triad_spatial_v1/test_triad_spatial_prox.py` 必须 100% 通过：
1. 纯随机零模型组织：配对与三元检验均不出现系统性假阳性（富集近似 0）。
2. 植入 30 µm 局部三联体接触：`E1`/`E2`/`E3`/`T3` 在 `null_section`、`null_tile200` 与 `15–50 µm` 环带均被检出。
3. **关键反例（P5-1 证伪场景）**：仅植入 200 µm 区域共聚场（格内均匀随机分布）→ `null_section` 显著为正，而 **`null_tile200` 富集归零且不显著**。
4. 自配对偏倚回归测试（WS2 R3）：同一池内互斥子集在零模型下无负偏倚。
5. `15–50 µm` 环带几何测试：严格排除 `<= 15 µm` 邻居、正确计入 `15 < d <= 50 µm` 邻居。
6. G-43 聚合层级测试：`control_q95_gene` 与 `control_q95_gu` 计算与单调关系正确。
