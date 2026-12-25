# T3 空间数据分层注释落地计划（从 S0 关口到多队列实战，2026-12-16）

状态：**运行前计划（待审核）**。本计划把 S0 九面板可测性关口、TNBC 5K 试点（S2 v1/v2）、泛癌 11 队列 Xenium 模块 v1（WEHI）与层 A Visium 冻结方案打通为一套统一的**三层空间注释架构**，确保不同深度、不同面板、不同平台上的细胞身份与成像状态严格分层、口径一致。

前置依据：
- S0 九面板可测性关口：[20261208_spatial_reference_annotation_S0_v1.md](../runs/20261208_spatial_reference_annotation_S0_v1.md) 及 `inventories/analysis/2026-12-08/spatial_reference_annotation_S0_v1/gate/`
- 层 B 试点（TNBC Xenium 5K）：[20261209_spatial_tierB_TNBC_pilot_v1.md](../runs/20261209_spatial_tierB_TNBC_pilot_v1.md)
- 泛癌 Xenium 11 队列大类模块：[20261211_xenium_pancancer_modules_v1.md](../runs/20261211_xenium_pancancer_modules_v1.md)、[xenium-pancancer-modules-plan-v1-20261211.md](../methods/xenium-pancancer-modules-plan-v1-20261211.md)
- 层 A Visium 冻结方案：[spatial-tierA-visium-coarse-niche-plan-v1-20261209.md](../methods/spatial-tierA-visium-coarse-niche-plan-v1-20261209.md)
- 上级框架与论文命名口径：[T3_SPATIAL_DISCOVERY_PLAN_v2_20261209.md](T3_SPATIAL_DISCOVERY_PLAN_v2_20261209.md)

---

## 一、核心原则：为什么必须“三层分层注释 + 双口径命名”

TNBC Xenium 5K 试点（S2 v1/v2）与 S0 关口共同暴露出三个不能忽视的事实：
1. **深度决定可测细度**：同样是 Xenium 5K（3,775 个参考共有基因），RCC 中位转录本 584、MEL 326、TNBC 仅 131；`CD8T_Tex` 在 RCC（召回 0.695 / 精确 0.645）和 MEL（0.717 / 0.623）均过 S0 关口，但在 TNBC 不过关口（0.70 / 0.59）。
2. **参考裁剪不当会制造跨器官假阳性**：TNBC 试点参考未按癌种剔除 `Melanocytic_nonmalignant`，导致 29,401 个乳腺细胞被错判为非恶性黑色素细胞；且低深度下恶性与非恶性上皮混淆（占比与深度秩相关 −0.56）。
3. **过关口不等于逐细胞高把握**：TNBC 试点中仅 48% 细胞的最大类别概率 ≥ 0.50，多数细标签概率中位数在 0.2–0.4。

因此，后续所有单细胞级空间注释统一执行**三层分层输出**，并在文档与图表中严格区分两个测量层次（与六图版预印本命名口径一致）：

| 层次 | 产出字段 | 适用条件 | 命名口径与用途 |
|---|---|---|---|
| **Layer 1：稳健大类层** | `broad_label`, `broad_prob` | 全部 11 个 Xenium 发现队列 + 重现队列（≥40 tx，小面板 ≥20 tx） | 14 大类（实质类统一并入 `Parenchyma` 用于空间结构发现）；所有跨癌种/跨面板比较的共同底座 |
| **Layer 2：S0 关口细身份层（Reference-assigned identity）** | `fine_label`, `fine_prob`, `fine_usable`, `fine_highconf` | **仅限该面板 S0 关口判定 `status == usable` 的细标签**；且下游细分验证同时报全量与 `fine_prob >= 0.50` 高置信子集 | 命名用图谱身份（如 `CD8T_Tex`, `CD4T_CXCL13`, `CD4T_Treg`, `Mye_cDC1`, `Mye_mregDC`, `EC_tip`, `EC_venous`, `Str_Pericyte`）。**不过关口的细标签一律不输出伪硬标签，自动回退父大类** |
| **Layer 3：成像 Marker 阳性 + 连续程序层（Marker-defined / Program-scored）** | `mk_*_pos`（二值/计数门槛）与 `prog_*`（细胞内/邻域连续程序分） | **全部 11 个 Xenium 5K 队列统一计算**（无论该队列的 `CD8T_Tex` 等是否过 S0 关口） | 明确加注 `(marker-defined)` 或 `(program)`（如 `CXCL13⁺ CD4⁺ (marker-defined)`、`LAG3/PDCD1/HAVCR2⁺ CD8⁺`、`CXCL9/10⁺ Myeloid`、`Malignant Hypoxia score`），解决低深度/窄面板上离散细身份缺失问题，与 ICI 图谱 v2 连续评分体系对称 |

---

## 二、工作流 1（最优先）：高深度 Xenium 5K 队列精细注释落地（RCC & MEL）

RCC 与 MEL 是现有 9 个面板中信息量最高、过关节点最多的两套数据，且恰好分别承担主线中**血管距离梯度阳性验证（MEL）**与**VHL/HIF 生物学对照（RCC）**，同时两者 `CD8T_Tex`、`CD4T_CXCL13`、`CD4T_Treg`、`Mye_mregDC`、`EC_tip`、`EC_venous`、`Str_Pericyte` **全部通过 S0 关口**。

### 2.1 目标队列与 S0 实测基线

| 队列 | 细胞数 | 转录本中位数（P25–P75） | 单位数 | S0 可用标签数 | 核心锚点 S0 表现（召回 / 精确） |
|---|---:|---:|---|---:|---|
| **RCC Xenium 5K** (`S-BIAD4387`) | 3,032,235 | 584（213–1,257） | 10 患者（42 切片；按方案排除 ICB 后 DI10 作主分析，DI10 单独留作治疗后旁证） | **37 / 38**（仅 `T_NK_other` 不可测） | `CD8T_Tex` 0.695/0.645；`CD4T_CXCL13` 0.821/0.812；`CD4T_Treg` 0.888/0.849；`Mye_mregDC` 0.943/0.911；`EC_tip` 0.742/0.714；`Str_Pericyte` 0.849/0.810 |
| **MEL Xenium 5K** (`GSE316387`) | 1,118,184 | 326（149–607） | 15 个组织区域（待回查 GEO/原文补患者键；未确认前按区域统计并明示） | **34 / 37**（`CD4T_Tm`、`Melanocytic_nonmalignant`、`T_NK_other` 不可测） | `CD8T_Tex` 0.717/0.623；`CD4T_CXCL13` 0.822/0.785；`CD4T_Treg` 0.895/0.827；`Malignant` 0.828/0.763；`EC_tip` 0.725/0.699；`Str_Pericyte` 0.842/0.804 |

### 2.2 相对 TNBC 试点（`10_annotate.py`）的五项必改项

将 `spatial_tierB_TNBC_pilot_20261209/10_annotate.py` 泛化为通用脚本 `10_annotate_layered.py`（支持 `--panel`, `--cancer`, `--drop-ref-labels`, `--marker-spec`）：
1. **按癌种裁剪无关实质参考类**（已核实 `S0/reference/ref_obs.tsv.gz` 实值）：
   - `RCC_Xenium5K`：参考恶性精确匹配 `Renal cell carcinoma`（6,000 细胞），**剔除 `Melanocytic_nonmalignant`**；
   - `MEL_Xenium5K`：参考恶性精确匹配 `Cutaneous melanoma`（4,500 细胞），**剔除 S0 不可测的 `Melanocytic_nonmalignant`**，保留 `Epithelial_nonmalignant`（表皮对照）。
2. **同时输出大类概率与细标签概率**：细标签预测概率按父大类求和得到 `broad_prob` 与 `broad_label`（与 S2 v2 及 WEHI 11 队列大类口径自动一致）；同时写出 `fine_prob >= 0.50` 与 `margin = p1 - p2 >= 0.15` 两项质量标志，不再只看裸 argmax。
3. **同步计算 Layer 3（Marker 阳性 + 连续程序分，全部已在真实 Xenium 5K 5,001 基因表上逐一核实 0 缺失）**：在逐块扫描空间计数矩阵时一次性写出 6 项二值 marker 阳性标志与 16 项连续程序分（零额外 I/O）：
   - 免疫区域线：`CD4_CXCL13_pos`、`CD4_FOXP3_pos`、`CD8_Tex_mk_pos`（`LAG3/PDCD1/HAVCR2/TIGIT/ENTPD1/TOX` ≥2 阳性）、`Mye_CXCL9_10_pos`、`DC_LAMP3_pos`，及连续程序 `CD8_Tex`、`CD4_Tph`、`CD4_Treg`、`Mye_CXCL9_IFN`、`Mye_TAM_TREM2`（注：`SPP1/GPNMB/APOE/C1QA-C` 均不在 Xenium 5K 面板中，已改为面板完备的 `TREM2/LGMN/MARCO/CSF1R/CD68` 与 `FOLR2/MRC1/CD163`）、`DC_mregDC`；
   - 血管与恶性线：`EC_tip_mk_pos`（`ESM1/ANGPT2/PGF`）、`EC_tip`（7 基因）、`EC_venous`（`SELP/SELE/VCAM1`，注 `ACKR1` 不在 5K 面板）、`Pericyte`（`RGS5/PDGFRB/MCAM/NOTCH3/KCNJ8/ABCC9`，注 `RGS5` 在 5K 面板而 `ACTA2/MYH11` 不在）、`CAF_myCAF`/`CAF_iCAF`，以及 `Mal_Hypoxia`（9 基因）、`Mal_IFN`、`Mal_pEMT`、`Mal_Cycle`。
4. **独立关口 A 验证**：
   - `MEL_Xenium5K`：直接与已下载校验完成的作者 `.rds` 细胞类型核对大类与细类一致率；
   - `RCC_Xenium5K`：若对象无作者标签，执行六组谱系标志基因内部一致性关口（要求 6/6 谱系标志在自身类均值最高）+ 概率分布与深度相关性审计（`|rho(niche, depth)| <= 0.35`）。
5. **直接衔接下游两项空间验证**：
   - **免疫区域验证**：在 RCC 与 MEL 上检验 `CD8T_Tex`、`CD4T_CXCL13`、`CD4T_Treg`、`Mye_CXCL9_10_pos` 与 `Mye_mregDC` 的多尺度共定位（30 µm 邻域 / 15–50 µm 排除外溢环 / 200 µm 匹配网格，严格对照结直肠癌 11 例的“趋化因子富集区”尺度定位）；
   - **血管梯度验证**：用细分后的 `EC_tip` / `EC_venous` / `EC_arterial` / `Str_Pericyte` 检验恶性缺氧距离梯度（验证 MEL 呈正梯度、RCC 保留内皮–壁细胞局部共变但缺氧梯度平坦的对照模式）。

---

## 三、工作流 2：补齐泛癌 11 个 Xenium 队列的细状态层（WEHI 侧）

[20261211_xenium_pancancer_modules_v1.md](../runs/20261211_xenium_pancancer_modules_v1.md) 已在 WEHI 上完成 11 个 Xenium 5K 发现队列（含 NSCLC、PDAC×2、Melanoma、Bladder、HCC、SCLC、LCNEC、TNBC、Breast、RCC）的 **Layer 1 大类注释与 10 个泛癌粗模块发现**，但明确记录“细状态未做”。

### 3.1 分层落地步骤（不重做已有大类，增量叠层）

1. **步骤 X-S0（补跑剩余 8 个发现队列的面板×深度可测性关口）**：
   - 复用 S0 关口逻辑（`02_gate.py`），对除 TNBC / RCC / MEL 外的其余 8 个发现队列（GSE311609 NSCLC、GSE313662 & GSE343070 PDAC、GSE326226 Bladder、GSE332850 HCC、GSE343063 SCLC、GSE347080 LCNEC、GSE350571 Breast）按各队列真实深度分布与共有基因表跑 5 折按来源分组关口，生成 `11_cohorts × 41_R4_nodes` 可测性总表。
   - **硬规则**：SCLC/LCNEC 缺同癌种恶性参考，恶性/非恶性上皮一律留在 `Parenchyma` 不拆；其余 TME 细标签严格按每队列实测关口决定是否启用 Layer 2。
2. **步骤 X-Fine（Layer 2 + Layer 3 同步叠层）**：
   - **Layer 2（有条件细身份）**：在每个队列已有的大类框内（或以同队列深度稀释后的参考全类预测并与 Layer 1 大类一致性核对），只保留该队列过关口的细身份；不过关口的全部回退为 `<Broad>_other` 并保留 `fine_prob`。
   - **Layer 3（全 11 队列统一成像 marker / 连续程序层）**：在全部 11 个队列上用**完全同一套基因定义**计算：
     - T 细胞侧：`CD8_Tex` 连续分、`CD4_CXCL13⁺` 比例与邻域密度、`CD4_FOXP3⁺` 比例与邻域密度；
     - 髓系侧：`Mye_CXCL9/10⁺`、`Mye_SPP1⁺`、`Mye_C1Q/FOLR2⁺`、`DC_LAMP3⁺`；
     - 基质/血管侧：`myCAF(POSTN/COL11A1/LRRC15)`、`iCAF(CXCL12/CFD/C3)`、`Pericyte/SMC`、`EC_tip(ESM1/ANGPT2/PGF)`、`EC_venous(ACKR1)`；
     - 恶性侧：缺氧、增殖、IFN/MHC-II、pEMT。
3. **步骤 X-Module-Fine（把细状态映射回已冻结的 10 个泛癌粗模块）**：
   - 不重新推翻 10 个粗模块，而是在既有 10 个模块（尤其是最稳的**淋巴模块**与**血管模块**）内部与周边（15–50 µm 环 vs 200 µm 匹配网格），比较 Layer 2 高置信细身份与 Layer 3 连续程序的富集度（患者/单位层面置换 p + 跨癌种同向比例），回答“跨 7 个癌种复现的淋巴模块内部是否一致富集 `Tex + CXCL13⁺ CD4 + CXCL9/10⁺ 髓系 + mregDC`”。

---

## 四、工作流 3：层 A（45 个 Visium 队列，约 767 样本）新服务器接续清单

层 A 的方法和节点已经冻结在 [spatial-tierA-visium-coarse-niche-plan-v1-20261209.md](../methods/spatial-tierA-visium-coarse-niche-plan-v1-20261209.md)（13+1 大类节点），当前唯一阻塞是数据下载转移到新服务器。新服务器路径和访问就绪后，按以下无歧义顺序直接续跑：

1. **A0 落盘与核验**：复用 `inventories/analysis/2026-12-09/visium_supplement_candidates_v1/download_v1/` 完成 45 个系列（32.8 GB）下载与字节/压缩包完整性核验，与现有 144 张切片合并建立统一 Visium 样本清单（排除旧版 ST 进发现层）。
2. **A1 质控过滤**：严格执行冻结门槛（组织内点数 ≥ 500、每点基因数中位数 ≥ 500、有效空间坐标），确认达到“≥ 150 样本、≥ 6 个合格癌种（每癌种 ≥ 8 样本且 ≥ 2 来源或 ≥ 6 患者）”出口条件。
3. **A2 13+1 大类伪点模拟关口**：按癌种构建参考（通用非恶性大类 + 同癌种恶性），按来源留出 20% 细胞合成 5–15 细胞/点伪点，验证 Pearson r ≥ 0.70 且零丰度点中位数 ≤ 0.03；若恶性与非恶性上皮任一不过关则合并为 `Epithelial_or_malignant`；中性粒细胞仅在过关后保留。
4. **A3 批量去卷积注释**：主方法用 **RCTD（full 模式，CPU 并行）** 覆盖全量 Visium；每癌种随机抽 3 个样本用 **cell2location** 做点级丰度相关性交叉验证。
5. **A4–A8 空间 niche 与第二轮细状态**：先按 A5–A7 完成跨癌种大类 niche 发现与 CM 共定位；**第二轮（A8）** 在已定 niche 内叠加“点级无重叠连续程序评分”（如 `CXCL9_IFN_mac`、`Tex`、`Tph`、`Hypoxia`、`EC_tip`），并与工作流 1–2 的 Xenium 5K 细状态层做跨模态一致性对照。

---

## 五、推进排期与依赖总览

| 优先级 | 工作流 | 运行环境 | 前置依赖 | 预期直接产出 |
|---|---|---|---|---|
| **P0（可立即开发并上机）** | **RCC & MEL Xenium 5K 分层注释**（`10_annotate_layered.py`） | 现有科研服务器（`scanpy` CPU） | 已有 S0 参考与 RCC/MEL 关口表，**零外部阻塞** | RCC（303 万细胞）& MEL（112 万细胞）三层注释表 + 关口 A 核对 + 免疫区域/血管梯度复核 |
| **P1（与 ICI 髓系并行规划）** | **泛癌 11 个 Xenium 队列细状态叠层**（X-S0 + X-Fine） | WEHI Slurm（`scanpy` CPU） | 复用 WEHI 上已有 11 队列对象与 S0 参考 | 11 队列 × 41 节点可测性矩阵 + 全 11 队列统一 Layer 3 marker/程序层 + 10 个粗模块的细状态画像 |
| **P2（新服务器就绪即启动）** | **层 A 45 个 Visium 队列 13 大类去卷积注释** | 新服务器（R/RCTD + 抽样 GPU cell2location） | 等待新服务器访问与 32.8 GB 下载落盘 | 泛癌 ≥250 样本 Visium 13 大类比例矩阵与跨癌种大类 niche 目录 |
