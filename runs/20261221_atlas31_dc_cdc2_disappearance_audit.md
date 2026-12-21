# atlas31 v1.2 DC 经典 cDC2 标签消失专项审计（2026-12-21）

> **身份：专项审计与验收依据（不修改冻结主表）。**
> 事件与取证时间：2026-12-21 09:57–10:15 UTC（17:57–18:15 UTC+8）。
> 起因：L3 重算（`atlas31_l3_identity_v12`）中 DC 整体 ARI = 0.761，但原 v1.1 的 2,673 个 `cDC2_CD1C` 细胞中有 **93.8%（2,507 / 2,673）** 流向未通过迁移门槛的 `DC_review_c0`（946，暂拟名 `DC_HSP_BAG3`）和 `DC_review_c3`（1,561，暂拟名 `DC_MonoLike_FCN1`），导致 v1.2 标签表中 `cDC2_CD1C` 名称消失。

---

## 1. 运行环境、输入与输出

- **运行环境**：与 v1.2 相同的图聚类 Python 环境（`integration_env_py_v2/run graph`；线程限制 `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=4`）。
- **输入（只读）**：
  - 1,139 个单元原始 UMI 稀疏矩阵，经 HGNC 身份层 `${PANCANCER_ROOT}/atlas31_identity_20261220/v1` 投影并保留逐单元测量掩码（未测记为 `NaN` 而非 `0`）。
  - L3 v1.1 与旧主表：`${PANCANCER_ROOT}/atlas31_l3_mainstream_20261220/`、`${PANCANCER_ROOT}/atlas31_l3_v1_1_20261220/`。
  - L3 v1.2 重算：`${PANCANCER_ROOT}/atlas31_l3_identity_v12/`（`DC` n = 53,800；`MonoMac` n = 434,655；合计 **488,455** 髓系细胞）。
  - 癌种/患者元数据：`${PANCANCER_ROOT}/atlas31_l2_fine_20261219/tissue_join_private.tsv.gz`。
- **服务器输出目录（新建，不触碰已有 run 目录）**：`${RUN_ROOT}` = `${PANCANCER_ROOT}/atlas31_dc_cdc2_audit_20261221/`（总占用约 23 MB，含 93 基因精简稀疏计数矩阵及全部四层汇总表）。
- **本仓库汇总表**：[inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/)。
- **鉴别面板（93 个唯一规范 HGNC 基因，全部解析为 `approved`）**：
  - 经典 cDC2：`CD1C, FCER1A, CLEC10A, CD1E, FCGR2B`（扩展：`CD1B, CD1D, ENHO, PKIB, FLT3, ZBTB46, IRF4, SPIB`）
  - CD5⁺ cDC2：`CD5, BTLA, CD1C, FCER1A`
  - DC3-like：`CD1C, CD163, CD14, FCGR2A, CD36`
  - 经典单核细胞：`FCN1, VCAN, S100A8, S100A9, S100A12, C5AR1, FCAR`
  - 巨噬细胞：`C1QA, C1QB, C1QC, APOE, MERTK`（扩展：`MAFB, TREM2, STAB1, MRC1`）
  - 成熟迁移型 DC：`LAMP3, CCR7, FSCN1, CCL19, CCL22`
  - 应激状态：`HSPA1A, HSPA1B, DNAJB1, BAG3, HSPH1`
  - cDC1 对照：`CLEC9A, XCR1, CADM1`

---

## 2. 核心结论（先给答案，区分事实与解释）

### 已观察事实（一句话版）
**经典 cDC2 细胞从未从 DC 谱系中消失或错误流入 MonoMac**：在全髓系 488,455 个细胞中，**91.6%（5,212 / 5,690）** 的严格纯净经典 cDC2 细胞（`≥3/5` 核心基因阳性且 `CD1C+` 且 `C5AR1/FCAR/FCN1/C1QA/C1QC` 全阴性）和 **87.7%（12,899 / 14,713）** 的 cDC2 评分占优细胞依然在 `DC` 父群内。

真正导致 `cDC2_CD1C` 标签消失的，是**三个叠加机制**：
1. **v1.1 命名本身把 ~2.4 万个 cDC2 谱系细胞按状态/次级程序拆散了**：在 v1.1 与 v1.2 中，`DC` 内的 `c0 (DC_HSP_BAG3)`、`c1 (DC_MonoLike_EREG)`、`c2 (DC_MacLike_C1QC)`、`c3 (DC_MonoLike_FCN1)`、`c5 (DC_ISG_CXCL10)`、`c6 (DC_LC_CD207)` **全都是高表达经典 cDC2 核心程序（`CD1C` 62–78%、`FCER1A` 62–92%、`CLEC10A` 66–81%、`FCAR` <0.5%）的 cDC2 谱系细胞**。原 v1.1 的 `cDC2_CD1C`（2,673 个细胞，中位 UMI 仅 3,990）并非“唯一的 cDC2”，而是其中**低 UMI、低激活的静息残余簇**（仅占 DC 内严格纯净 cDC2 的 13.4%，反而是 `v1.1 DC_MonoLike_EREG` 占了 41.7%）。
2. **H1 证实（状态基因泄露 + 应激拆分）**：`extract3.py` 的正则 `HSP[AB]` 只排除了 `HSPA*/HSPB*`，**漏掉了 41 个 HSP/伴侣/IEG 基因**（含 `DNAJB1` #153、`HSPH1` #171、`ZFAND2A` #195、`BAG3` #230、`DNAJA4` #275、`SERPINH1` #339、`HSPD1` #347、`HSP90AA1` #392）和 **74 个细胞周期基因**（共 **115 个状态基因**留在 `DC/hvg3000.npy` 中），驱动 `v1.2 Harmony` 维度 8（与 `Stress_HSP` 相关 `r = +0.466`），在 `res=0.8` 切出了 `v1.2 c0 (DC_HSP_BAG3)`，吸走原 `cDC2_CD1C` 中 UMI 更低、应激/成熟倾向略高的 946 个细胞（中位 UMI 2,534）。
3. **H2 强证实（经典 cDC2 与 CD88⁻CD89⁻ DC3-like 合并进 `c3`，叠加迁移阈值）**：原 `cDC2_CD1C` 中 UMI 更高的 1,561 个经典 cDC2 细胞（中位 UMI 5,315，`CD1C` 77.3%、`FCER1A` 75.3%、`CLEC10A` 75.7%、`C5AR1` 1.35%、`FCAR` 0.00%、`v2e DC.cDC2` 93.3%）与 1,522 个高表达 `CD1C/FCER1A/CLEC10A` 同时共表达 `CD14/CD163/FCN1/VCAN/S100A8/9` 的 **DC3-like** 细胞在 `v1.2 res=0.8` 合并为 `c3`，导致原 `cDC2_CD1C` 占比降至 `40.9% < 50%` 触发 `DC_review_c3`。随后 `name.py` 按 one-vs-rest 差异基因把 `c3` 暂命名为 `DC_MonoLike_FCN1`，掩盖了其 78–81% 的经典 cDC2 共表达和极低的 `C5AR1`（8.2%）/`FCAR`（0.42%）水平。

### 五种假设（H1–H5）逐项裁定

| 假设 | 裁定 | 核心定量证据 |
|---|---|---|
| **H1**：cDC2 被应激状态拆散 | **证实（主要原因之一）** | 41 个非 `HSPA/B` 应激基因（`DNAJB1/BAG3/HSPH1/SERPINH1/ZFAND2A/DNAJA4` 等）留在 `DC/hvg3000.npy`，驱动 `c0 (DC_HSP_BAG3)`；`c0` 保留完整 cDC2 核心程序（`cDC2_ge2` 79.2%，`CD1C` 63.2%，`FCER1A` 61.6%，`CLEC10A` 66.0%，`FCAR` 0.11%）。但 `old cDC2 -> c0 (946)` 与 `-> c3 (1,561)` 并非纯粹 HSP 差异，还叠加 2 倍 UMI 差距（2,534 vs 5,315）与 mregDC/C1QC 轻微偏移。去除 115 个状态基因重聚类全 DC 后，独立 HSP 簇消失，静息经典 cDC2 簇（`D_c3`，n=2,439，`eff_sources=29.2`）重新凝聚。 |
| **H2**：cDC2 与 DC3 混合 | **强证实（最直接原因）** | `v1.2 c3`（3,814）由两股稳定成分混合：① `old cDC2 -> c3`（1,561，经典 cDC2：`CD1C` 77.3%、`FCER1A` 75.3%、`C5AR1` 1.35%、`FCAR` 0.00%、`CD163` 11.3%）；② `old EREG -> c3`（1,522，DC3-like：`CD1C` 82.0%、`FCER1A` 85.1%、`CLEC10A` 88.7%、`CD163` 45.2%、`CD14` 47.8%、`FCN1` 72.1%、`S100A9` 72.1%、`FCAR` 1.05%）。在 `c0+c3` 局部去状态基因重聚类（Setting B/C）及现有 `v1.2 res=1.2` 中，两者均跨来源稳定分离（`res=1.2` 中 2,391/2,673 = **89.5%** 原 cDC2 重聚为单一簇 `c9`，占比 63.9%）。 |
| **H3**：经典单核细胞混入 DC | **证伪（非 `c3` 主因）** | 在 `c3` 内部，`FCN1/VCAN/CD14/CD163` 与 `CD1C/FCER1A/CLEC10A` **并非互斥，而是正共表达**（`OR(FCER1A, FCN1)=2.27`、`OR(CLEC10A, FCN1)=2.47`、`OR(CLEC10A, CD14)=2.26`、`OR(FCER1A, CD163)=1.95`）。关键单核门控 `C5AR1`（8.2%）和 `FCAR`（0.42%）在 `c3` 极低，与真经典单核 `Mono_CD14_FCN1`（`C5AR1` 62.0%、`FCAR` 12.7%、`CD1C` 4.9%、`FCER1A` 1.9%）截然不同。`c3` 的 `FCN1+` 部分主要是 CD88⁻CD89⁻ **DC3-like** 群体，而非经典单核细胞混入。 |
| **H4**：上游谱系划分错误（遗漏在 MonoMac） | **证伪（非主因）** | 全髓系 488,455 细胞扫描显示 **91.6%** 严格纯净经典 cDC2（5,212/5,690）与 **87.7%** 评分占优 cDC2（12,899/14,713）已在 `DC` 内。`MonoMac c6 (MoDC_CD1C, 8,042)` 实为高表达巨噬/MoDC 程序的群体（`C1QC` 82.2%、`CD14` 86.5%、`MAFB` 76.9%、`C5AR1` 59.7%、`MERTK` 23.7%、`Macrophage` 评分 1.74 vs `cDC2` 0.61），严格纯净经典 cDC2 仅 33 个（0.41%）。MonoMac 中唯一可识别的小规模上游边界遗漏是 `Macro_Prolif_MKI67`（c19+c21）内约 283–844 个增殖期 cDC2（因 L2 将增殖髓系统一路由至 `Mac_Prolif`）。 |
| **H5**：v1.1 原始注释有误 | **部分修正（非假阳性，而是范围严重窄化）** | 原 2,673 个 `v1.1 cDC2_CD1C` 确实具备经典 cDC2 特征（`cDC2_ge2` 77.7%，`v2e DC.cDC2` 86.3%，`C5AR1` 2.5%，`FCAR` 0.11%），并非误标。但 v1.1 存在**命名系统性偏差**：整个 DC 内有 ~2.2–2.7 万个 cDC2 谱系细胞（与 v2e `DC.cDC2 high = 22,558` 吻合），其中绝大多数因 EREG/C1QC/ISG/CD207 状态在 one-vs-rest 差异中被命名为 `DC_MonoLike_EREG`、`DC_MacLike_C1QC` 等，只剩低 UMI 静息尾端（2,673 细胞，中位 UMI 3,990）背着唯一的 `cDC2_CD1C` 标签，因此在 v1.2 极易因边界微调而丢失标签名。 |

---

## 3. 四层追踪结果摘要

### 第一层：原 v1.1 `cDC2_CD1C`（2,673 细胞）去向与对比
- 完整表见 [layer1_cdc2_trace_summary.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer1_cdc2_trace_summary.tsv) 与 [layer1_within_source_c0_vs_c3.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer1_within_source_c0_vs_c3.tsv)。

| 群体 | 细胞数 | 来源 / eff_sources | 中位 UMI / 基因 | `cDC2` 评分 | `DC3` 评分 | `Mono` 评分 | `Mac` 评分 | `HSP` 评分 | `CD1C` | `FCER1A` | `CLEC10A` | `FCN1` | `C5AR1` | `FCAR` | `BAG3` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `OLD_cDC2_ALL` | 2,673 | 64 / 28.8 | 3,990 / 1,292 | 1.13 | 0.46 | 0.17 | 0.25 | 0.80 | 65.8% | 62.3% | 64.4% | 21.3% | 2.5% | 0.11% | 11.1% |
| `OLD_cDC2 -> c0` | 946 | 60 / 28.3 | **2,534 / 949** | 0.87 | 0.39 | 0.12 | 0.38 | 1.00 | 47.8% | 42.3% | 48.5% | 9.4% | 4.4% | 0.11% | 13.1% |
| `OLD_cDC2 -> c3` | 1,561 | 63 / 24.6 | **5,315 / 1,627** | **1.31** | 0.51 | 0.20 | 0.16 | 0.70 | **77.3%** | **75.3%** | **75.7%** | 29.9% | **1.4%** | **0.00%** | 10.0% |
| `OLD_EREG -> c0` | 2,389 | 64 / 20.9 | 5,705 / 1,669 | 1.25 | 0.59 | 0.10 | 0.51 | **2.06** | 70.2% | 70.8% | 74.1% | 11.3% | 10.1% | 0.13% | **49.0%** |
| `OLD_EREG -> c3` | 1,522 | 61 / 24.0 | **9,506 / 2,528** | 1.24 | **0.74** | **0.78** | 0.16 | 0.88 | **82.0%** | **85.1%** | **88.7%** | **72.1%** | 18.0% | 1.05% | 20.1% |
| `v12 c0 (DC_HSP_BAG3)` | 3,704 | 64 / 25.8 | 4,718 / 1,460 | 1.13 | 0.53 | 0.11 | 0.50 | **1.78** | 63.2% | 61.6% | 66.0% | 10.4% | 8.6% | 0.11% | 39.6% |
| `v12 c1 (DC_MonoLike_EREG)` | 6,408 | 64 / 32.4 | 8,928 / 2,265 | 1.15 | 0.61 | 0.22 | 0.42 | 0.97 | 72.4% | 68.1% | 80.8% | 24.2% | 19.8% | 0.47% | 30.2% |
| `v12 c2 (DC_MacLike_C1QC)` | 7,030 | 63 / 26.7 | 7,727 / 2,259 | **1.32** | 0.73 | 0.16 | 1.21 | 1.04 | 68.5% | 70.3% | 77.4% | 16.2% | 12.1% | 0.46% | 21.6% |
| `v12 c3 (DC_MonoLike_FCN1)` | 3,814 | 63 / 27.2 | 6,969 / 1,996 | 1.28 | 0.62 | 0.43 | 0.25 | 0.79 | **77.8%** | **77.8%** | **81.1%** | 45.5% | 8.2% | 0.42% | 14.5% |

- 同来源配对检验（39 个在 `old cDC2 -> c0` 与 `-> c3` 均 ≥5 细胞的来源）：`c0 − c3` 的中位差值：`cDC2_classic` = −0.358（35/39 来源为负）、`mregDC` = +0.091（35/39 为正）、`Macrophage` = +0.194（30/39 为正）、`Stress_HSP` = +0.121（24/39 为正）。来源、癌种（30–32 癌种，CCRCC/BRCA/PAAD/LUAD/HNSC 为主）与平台比例（10x 3' 55–59%）在两组间高度均衡，无单一来源偏倚（最大单一来源 6.3–9.0%）。
- `CD5⁺ cDC2` 补充：`CD5` 在 `c0–c6` 检出率仅 1.5–6.6%（`BTLA` 0.7–2.9%），主因 3' scRNA-seq 低丰度掉零，未形成独立簇；`CD5` 高表达主要位于 `ASDC_SIGLEC6`（55.4%）。

### 第二层：DC c0 + c3（7,518 细胞）联合解剖与局部重聚类
- 完整表见 [layer2_mutual_exclusivity.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer2_mutual_exclusivity.tsv)、[layer2_reclustering_profiles.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer2_reclustering_profiles.tsv)、[layer2_whole_dc_no_state_profiles.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer2_whole_dc_no_state_profiles.tsv) 及 [layer2_removed_state_hvgs.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer2_removed_state_hvgs.tsv)。
- **去除 115 个预定义状态基因（41 应激/HSP/IEG + 74 细胞周期）后**：
  - 在 `c0 + c3`（Setting B 全局去状态 HVG、Setting C 局部去状态 top 1,500 HVG）中，`res=0.3–0.5` 均跨来源稳定分出三类群体：
    1. **静息经典 cDC2**（Setting C `res=0.3 c1`：n = 2,199，25.6% 来自 `c0` + 74.4% 来自 `c3`，吸回 1,398 个原 `cDC2_CD1C`，`eff_sources = 27.1`，最大单源 6.3%，`CD1C` 71.0%、`FCER1A` 70.5%、`CLEC10A` 71.7%、`C5AR1` 1.6%、`FCAR` 0.06%、`FCN1` 15.9%）。
    2. **DC3-like（CD1C⁺CD14⁺CD163⁺FCN1⁺S100A8/9⁺）**（Setting B `res=0.5 c4`：n = 1,133 / Setting C `res=0.5 c5`：n = 1,484，`eff_sources = 28.5–29.1`，`CD1C` 79–80%、`FCER1A` 82–83%、`CLEC10A` 89%、`CD163` 47–50%、`CD14` 52–59%、`FCN1` 73–77%、`VCAN` 58–65%、`C5AR1` 18.5–22.9%、`FCAR` 1.15–1.41%）。
    3. **激活/趋化因子/轻度成熟 cDC2**（`CCL3/CCL4/CXCL8/IL1B/CD83` 与 `AREG/GPR183/RGS1`，主要来自 `c0`，仍保持 `CD1C` 60–79%、`FCER1A` 56–79%、`C5AR1` 7–12%）。
  - **全 DC（53,800 细胞）去状态基因对照（Setting D，`res=0.8`）**：原 `DC_HSP_BAG3` 簇完全消失，出现跨来源稳定的静息经典 cDC2 簇 `D_c3`（n = 2,439，`eff_sources = 29.2`，回聚 1,389 个原 `cDC2_CD1C`，top 基因 `AIF1/LST1/CD1C/CST3/FCER1A/CD1E/CLEC10A`，`C5AR1` 2.5%、`FCN1` 8.5%）。
  - **既有 v1.2 `res=1.2` 检查**：未改动任何特征，仅将 `DC` 分辨率从 0.8 移至已算好的 1.2（ARI 从 0.761 升至 0.777），原 `cDC2_CD1C` 的 **89.5%（2,391 / 2,673）** 自动合并在同一簇（`res1.2 c9`，n = 3,743，原 cDC2 占比 63.9%），而 `DC3-like/FCN1+` 单独分成 `res1.2 c1`（n = 1,750，89.3% 来自原 `DC_MonoLike_EREG`）。

### 第三层：全髓系 488,455 细胞（DC 53,800 + MonoMac 434,655）扫描
- 完整表见 [layer3_myeloid_cdc2_compartment_split.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer3_myeloid_cdc2_compartment_split.tsv) 与 [layer3_all37_myeloid_clusters_profile.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer3_all37_myeloid_clusters_profile.tsv)。
- 全髓系经典 cDC2 定位（按 4 种口径）：
  - 严格纯净（`≥3/5` 核心 + `CD1C+` + `C5AR1/FCAR/FCN1/C1QA/C1QC` 全 0）：**5,212 / 5,690（91.6%）在 DC**，478（8.4%）在 MonoMac（其中 283 个在增殖簇 `Macro_Prolif_MKI67` c19+c21，仅 33 个在 `MoDC_CD1C`）。
  - 纯净三联阳性（`CD1C+FCER1A+CLEC10A+` 且 Mono/Mac 全 0）：**3,115 / 3,333（93.5%）在 DC**，218（6.5%）在 MonoMac。
  - 评分占优（`score_cDC2 >= 1.0` 且高于 Mono/Mac ≥0.3 且高于 mregDC/cDC1）：**12,899 / 14,713（87.7%）在 DC**，1,814（12.3%）在 MonoMac（其中 `Macro_Prolif_MKI67` 741、`MoDC_CD1C` 406）。
- DC 与 MonoMac 基准对照确证：`MonoMac c6 (MoDC_CD1C)` 为高巨噬/MoDC 特征（`C1QC` 82.2%、`CD14` 86.5%、`MAFB` 76.9%、`C5AR1` 59.7%、`MERTK` 23.7%），而 `DC c0/c1/c2/c3` 均为低 `FCAR`（0.1–0.5%）、低 `MERTK`（1.7–6.4%）、高 `CD1C/FCER1A/CLEC10A`（62–81%）的 cDC2 谱系。

### 第四层：技术原因排查
- 完整表见 [layer4_marker_gene_audit.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer4_marker_gene_audit.tsv)、[layer4_dc_hvg_diff.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer4_dc_hvg_diff.tsv)、[layer4_source_gene_coverage.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer4_source_gene_coverage.tsv) 与 [layer4_harmony_neighborhood_audit.tsv](../inventories/analysis/2026-12-21/atlas31_dc_cdc2_audit/layer4_harmony_neighborhood_audit.tsv)。
1. **HGNC 修复未损伤 cDC2 基因**：`CD1C/FCER1A/CLEC10A/CD1E/FCGR2B/CD163/CD14/FCN1/VCAN/S100A8/S100A9/S100A12/C5AR1/FCAR` 全部为 `approved` 符号，覆盖 1,132–1,139 / 1,139 单元（99.93–100.0% 细胞，0 个来源完全缺失），在旧/新 DC HVG3000 排名几乎不变（`CD1C` #119→#118、`FCER1A` #110→#108、`CLEC10A` #133→#131、`CD1E` #118→#116、`FCGR2B` #210→#209）。
2. **仅 72 / 3,000 HVG 变更**（共享 2,928）：丢失的显著基因包括 `MRC1`（#156，因重复列隔离覆盖率从 99.88% 降至 93.23% 跌破 0.95 阈值）和 `SOD2`（#78）。
3. **关键过滤漏洞**：`extract3.py` 的 `HSP[AB]` 正则未过滤 `DNAJB1/HSPH1/BAG3/ZFAND2A/DNAJA4/SERPINH1/HSPD1/HSP90AA1/HSPE1` 等 41 个应激/IEG 基因及 74 个细胞周期基因。
4. **Harmony 未破坏邻域结构**：Harmony 将原 cDC2 的同来源 30-NN 占比从 50–51%（PCA）压至 10.5%（有效去批次），同时将原 cDC2 30-NN 纯度从 57.1% **提升**至 75.4%（v1.1）/ 72.9%（v1.2）。且 `old cDC2 -> c0 (946)` 与 `-> c3 (1,561)` 的几何分化在 v1.1 PCA 与 v1.1 Harmony 中就已存在（v1.1 与 v1.2 的 30-NN 结构几乎逐项一致）。

---

## 4. 面向 v1.2 冻结的修正建议（待用户拍板）

按审计证据，推荐采取**命名体系校准 + 局部/分辨率修正（二选一）**：

1. **必须先纠正的命名偏差（不改动任何聚类即可落地）**：
   - 将 DC 内所有高表达经典 cDC2 核心程序（`CD1C/FCER1A/CLEC10A` 62–81%，`FCAR` <0.5%）的簇统一显式标明 `cDC2` 谱系身份，避免 `DC_MonoLike_FCN1`、`DC_MonoLike_EREG`、`DC_HSP_BAG3` 造成“经典 cDC2 消失”或“单核污染”的误读：
     - `v12 c0`：`cDC2_HSP_BAG3`（身份为 cDC2，HSP 记为应激状态；并同步记录状态轴）
     - `v12 c1`：`cDC2_EREG_IL1B`（原 `DC_MonoLike_EREG`：实际含全图谱最多的严格纯净 cDC2，1,320 个）
     - `v12 c2`：`cDC2_C1QC`（保留 C1Q 巨噬样/环境 RNA 说明）
     - `v12 c5`：`cDC2_ISG_CXCL10`
     - `v12 c6`：`cDC2_LC_CD207`（或 `DC_LC_CD207`）
2. **对 `v12 c3`（及 `c0`）的处理方案（二选一）**：
   - **方案 A（最小改动、零重算，推荐用于 v1.2 快速冻结）**：
     - 若保持 `res=0.8`：将 `v12 c3` 局部拆分为 **经典静息 `cDC2_CD1C`**（约 1,700–2,200 细胞，低 `C5AR1/FCN1`）和 **`cDC2_DC3like_FCN1`**（约 1,100–1,500 细胞，`CD1C+FCER1A+CLEC10A+CD14+CD163+FCN1+S100A9+`，`C5AR1` 仅 ~20%、`FCAR` ~1%），并将 `v12 c0` 记为 `cDC2_HSP_BAG3`（HSP 单独记入状态列）。**或者直接采用已算好的 `v1.2 DC res=1.2`**（ARI 更高 0.777，原 `cDC2_CD1C` 89.5% 自动归拢至单一簇 `c9`，`DC3-like` 自动分出至 `c1`）。
   - **方案 B（更彻底，需重跑 DC 一组聚类）**：
     - 补全 `extract3.py` 状态基因过滤（纳入全部 `HSP*/DNAJ*/BAG3/SERPINH1/ZFAND2A/GADD45*/NR4A*` 与 Tirosh 细胞周期基因）重跑 DC 聚类（对应 Setting D），从源头消除 `DC_HSP_BAG3` 应激拆分并直接恢复 `cDC2_CD1C` 与 `cDC2_DC3like_FCN1` 边界。
3. **不需要做的事**：
   - **不**应将 `v12 c3` 改划回 `MonoMac`（其不是经典单核细胞）。
   - **不**应将 `MonoMac c6 (MoDC_CD1C)` 改划回 `DC`（其为 `C1QC+CD14+MAFB+C5AR1+MERTK+` 巨噬/MoDC）。仅在方法/局限中注明 `Macro_Prolif_MKI67` 内含约 283–844 个增殖期 cDC2。
