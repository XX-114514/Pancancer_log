# Atlas31 L4 方式 A（确定性合并收敛）CoVarNet 对比试点运行记录（v1）

- **日期与耗时**：2027-01-02 09:58:56Z 至 14:49:58Z（UTC，总计约 4h51m，退出状态 0，`COMPLETED.json` 通过）
- **冻结预登记**：[docs/ATLAS31_L4_OPTIONA_COVARNET_PILOT_PREREG_20270102.md](../docs/ATLAS31_L4_OPTIONA_COVARNET_PILOT_PREREG_20270102.md)（冻结提交 `ac9a8589d84749cd6ea4ccfd07781d8b76607998`）
- **冻结映射表**：[docs/tables/atlas31_l4_optionA_mapping_20270102.tsv](../docs/tables/atlas31_l4_optionA_mapping_20270102.tsv)（LF 规范化 SHA256 `0705a8551c809a33f010ec8312090b74362ad00e6264d16d4293c3e88f688f97`；136/136 主分析簇一对一映射）
- **逻辑运行目录**：`${RUN_ROOT}/20270102_atlas31_optionA_covarnet_pilot_v1`（只读引用 `${PANCANCER_ROOT}/atlas31_v14_downstream_20261222/master_v14_private.pkl` 与 `units_private.tsv`，不修改原目录，G-03）
- **软件环境**：Python 3.10.19（`scanpy`）、R 4.3.3（`scrna_r`）；7 份冻结 CoVarNet 代码（`author_CoVarNet_e59b314.R`、`rank.R`、`assemble.R`、`refit.R`、`loso.R`、`null.R`、`gate.py`）与 2026-12-22 `code.sha256` 逐字节校验一致；全程遵守 G-20（`OPENBLAS/OMP/MKL/NUMEXPR_NUM_THREADS=1`，峰值账户线程 614/4096）
- **留言板认领与回执**：`20270102_atlas31-optiona-covarnet-pilot`
- **本仓库快照**：[runs/snapshots/20270102_optionA_covarnet_pilot/](snapshots/20270102_optionA_covarnet_pilot/)

---

## 1. 一句话结论（对照预登记第 5 节决策规则）

**满足预登记“支持推进方式 A 升级”的全部预设标准。** 在与 L4 v1.4 完全相同的 1,084 单元 / 64 来源 / 测量掩码（逐格一致）和零改动四重门控下：
- 主设计 **`optionA_core69`**（69 核心节点，87.1% 分子覆盖，显式隔离 6 应激 + 5 未定节点入分母）选出 **K = 12**（cophenetic = `0.9415`），**4/12 模块通过全部四重门控**，且**全部为非应激、非外周血的跨谱系核心生物学模块**——一次性救活了旧 `v14_cluster` 中因单门失败被拦下的三大主线生态（`CM03` ISG、`CM09` Mac–CAF、`CM11` 炎症髓系–中性粒–iCAF），同时完整保留 T/NK–CXCL9 免疫轴（`CM05`），彻底消灭了旧 `v14_cluster CM05`（HSP/IEG 应激伪模块），并将“核心成员同时 `>=20` 细胞单元数 `>0`”的模块占比由旧 `v14_cluster` 的 **3/13（最大 4 单元）** 提升至 **10/12（最大 49 单元）**。
- 拆解对照 **`optionA_all80`**（把 6 应激 + 5 未定放回分子）仅 **2/14 过四门**，证实**“显式隔离应激与未定簇”**与**“确定性向上合并”**缺一不可。

---

## 2. 跨设计总览：方式 A vs L4 v1.4 三视图

完整明细见 [comparison_all_designs_coverage_and_gates.tsv](snapshots/20270102_optionA_covarnet_pilot/comparison_all_designs_coverage_and_gates.tsv) 与 [comparison_summary.json](snapshots/20270102_optionA_covarnet_pilot/comparison_summary.json)。

| 设计 | 分子节点数 | 分子覆盖率 | 选中 K (CCC) | 四门全过数 | 过门模块清单 | 共同 ≥20 单元 >0 的模块数 (最大) | 核心成员 ≥20 单元中位数 (最小中位数) |
|---|---:|---:|---|---:|---|---:|---:|
| **`optionA_core69`（主）** | **69** | **87.1%** | **12 (0.9415)** | **4/12** | **CM03, CM05, CM09, CM11** | **10/12 (49)** | **258.0 (34.5)** |
| `optionA_all80`（对照） | 80 | 100.0% | 14 (0.9285) | 2/14 | CM10, CM11 | 12/14 (47) | 233.5 (34.5) |
| `v14_identity` | 50 | 60.6% | 9 (0.937) | 1/9 | CM06（带血） | 5/9 (39) | 230.0 (39.0) |
| `v14_state` | 47 | — | 10 (0.953) | 3/10 | CM03, CM04, CM07 | 7/10 (80) | 208.5 (32.0) |
| `v14_cluster` | 133 | 100.0% | 13 (0.920) | 4/13 | CM01, CM05(应激), CM09, CM10(带血) | **3/13 (4)** | 163.0 (27.0) |

---

## 3. `optionA_core69` 全部 12 个模块与四重门控明细

完整表见 [optionA_core69_summary.tsv](snapshots/20270102_optionA_covarnet_pilot/optionA_core69_summary.tsv) 与 [optionA_core69/members.tsv](snapshots/20270102_optionA_covarnet_pilot/optionA_core69/members.tsv)。

| 模块 | 四门判定（未过项） | `cov_rho` | 种子余弦 (重数) | LOSO 中位 | 跨谱系 r (`maxT_p`) | `w≥0.01` 描述 r (谱系数) | `r>0.5` 边 | 核心共同 ≥20 / ≥5 / >0 | 对应旧 `v14_cluster` (`ρ`) | Top 5 成员与权重 |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---|
| **CM03** | **PASS (4/4)** | 0.352 | 0.991 (14) | 1.000 | **0.200** (0.005) | **0.249** (8) | **9** | 1 / 6 / 60 | **CM03 (0.930)** / `state:CM07` (0.813) | `DC_pDC`(0.194), `CD8T_ISG`(0.126), `CD4T_ISG`(0.093), `Fib_ISG`(0.081), `DC_ISG`(0.071) |
| **CM05** | **PASS (4/4)** | 0.274 | 1.000 (14) | 1.000 | **0.075** (0.005) | **0.194** (4) | 1 | 7 / 98 / 402 | **CM09 (0.870)** / `state:CM04` (0.795) | `CD8T_Tex`(0.259), `CD4T_Treg_Activated`(0.232), `CD8T_Cycling`(0.127), `CD4T_TfhTph_CXCL13`(0.123), `CD4T_Treg_Resting`(0.106) |
| **CM09** | **PASS (4/4)** | 0.305 | 0.967 (13) | 0.984 | 0.025 (0.005) | 0.088 (2) | 0 | **13 / 85 / 289** | **CM08 (0.712)** | `Fib_MatrixCAF`(0.223), `MonoMac_Cycling`(0.155), `Mac_Microglia_CX3CR1`(0.145), `Mac_SPP1`(0.142), `Mac_MoDC_CD1C`(0.129) |
| **CM11** | **PASS (4/4)** | 0.328 | 0.985 (12) | 0.875 | 0.020 (0.005) | 0.031 (7) | 0 | 0 / 3 / 64 | **CM04 (0.729)** / `state:CM03` (0.767) | `MonoMac_Inflammatory`(0.259), `Gran_Neutrophil`(0.228), `Fib_iCAF`(0.121), `Mac_Hypoxia`(0.101), `CD4T_Treg_Resting`(0.063) |
| CM01 | FAIL (`g2`) | 0.511 | 0.965 (13) | 1.000 | 0.080 (0.005) | 0.083 (6) | 0 | 2 / 20 / 126 | CM02 (0.877) | `Plasma_Canonical`(0.388), `Plasma_ISG_Transitional`(0.148), `CD4T_TfhTph_CXCL13`(0.109), `Mac_LAM`(0.097), `Plasma_Cycling`(0.051) |
| CM02 | FAIL (`g1,g2,g3`) | 0.726 | 0.957 (11) | 0.797 | 0.030 (0.005) | 0.045 (4) | 1 | 0 / 6 / 70 | CM05 (0.192) | `DC_cDC2_DC3`(0.228), `DC_cDC1`(0.151), `DC_C1Qhigh`(0.148), `Mac_MoDC_CD1C`(0.066), `Mac_LAM`(0.060) |
| CM04 | FAIL (`g2,g4`) | 0.566 | 0.997 (13) | 0.984 | 0.011 (0.254) | 0.011 (7) | 0 | 1 / 11 / 85 | CM12 (0.952) | `Gran_Mast`(0.484), `Fib_WNT4`(0.068), `CD4T_Treg_Resting`(0.053), `DC_mregDC`(0.048), `NK_CD16`(0.048) |
| CM06 | FAIL (`g2`) | 0.503 | 0.925 (12) | 1.000 | 0.018 (0.010) | 0.039 (4) | 0 | 2 / 30 / 180 | CM11 (0.803) | `B_Memory`(0.237), `B_Activated`(0.172), `B_Naive`(0.170), `CD4T_TnTcm`(0.149), `ILC3`(0.084) |
| CM07 | FAIL (`g2,g4`) | 0.757 | 0.997 (13) | 1.000 | 0.008 (0.597) | 0.013 (3) | 0 | 1 / 31 / 203 | CM06 (0.850) | `Mural_Pericyte`(0.298), `EC_Tip`(0.189), `EC_Arterial`(0.167), `EC_Capillary`(0.123), `EC_Cycling`(0.069) |
| CM08 | FAIL (`g2`) | 0.522 | 0.992 (13) | 0.969 | 0.026 (0.005) | 0.149 (2) | 1 | 48 / 252 / 606 | CM13 (0.488) | `CD4T_Memory`(0.378), `CD8T_Tem_GZMK`(0.363), `CD8T_Trm`(0.142), `CD4T_Th17`(0.066), `CD8T_TnTcm`(0.028) |
| CM10 | FAIL (`g2`) | 0.584 | 0.994 (13) | 1.000 | 0.034 (0.005) | 0.068 (6) | 0 | 1 / 18 / 143 | CM07 (0.822) | `EC_Venous`(0.333), `Fib_Adventitial`(0.202), `CD8T_Tm_IL7R_CXCR5`(0.103), `Mural_SMC`(0.078), `EC_Arterial`(0.055) |
| CM12 | FAIL (`g2`) | 0.460 | 0.997 (12) | 1.000 | 0.051 (0.005) | 0.207 (4) | 2 | 49 / 196 / 566 | CM10 (0.823) / `id:CM06` (0.855) | `NK_CD16`(0.404), `Mono_Classical`(0.224), `CD8T_Temra`(0.158), `Mono_Nonclassical`(0.104), `CD4T_Memory`(0.058) |

---

## 4. 拆解对照 `optionA_all80` 的关键教训

完整表见 [optionA_all80_summary.tsv](snapshots/20270102_optionA_covarnet_pilot/optionA_all80_summary.tsv)。当把 6 个应激节点与 5 个未定节点放回分子后（K = 14）：
- 仅 **2/14 过四门**（`CM10` T 免疫轴与 `CM11` ISG 轴）；
- 应激节点直接拉出不稳定混杂模块 `CM03`（`MonoMac_Stress_IEG`, `CD8T_Stress`, `CD4T_Stress`，`seed_cosine_min = 0.648`，与旧 `v14_cluster CM05` ρ = 0.758）；
- 未定节点直接拉出不稳定模块 `CM04`（`NKILC_Unresolved_TrmGdT` 权重高达 0.558，`seed_cosine_min = 0.523`，`loso = 0.609`）；
- 上述噪声同时拉垮了 `CM06`（Mac–CAF，`seed_cosine_min = 0.779`）与 `CM01`（炎症–中性粒–iCAF，`seed_cosine_min = 0.841`）的种子稳定性。

这直接证明：**合并降维（136 → 80）解决的是单元稀疏问题，而显式隔离应激与未定节点（80 → 69）才是释放跨大类核心模块稳定性的关键。**

---

## 5. 诚实局限与下一步建议

1. **谱系捕获覆盖率偏倚无法仅靠注释合并消除**：血管（`CM07`/`CM10`）、浆细胞（`CM01`）、DC（`CM02`）、B 细胞（`CM06`）、外周血样（`CM12`）仍因单细胞消化/捕获覆盖率格局被 `g2_coverage` 拦截。
2. **`CM09` 的器官偏向与混杂尚未复核**：`CM09`（Mac–CAF）第 3 权重成员为 `Mac_Microglia_CX3CR1`（w = 0.145），`eta2_oncotree = 0.350`、`eta2_source = 0.415`、`core_cross_r_desc = 0.088`。下一步在正式版本化之前，**必须**对 4 个过门模块补跑独立实质细胞 `hb`/`ieg`/`hsp` 混杂检验，并对 `CM09` 做去脑癌/去器官偏向节点的敏感性核对。
3. **`CM11` 的严格多谱系同时 ≥20 仍稀疏**：尽管成员中位 ≥20 单元升至 237 且 4/4 过门，但 13 个核心成员横跨 7 谱系，同时满足 ≥20 的单元数为 0（≥5 为 3、>0 为 64），且 `core_cross_r_desc = 0.031` 偏温和。
4. **`NKILC` 仍是局部重聚的首选靶点**：`NKILC` 在 `optionA_core69` 分子覆盖率最低（58.3%），其余 41.7%（49.9k）在 `NKILC_Unresolved_TrmGdT` 中，且在 `optionA_all80` 里成为头号不稳定源（`CM04`, seed 0.523）。
5. **现行版本声明**：本轮为对比试点，**L4 v1.4 仍为现行发布版本**，是否正式发布升级版节点表及替换下游 13 CM（含 Visium / 恶性 MP 耦合），待用户审阅本报告后拍板。
