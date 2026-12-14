# Fig. 3b 源数据：已解除阻塞，并查出三处提纲错误（2026-12-14）

## 结论先行

**3b 不是阻塞项。全部源数据早已在公共库 `Pancancer_log` 里**，不在受控环境。我先前把它标为阻塞是错的。

| 需要的量 | 文件 | 状态 |
|---|---|---|
| F9 各视图权重 | `inventories/analysis/2026-12-09/integration_v2_MOFAcell_malignant_view_v1/top30_weights_by_view.tsv` | ✓ 已入库 |
| F9 为唯一恶性–TME 耦合因子 | 同目录 `posthoc_summary.json` → `{"coupled_factors": ["F9"]}` | ✓ |
| CNV 分层保留率 | 同目录 `tier_coupling.tsv`（`retention_vs_all` 0.9424–1.0007）、`malignant_tiers_summary.json` | ✓ |
| 最严一档重拟合权重匹配 | 同目录 `refit_strict__weight_match_vs_main.tsv` | ✓ |
| F9 ↔ tme_v1 F10 对应 | 同目录 `match_to_pilot.tsv` | ✓ |
| TNBC 切片内跨谱系共变、缺氧—血管距离 | `2026-12-09/F9_spatial_TNBC_v1/summary_main.json` | ✓ |
| ccRCC / 黑色素瘤复制 | `2026-12-09/F9_spatial_replication_RCC_MEL_v1/summary_{RCC,MEL}_main.json` | ✓ |

## 3a 的取数尝试（2026-12-14，已授权连 `life-bioinfo.cn`）

**没取到 —— 产物不在这台服务器上。** 已核实：

- `tme_v1.zarr` 在 `from_WEHI_20261107/zarr/tme_v1.zarr`，图谱本身在。
- 但 `composition_state_tests.tsv`、`loso_summary.tsv`、`attenuation.tsv`、`proxy_units.tsv`、`weight_corr_main_vs_noT.tsv`、`unit_fractions.tsv` 在 `/data4/01.projects/USER002/01.xiongxin` 下**一个都没有**；`mofacell_lib.py` 也不在。
- 日志记的运行目录是 `${PANCANCER_ROOT}/Project_v5/runs/20261207_tme_v1_MOFAcell_pilot_claude_v1/`。该机上的两个 `Project_v5` 都只有 11 月的运行（`migration_stage/m6_20261101_runs_tree`、`from_WEHI_20261107/w2o_records_tree`），没有 12 月的。
- `from_WEHI_20261107` 顶层只有 `annotation_v5_20261212`、`integration_benchmark_20261213`、`umap_palette_20261213` 三个 12 月目录，无 MOFAcell 运行。

**结论：12 月的 MOFAcell 试点跑在 WEHI HPC 上，不在旧数据服务器。** 依据 `docs/WEHI_SERVER_WORKFLOW.md`：WEHI 自 2026-10-30 起为新数据服务器，运行日志「不进入本仓库」，每次运行单独目录；而旧服务器持有冻结 zarr。本机 `~/.ssh/config` 里没有 WEHI 主机，`~/.config/pancancer/wehi_xenium.local.sh`（定义数据根与环境前缀）也只存在于 WEHI 上，本机没有。

**要取 3a 需要**：WEHI 的 SSH 主机名/别名与访问授权，或由你在 WEHI 上把 `20261207_tme_v1_MOFAcell_pilot_claude_v1/` 下的 `association.tsv`、`partial.tsv`、`units.tsv`（三份都很小）拉回来。

---

**原记录：仍需服务器的只有 3a**：tme_v1 侧 F10 的逐来源表（`association.tsv`、`partial.tsv`、`units.tsv`，出自 `mofacell_pilot_20261207/10_f10_atlas_tex.py`、`11_f6_adjust.py`，`BASE=/data4/01.projects/USER002/01.xiongxin`）。点估计已全部记录在 T5 汇总页与任务日志 `ce8be96`，缺的只是画图用的逐例值。本会话 SSH 被自动审批拦下，未取。

---

## 错误一　「重拟合权重 r = 0.93」是错的，应为 **0.975**

`refit_strict__weight_match_vs_main.tsv` 是 10×10 矩阵，行 = 重拟合因子，列 = 主拟合因子。

- 主拟合 F9 对应的是**重拟合 F10，r = +0.975**。
- 提纲引的 0.929 是**重拟合 F9 对主拟合 F6**（解离应激因子）—— 另一对因子。
- 重拟合 F9 对主拟合 F9 只有 +0.023。

MOFA 重拟合会重排因子序号，按行取最大值就会错位。更正后的数字**对本文更有利**（0.975 > 0.93）。

完整对应：refit F1→main F1 (0.984)、F2→F3 (0.959)、F3→F2 (0.959)、F4→F4 (0.967)、F5→F7 (−0.973)、F6→F5 (−0.971)、F7→F8 (0.909)、F8→F10 (0.958)、F9→F6 (0.929)、**F10→F9 (0.975)**。

> 这是本稿第三次踩同形矩阵/同名文件读错轴。前两次是 `edges.tsv`/`refit_edges.tsv`、`blocks.tsv` 的 `dataset` 列。

## 错误二　基因清单张冠李戴

提纲写「F10 = 髓系 SPP1/APOE/GPNMB + 基质 CTHRC1/FN1 + 内皮 ESM1/ANGPT2」，随后说「在 integration_v2 恶性视图里对应 F9」。但 **F9 自己的 top30 权重与这份清单差别很大**：

| 视图 | F9 的 top30 正向（前列） | r² |
|---|---|---|
| myeloid | CXCL3, CXCL1, G0S2, CXCL2, **SPP1**, MT1G, EREG, IL1RN, IL6, AQP9, **ADM**, MMP9, **VEGFA**, CCL18 | 0.0238 |
| stromal | MMP1, IL11, CXCL1, CA12, SPHK1, WNT5A, COL7A1, IL6, PDPN, PLAU, **CTHRC1**, MMP11, ADM, LOXL2, COL1A1 | 0.0207 |
| endothelial | P2RY6, **PGF**, COL15A1, NRCAM, CDKN3, ADAMTS4, SNAI1, **ACKR3**, SPHK1, FOSL1, IL6 | 0.0179 |
| malignant | KRT17, FOSL1, S100A2, CXCL1, PHLDA2, **SLC2A1**, TNFRSF12A, EPHA2, **ADM**, IGF2BP2 | 0.0145 |

**APOE、GPNMB、FN1、ESM1、ANGPT2 都不在 F9 的 top30 里。** F9 的髓系面貌是 CXCL 趋化因子 + 缺氧（ADM、VEGFA、SLC2A1），不是脂相关 TAM。那份 SPP1/APOE/GPNMB + ESM1/ANGPT2 的清单属于 **tme_v1 的 F10**，是另一个拟合。

**行文要求**：每次给基因清单都要注明属于哪个拟合（tme_v1 F10 还是 integration_v2 F9），不能混着说「这个轴是……」。

## 错误三　F9 的 T/NK 视图里 **CXCL13 和 FOXP3 同时高载荷**

F9 的 T_NK top30 正向：TNFRSF4, DUSP4, IL2RA, TNFRSF18, VDR, ZBTB32, **FOXP3**, **CXCL13**, CTLA4, CSRNP1, GZMB, TNFRSF9 …

即在含恶性视图的拟合里，重塑轴的 T/NK 成分**同时装着 Treg 标记和 Tph 标记**。这直接削弱「重塑轴偏向 Treg、不偏向 Tph」的读法 —— 至少在 F9 这一侧不成立。

**行文要求**：双重解离的右半必须明确只引 **tme_v1 的 F10/F10′**（Tph 0.12/0.14 vs Treg 0.44/0.41），并声明 integration_v2 F9 的 T/NK 载荷里两类标记并存，不能拿 F9 去支持偏向性。这一条必须进讨论的「解离的边界」段。

## 错误四（较轻）　F9 ↔ F10 的对应比提纲暗示的弱

`match_to_pilot.tsv`（行 = integration_v2 因子，列 = tme_v1 试点因子）：

- integration_v2 F9 行：pilot_F6 **+0.564** > pilot_F10 **+0.462** > pilot_F7 +0.421
- pilot_F10 列：integration_v2 F6 **−0.589** > F9 **+0.462**

两个方向都不是干净的一对一。**不能写成「F10 在恶性视图里就是 F9」**；准确说法是「中等程度对应（r = 0.46），且两侧都另有相关因子」。注意 pilot_F6 是解离应激因子，F9 与它的相关反而更高。

---

## 已核准确的数字（可直接用）

**TNBC Xenium 5K（`F9_spatial_TNBC_v1/summary_main.json`，44 人）**

| 量 | n | mean_raw | 同向比例 | p_signflip | p_gene_null |
|---|---|---|---|---|---|
| SP1 stromal | 43 | 0.171 | 93.0% | 1e−4 | 0.00498 |
| SP1 myeloid | 40 | 0.217 | 95.0% | 1e−4 | 0.00498 |
| SP1 endothelial | 34 | 0.125 | 76.5% | 9e−4 | 0.00498 |
| **SP1 T_NK** | 31 | **0.057** | **74.2%** | **0.010** | 0.00498 |
| SP2 缺氧 vs 血管距离 | 44 | **0.666** | **95.5%（42/44）** | 1e−4 | 0.00498 |

提纲的「r 0.06–0.22」「ρ=0.67、42/44」均正确。但要注意：**T_NK 是四个谱系里最弱的一个**（0.057、74%），而 T_NK 恰恰是解离所关心的谱系。SP2 描述量：mean_rho_f9_malignant 0.518、mean_rho_depth 0.116。SP3 患者间方差占比 0.428。

**复制（`F9_spatial_replication_RCC_MEL_v1`）** —— 提纲 Fig. 8b 三项结论全部与原始 JSON 吻合：

| | SP1 | SP2 | replicated |
|---|---|---|---|
| TNBC | True | True | — |
| ccRCC（10 人） | True（内皮 0.229 最强） | **False**（0.228，60% 同向，p 0.280） | False |
| 黑色素瘤（15 切片） | **False**（基质 0.053，p 0.300） | True | False |

**CNV 分层保留率（`tier_coupling.tsv`）**：strict 档 0.9424（stromal）至 0.9763（myeloid），hc 档 0.9938–1.0007。提纲「94–100%」正确。耦联强度 strict 档：endothelial 0.526、stromal 0.449、T_NK 0.396、myeloid 0.389、B_plasma 0.190，p_perm 均 ≤ 0.001。

---

## 待办

1. 把上述四处更正写回 `UPGRADE_OUTLINE`、`RESULTS_FIG1-3`、`INTRO_DISCUSSION`、`FIGURES` 清单，并把 3b 从阻塞项移除。
2. 本文件入库。
3. 3a 逐来源表仍需服务器导出（SSH 本会话被拦）。
