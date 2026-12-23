# 2026-12-23｜Atlas31 v1.4 WS1 湿实验前审计与下一阶段规划交接

- **事件与取证时间**：2026-12-23 10:40–11:15 UTC（18:40–19:15 UTC+8；本地 21:40–22:15 UTC+11）。
- **执行代理**：Gemini（Mac 端协同主服务器只读复用与隔离运行）。
- **已读规则卡片**：`GUARDRAILS.md`、`guardrails/gene-space.md`、`guardrails/annotation.md`、`guardrails/modules.md`、`guardrails/stats.md`、`guardrails/server.md`，以及本机 `GUARDRAILS_PRIVATE.md`、`ADR-0009`、`docs/WEHI_SERVER_WORKFLOW.md`。

## 用户要求

1. 阅读 [runs/20261223_atlas31_panpairs.md](../../../runs/20261223_atlas31_panpairs.md) 并规划下一阶段任务；
2. 立即启动 WS1（湿实验前 HYPO 簇纯度/标志物/连续缺氧审计与 ISG 亚轴拆分）；
3. 编写供另一台空间服务器（WEHI）直接启动 WS2 空间分析的 prompt；
4. 在服务器 agent 留言板上起草下一阶段协作与核查清单。

## 开始前状态与并行核查（G-02）

- 远端 `origin/main` 位于 `5b164295`；已拉取远端并在临时 worktree（`tmp-ws1-audit-20261223`）中操作，未动本机脏克隆。
- 服务器无并行会话执行 `panpairs` 后续；`Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1` 与 Slurm 作业 `p11scib`/`p13*` 在执行 ICI v2 重查，已严格隔离不触碰。
- 核对 `/data4` 组配额余量约 523 GiB（G-22）；核对既有 9 套空间面板基因表，确认 Xenium 5K 完整覆盖 ISG 与上游配体（`IFNG`、`IFNB1`、`IFNL1`）及 `CA9`/`SLC2A1`/`BNIP3`，缺 `HILPDA`/`SPP1`；CosMx 1k 含 `HILPDA`/`SPP1`/`IFNG`/`IFNB1`，缺 `CA9`/`BNIP3`。

## 执行记录与验证

1. **先预登记再运行（G-11）**：起草并推送 [docs/ATLAS31_V14_WS1_AUDIT_PREREG_20261223.md](../../../docs/ATLAS31_V14_WS1_AUDIT_PREREG_20261223.md) 至 `origin/main`（提交 `af01b850`）。
2. **代码与单元测试**：编写 [ws1_audit.py](../../../scripts/atlas31_v14/ws1_audit.py) 与 [test_ws1_audit.py](../../../scripts/atlas31_v14/test_ws1_audit.py)，在隔离目录 `${PANCANCER_ROOT}/atlas31_v14_ws1_20261223/code/` 运行 10/10 合成测试通过（0.063s）。
3. **真实数据执行**：设置 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`（G-20），实测账户线程数运行前 761、运行中 775、运行后 761；耗时 2 分 39 秒退出码 0，零漂移复现基线 HYPO（12 癌种、375 键、ρ=0.510775）。
4. **隐私与输出核对（G-30）**：全部 22 个聚合快照扫描未见主机名、用户名、绝对路径、患者编号或 GSM 样本行。

## 关键发现

- **Gate A = `CAUTION`**：`Fib_MatrixCAFLike_CA9` 99.9% 表达成纤维核心标志、`EPCAM/CDH1` 仅 6.1%、双细胞 0.49%、实质游离 `CA9`/`EPCAM` 相关阴性；但 39.0% 检出 ≥2 个扩展角蛋白基因（低丰度 `KRT8/18/19`，平均 UMI 占比 0.04%）。清洗后 HYPO 仍 12/12 正向（ρ=.499，Holm .0002；BRCA 双阳升至 .704）。
- **湿实验与空间标志物纠偏**：`MonoMac` 单用 `SPP1` FPR 达 52.5%（PPV 8.6%）；最佳单标志为 `SLC2A1`（F1 .353），最佳双标志为 `SPP1 & SLC2A1`（F1 .382）和 `SLC2A1 & BNIP3`（PPV 37.9%、FPR 3.0%，且 Xenium 5K 全含）；`FibMural` 中 `CA9`（PPV 65.7%，FPR 0.77%）与 `CA9 & FAP`（PPV 71.9%）最优。
- **非循环连续缺氧同步**：排除 `CA9/HILPDA/SPP1` 并剔除两 HYPO 簇后，剩余非 HYPO 细胞 6 基因（ρ=.448）与 4 基因严核心（ρ=.429）在 12/13 癌种仍强正向同步（Holm .0004）。`myeloid_only` 的不对称主要由 `FibMural` 中位深度偏低（70 vs 227 细胞）驱动。
- **ISG 双轴分化**：`MonoMac_IFIT1 × CD8T_IFIT1` 压倒性主导髓系–CD8 同步（ρ=.542 vs `CXCL9` .218，Δρ=+.325，13/14 正向，Holm .0003；双阳 .619 vs .097）；`EC`/`Fib` `CXCL10` 呈双轴同步；`MonoMac` 内两簇双阳定量相关仅 .079（p=.196）。

## 失败尝试与修正

- 首次脚本探查未在 `${V31_ROOT}` 工作目录启动导致 `base3.py` 找不到 `primary_v31/accepted.tsv`，定位真实根后修正；未产生无效实跑结果。
- 实跑时 `den == 0` 触发无害 `RuntimeWarning`（随即被 `den >= 20` 掩码置 `NaN`），记录于 run 报告，不改已执行代码。

## 未验证与下一步

- 未验证：独立外部 scRNA 队列复现、BRCA 分子分型（HR+/HER2+/TNBC）分层、以及空间组织层面的梯度 vs 局灶区分（交 WS2 与 WS3）。
- 下一步：在第二台空间服务器（WEHI）按本轮同步的 WS2 方案先预登记再跑 ISG（I 型 vs II 型 + 配体）与 HYPO（梯度 vs 邻近，采用 `SLC2A1&BNIP3` / `CA9&FAP` 组合）；按留言板清单推进 WS3 组织方案修订与 WS4 独立 TNBC 临床队列审计。
