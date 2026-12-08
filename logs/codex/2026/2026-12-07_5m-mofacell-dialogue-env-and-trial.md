# Agent Task: 5M 多细胞模块发现 — MOFAcell / DIALOGUE 环境与 MOFAcell 试跑

- Date: 2026-12-07（UTC+8）
- Agent: Claude Code
- Status: env and MOFAcell trial complete; DIALOGUE real-data run not started
- Related runs: `20261207_5M_module_discovery_env_v1`、`20261207_5M_mofacell_trial_v1`

## User request

1. 连接服务器，为不同数据的模块发现分析先配置 MOFAcell 和 DIALOGUE 环境，在 5M 分支里运行。
2. 先试跑 MOFAcell。
3. 运行日志、计划和关键说明随时上传 GitHub。

## Node 1 — 环境配置（完成，2026-12-07 约 20:35 UTC+8）

- 已观察事实：两个新环境建成，四项合成数据冒烟测试通过。详见 [run](../../../runs/20261207_5M_module_discovery_env_v1.md)。
- 解释：“5M 分支”未对应任何 git 分支，按“5M 数据线”处理，在 Project_v5/runs 下新建独立 run 目录。此解释待用户确认。

## Node 2 — MOFAcell 试跑计划（2026-12-07 约 20:40 UTC+8）

- 问题：5M 泛癌数据上 MOFAcell 能否给出跨细胞类型的多细胞程序，其主要变异来源是生物学还是数据集/癌种批次。
- 输入：5M 合并计数（4,676,787 细胞 × 10,432 基因，原始整数计数）与 V7 冻结注释（obs-only）。已核对两者细胞索引与顺序完全一致（index sha256 `3f802eb8…8d1f16`）。
- 设计：仅 `strict_major_eligible_v7` 细胞（4,057,641）；sampleID × `major_celltype_v7` 计数求和；10 个视图（Tcell、Bcell、Epithelial、Macrophage、NK、Fibroblast、Endothelial、Monocyte、Plasma、Mast）；样本×视图需 ≥25 细胞且 ≥1000 counts，样本至少出现在 3 个视图；每视图基因需在 ≥20% 样本中计数 ≥10，log1p(CPM)，前 2000 高变基因；MOFA 15 因子，seed 1。
- 已知局限：基因宇宙仅 10,432；统计单位为 sampleID 而非患者；54 个 GSE / 43 个癌种标签未统一且未做批次校正；上皮视图混合恶性与非恶性及多器官；未做 marker 背景基因过滤。
- 推断约定：试跑不报告 p 值；后续关联只用置换与基因零分布。

## Node 3 — 伪 bulk（完成，2026-12-07 20:46 UTC+8）

- 已观察事实：16,207 个 样本×大类 组；保留细胞计数总和 15,445,746,916，与输出矩阵总和一致（float32 存储差 < 1e-8 相对误差）；全部细胞计数总和 17,493,990,016。
- 失败与修正：三次写出失败（基因名 dtype、分类索引 join、sampleID 含竖线导致拆分错误），均已修正并保留失败日志。

## Node 4 — MOFA 训练（轻量版完成 2026-12-07 21:47 UTC+8；主模型运行中）

- 进入模型：1,120 样本（52 GSE、43 癌种标签）；各视图样本数 Tcell 1048、Bcell 971、Epithelial 832、Macrophage 819、NK 665、Fibroblast 628、Endothelial 594、Monocyte 580、Plasma 439、Mast 331。
- 失败与修正：首个主模型（2000 HVG、15 因子、medium）训练 30 分钟后主动终止——轻量版暴露出 mofapy2 保存时无法写入各视图 obs 中含缺失的整数列；已改为清空各视图 obs、样本统计另存，并打开迭代日志后重启。
- 计划偏离：新增轻量版（每视图 1000 HVG、10 因子、fast 收敛）用于估时与先行查看；主模型配置不变。
- 轻量版已观察事实：约 75 轮收敛；各视图总 R2 34%–42%；全部 10 个因子 eta2(gse_id) 0.50–0.78、eta2(cancer_type) 0.40–0.72（随机期望约 0.05）；52 个 GSE 中 51 个只含 1 个癌种标签，二者不可分离；因子方差的 GSE 内占比 0.22–0.50。
- 轻量版解释：Factor1 器官身份并混有环境 RNA；Factor2 同一组管家类基因在所有细胞类型同向，疑为技术批次；Factor4 解离应激；Factor3（增殖 + 炎症/基质重塑，8 个视图，一半方差在 GSE 内）是唯一的生物学候选，未排除批次。
- 结论边界：未做批次校正的泛癌 MOFAcell 由数据集/器官/技术与解离应激主导，不构成多细胞程序的发现证据。
- 主模型状态：运行中，每轮约 25–30 秒；结果未出。
- 建议下一步（未执行）：以 gse_id 为 MOFA group 或视图内按 GSE 去均值；改用环境 RNA 校正计数并加 marker 背景过滤；先在单癌种多数据集子集内运行；关联检验只用置换与基因零分布。

## Sync status

- 两个新文件已 `git add`，**未提交、未 push**。
  - 提交被仓库 pre-commit 检查拦截：既有文件中的 3 个失效相对链接（`STATUS.md` 与 `logs/daily/2026/2026-10-11.md` 指向不存在的 methods / codex 日志文件），与本次新增文件无关；未使用 `--no-verify`。
  - push：服务器 SSH 密钥对 GitHub 返回 `Permission denied (publickey)`；待用户提供认证方式。

## 2026-12-08 补记：主模型完成与记录仓库提交

- MOFAcell 主模型（2000 HVG，15 因子，medium）于 2026-12-07 23:12 CST 在第 461 轮收敛；每视图总 R² 为 36.0%–50.0%。
- 15 个因子中 14 个的 eta²(gse_id) 为 0.44–0.85，Factor14 为 0.25；结论与轻量版一致，因子由数据集、技术批次、环境 RNA 和器官身份主导，不构成多细胞程序证据。
- Factor2（增殖、CXCL9/10、MMP9/11 对 CFD、ZBTB16、PDK4）与轻量版 Factor3 对应，是唯一的生物学候选，批次与肿瘤/正常比例未排除。解读来自载荷基因，未做检验。
- 结果说明：`${PANCANCER_ROOT}/Project_v5/runs/20261207_5M_mofacell_trial_v1/RESULTS_main.md`。
- 更正：服务器上的这份克隆自 2026-10-11 起未更新，落后 `origin/main` 877 个提交。我在过期克隆上看到的三个失效链接在远端并不存在：方法文档 `methods/doublet-ambient-preintegration-v1.md` 远端已有，任务日志链接远端已修正。提交 `80f6ca8` 对 `STATUS.md` 和 2026-10-11 daily log 的改动是错误判断，已在合并提交中恢复为远端版本，两文件与 `origin/main` 逐字节一致。
- 本日志原写在 `logs/agent/2026/`，合并时移到仓库约定的 `logs/codex/2026/`。
- 提交时把 conda Python 置于 PATH 前，因为发布检查调用的系统 `python` 为 2.7；服务器无 `rg`，发布检查中的内部路径扫描未实际执行。
- 推送：用户选择仓库级部署密钥并已在 GitHub 登记；服务器上为 `github.com` 配置了该密钥。首次推送因非快进被拒，普通合并 `origin/main` 后再推，未使用强制推送，未改写历史。

## 2026-12-08 补记二：流程梳理与事后诊断

用户要求梳理流程并详细分析结果。新增脚本 `03_posthoc_diagnostics.py`、`04_structural_zero_check.py`，全文见 `${PANCANCER_ROOT}/Project_v5/runs/20261207_5M_mofacell_trial_v1/RESULTS_detailed_analysis.md`。

事实：

- 输入与计划不一致：本次用的是 8 月的 V7 合并对象（4,676,787 细胞，54 GSE）；`docs/NEXT_PHASE_PLAN_20261207.md` 记录用户确认的“5M 数据”是 `integration_v2.zarr`，试点建议用 `tme_v1`。
- 去留：1,322 样本中 1,120 个进入模型（52 GSE，43 癌种，3,543,024 细胞）；10 个视图齐全的样本 56 个；只有 8 个癌种有 2 个及以上 GSE。
- 因子 1 的高载荷基因在数据集层面两极分布：ATP6V0C 的 GSE 级 CPM 为 0 至 1396，21 个 GSE 低于中位数的 5%；这些 GSE 的因子 1 均值为 -0.91，其余为 2.11。ACTB、TMSB4X 无此现象。
- 因子 1、3、6 的跨视图载荷相关为 0.80 至 0.86，即各细胞类型由同一批基因驱动。
- 与轻量模型相比，因子 1 至 9 可复现（得分相关 0.64 至 0.91），因子 10、12 至 15 不可复现。
- 因子 2：eta²(GSE) 0.44，复现 0.90，与每细胞 UMI 的 Spearman 相关 0.37（GSE 内 0.40）。

解读（未验证）：因子 1 来自各数据集基因定量口径的差异；因子 3、6 为技术或解离应激；因子 4、14 为 B 细胞伪 bulk 的污染；因子 2 是唯一的生物学候选，但 RNA 含量与肿瘤/癌旁差别均未排除。

结论：本次结果不构成多细胞程序的证据，也不是计划中 T5 的正式结果。

建议（未执行）：换用计划指定的对象；剔除定量口径两极分布的基因；以 GSE 为 MOFA 分组；用环境 RNA 校正后的计数；设因子稳定性门槛；关联检验只用置换和基因零分布。
