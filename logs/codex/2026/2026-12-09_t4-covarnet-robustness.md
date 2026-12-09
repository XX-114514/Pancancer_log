# 2026-12-09 T4 含恶性细胞 CoVarNet 的稳健性检验

[运行记录](../../../runs/20261209_integration_v2_tumor_covarnet_robustness_v1.md) · [结果表与图](../../../inventories/analysis/2026-12-09/integration_v2_tumor_covarnet_robustness_v1/) · [脚本](../../../scripts/integration_v2_tumor_covarnet_robustness_v1/) · 上一版：[2026-12-08 日志](2026-12-08_integration-v2-tumor-covarnet.md)

时间为服务器时钟（UTC+8），2026-12-09 09:18 至 18:50（UTC 01:18 至 10:50）。中间约 10:10 至 18:49 本机到服务器的跳板连接中断，后台任务未受影响。

## 用户要求

1. 推进 T4：遮蔽重拟合和节点置换；24 个元程序取舍的敏感性，以及与 Gavish 原文打分方法的比较；两个对象之间约 1,000 个细胞的对账。
2. 连上服务器后汇总结果并同步到 GitHub。

## 开始前的状态

- 第一版（`runs/20261207_integration_v2_tumor_covarnet_v1`）已完成 K=13、留一来源/癌种、恶性细胞下限、换种子。
- 服务器上没有其他会话在跑 T4。同时在跑的是其他会话的 MOFAcell（`integration_v2` 恶性视图、`tme_v1` 去 T 重拟合）、ICI 图谱整合等，本次没有触碰它们的目录。
- 本机记录仓库克隆有其他会话未提交的 `TODO.md` 与日志修改，本次不在本机克隆提交，改在服务器的 `project-records` 克隆中提交。

## 执行过的步骤

1. 读计划书 T4 节、第一版运行记录与日志、TODO、STATUS；在服务器只读查看第一版目录和 R4/K15 导出。
2. 用 web-fetch 子代理读作者仓库 `tiroshlab/3ca` 的 `ITH_hallmarks/MPs_distribution/MP_distribution.R` 与 `scalop` 的 `sigScores.R`、`bin.R`、`matrix-ops.R`，核对打分和归类规则（见运行记录“方法”第 5 条）。没有读论文正文，不确定论文是否与脚本默认参数完全一致。
3. 新建运行目录，写脚本：`fit_one.R`、`make_tasks.sh`、`run_fits.sh`、`reconcile_cells.py`、`score_mp_all.py`、`run_scoring.sh`、`build_variants.py`、`run_variant_fits.sh`、`pairs_maxT.py`、`run_variant_pairs.sh`、`covlib.py`、`aggregate_refits.py`、`aggregate_variants.py`、`make_figures.py`、`pause_resume_variants.sh`。
4. 09:27 起 424 个重拟合（48 并行），13:32 完成：同种子 1、块置换 200、全节点置换 100、单元遮蔽 50、去恶性节点 K=12–15 共 4、逐节点 69。
5. 细胞对账 09:36 完成。
6. 两种方法的 41 个 MP 打分：第一次失败（见下），09:52 第二次完成，用时 836 秒。
7. 32 个方案的频率表，86 个方案拟合：09:59 开始，10:08 至 13:32 暂停，14:39 完成。
8. maxT / minP 成对检验：第一版设计 1 次，6 个方案各 1 次，10:52 完成。
9. 18:50 汇总、作图，逐张看过 4 张图。

## 关键发现

见运行记录。要点：

- 细胞差额已对平。约 1,000 个细胞的差额来自 12/07 日志的两处计算误差：3 个 AIS 样本是 25,608 个细胞而非 21,608 个；GSE182434 的 3,030 个恶性细胞被重复计入。
- “恶性节点自成模块、只有 1 条恶性–TME 边”在恶性块置换下也会出现，与随机无差别。
- 恶性 IFN/MHC-II (I) 与 Tex、与 Tfh-like CXCL13 的成对共变通过 minP 全族检验（第一版 r = 0.165、0.179），在 7 种节点定义中的 6 种里通过。模块层面的共成员依赖中等稳定的 CM02。
- 作者原文打分加作者归类规则会让 64% 的恶性细胞未归类，模块和边的变化较大。
- 第一版记录的“6 个模块与 R4 余弦 ≥ 0.9”按它自己的表应为 7 个。

## 失败尝试与修正

- **线程数打满账号进程上限（事故）**：第一次打分用 `multiprocessing.Pool(24)`，没有限制 BLAS 线程。每个工作进程约 128 个线程，账号总线程约 3,900，`ulimit -u` 为 4096。约 09:30 至 09:37 之间新 ssh 登录报 “exec request failed”，同账号其他会话的任务在这段时间可能无法 fork。
  - 处理：09:36 结束该任务；用 `run_scoring.sh`（线程上限 1）重跑，16 个工作进程，线程总数回到约 1,200。
  - 没有逐一核实其他会话的任务在这段时间是否报错，需要各会话自查。
- 两次通过 ssh 用 `pkill -f` 或 `grep` 循环结束进程时，模式也匹配到了 ssh 自身的 shell，把命令自己终止了。改为把操作写进脚本文件。
- 服务器负载在 10:08 达到 258（192 核），于是用 `SIGSTOP` 暂停 20 个变体拟合进程，主批次完成后由脚本自动 `SIGCONT`，没有丢失计算。
- minP 第一版代码把观察值与零分布放在不同计数尺度上：观察值超过全部置换值的对得到约 0 的调整 p。已改为同一计数尺度，正确值为 0.022；结果中通过的对数从 14 改为 12。
- 共成员度为 0 的对因浮点误差得到假的低 p，已加容差，这些对现在 p = 1。
- 作图脚本：`hist` 不接受 `grid` 参数；图 1 的注释压在线上，已移入标题。
- 跳板机约 10:10 起无响应，到 18:49 恢复。

## 验证

- 同种子重拟合与第一版 W 完全一致；`base24_srcz` 与第一版状态计数相差 13 个细胞（1,214,740 个中）。
- 对账：两边细胞 ID 无重复，`tme_v1` 中没有不在 `integration_v2` 的细胞，三类原因相加等于差额。
- 424 个重拟合与 86 个方案拟合的日志都没有 error，所有作者网络都成功建出。
- 4 张图逐张目检。
- 运行记录中的数字逐项对回了汇总表。

## 未验证

- 作者方法只按其公开脚本的默认参数实现，没有与论文 Methods 逐条核对，也没有在作者的示例数据上对比结果。
- 遮蔽与置换方案是本次自定的；块置换只有 200 次。
- 没有空间验证、外部队列；没有区分 IFN-γ 总量与 Tex 生态位。

## 修改的文件

- `runs/20261209_integration_v2_tumor_covarnet_robustness_v1.md`（新）
- `logs/codex/2026/2026-12-09_t4-covarnet-robustness.md`（本日志，新）
- `inventories/analysis/2026-12-09/integration_v2_tumor_covarnet_robustness_v1/`：`README.md`、`tables/`、`figures/`（新）
- `scripts/integration_v2_tumor_covarnet_robustness_v1/`：15 个脚本（新）
- `runs/20261207_integration_v2_tumor_covarnet_v1.md`：末尾追加一条 12/09 的更正和后续指引，原文未改
- `TODO.md`、`STATUS.md`：T4 条目

## 建议的下一步

1. 针对 IFN/MHC-II–Tex 区分两种解释：在单元内控制 T 细胞总量和肿瘤细胞的 IFN-γ 应答（不含 MHC-II 基因），看这对是否仍在。
2. 在空间数据上检验恶性 MHC-II 高的区域是否与 Tex/CXCL13 T 细胞相邻（计划书 T3/T4 汇合项）。
3. 计划书已把 T4 收窄到 Tex 模块，全量含恶性 CoVarNet 作为背景即可，不再扩展模块层面的分析。

## 建议的 commit message

`T4: tumour-inclusive CoVarNet robustness - node permutation, masked refits, MP-set and scoring-method sensitivity, cell reconciliation (2026-12-09)`
