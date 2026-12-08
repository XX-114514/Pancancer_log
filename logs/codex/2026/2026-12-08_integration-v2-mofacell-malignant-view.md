# 2026-12-08 integration_v2 上的 MOFAcell：恶性细胞视图

- 执行者：Claude Code（与 `2026-12-07_5m-mofacell-dialogue-env-and-trial.md` 同一会话）。
- 运行记录：[runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md](../../../runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md)。

## 用户要求

在看到 12-07 试跑的事后诊断后，用户要求按修正方案在 `integration_v2` 和 `tme_v1` 上重跑 MOFAcell。

## 开始前观察到的事实

- 服务器上已有另一会话的 `runs/20261207_tme_v1_MOFAcell_pilot_claude_v1/`：`tme_v1` 五视图主分析已完成，敏感性分析在 2026-12-08 15:22 仍在运行。其方法已包含我建议的修正（只用所有来源都有计数的基因、来源内中心化、背景基因过滤、换种子、留一来源、置换零分布）。
- 该会话的日志建议“与另一会话确认分工，避免两边各跑一遍 MOFAcell”。

## 决定

- 不重跑 `tme_v1`。本次只做 `integration_v2` 加恶性视图，并沿用试点的方法库以便结果可比。
- 只读取试点目录，未改动其中任何文件；方法库复制到本次运行目录后修改。
- 这一分工是我根据上述事实作出的，尚未经用户确认。

## 进度

- 15:5x 开始伪 bulk：4,080,633 个细胞进入六个视图（T_NK 1,450,390；malignant 1,214,740；myeloid 681,972；B_plasma 316,327；stromal 263,151；endothelial 154,053），6,462 个 单元×视图 组，99,071 个基因。恶性与 TME 标签无重叠。
