# 20261208_integration_v2_MOFAcell_malignant_view_v1

[任务日志](../logs/codex/2026/2026-12-08_integration-v2-mofacell-malignant-view.md)

状态：运行中（2026-12-08，服务器时钟 UTC+8）。

问题：`tme_v1` 上的 MOFAcell 试点（[日志](../logs/codex/2026/2026-12-07_next-phase-plan-and-mofacell-pilot.md)）只含五个 TME 谱系。把恶性细胞作为第六个视图后，是否存在恶性视图与 TME 视图共享的共变因子。

运行目录：`${PANCANCER_ROOT}/Project_v5/runs/20261208_integration_v2_MOFAcell_malignant_view_v1/`。

## 输入

- `integration_v2.zarr`：4,720,931 细胞，72 来源；层 `decontx`（主）、`counts`（敏感性）。
- TME 五视图沿用试点定义（`tme_v1` 的 `compartment` 与 `covarnet_v1_include`），2,865,893 细胞，与试点细胞数相同。
- 恶性视图：`malignancy_v1` 判为 malignant 的 1,214,740 个细胞。

## 方法

沿用试点的 `mofacell_lib.py` 与 `02_fit_eval.py`，唯一改动是视图列表增加 `malignant`。判定规则在运行前写入运行目录的 `PLAN.md`：与试点相同的五条通过标准；“恶性–TME 耦合因子”另要求恶性视图与至少一个 TME 视图的解释方差都不低于 1%。

关联检验只用来源内置换 p；不解释模型标准误或 Wald 统计量。

## 结果

待补。
