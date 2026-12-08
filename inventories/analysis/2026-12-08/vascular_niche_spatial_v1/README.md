# 血管生态位空间检验（肾癌 Xenium）：结果表与图

[运行记录](../../../../runs/20261208_vascular_niche_spatial_v1.md) · [检验计划](../../../../methods/vascular-niche-spatial-test-plan-v1-20261208.md) · [脚本](../../../../scripts/vascular_niche_spatial_v1/) · [任务日志](../../../../logs/codex/2026/2026-12-08_vascular-niche-spatial-h1-h2.md)

只有队列级汇总；没有切片级、患者级或细胞级的行。

| 文件 | 内容 |
|---|---|
| `fig_spatial_H1_H2_RCC_Xenium.png` / `.pdf` | a ESM1⁺ 对 ESM1⁻ 内皮的 50 µm 邻域；b FOLR2⁺ 对 FOLR2⁻ 巨噬的 50 µm 邻域。灰点为患者，菱形为队列均值 |
| `cohort_stats_ESM1_centres.tsv` | H1 / H2：对比 × 分层方案 × 邻居 × 半径 × 子集的队列统计 |
| `cohort_stats_FOLR2_centres.tsv` | 回退分析：以巨噬为中心的同一套统计 |
| `cohort_stats_ESM1_centres_melanoma.tsv` | H2 在黑色素瘤 Xenium（GSE316387）上的重复；这里的 `n_patients` 是区域数，不是患者数 |
| `cohort_stats_ESM1_centres_tnbc_min30.tsv` | H2 在三阴乳腺癌 Xenium（GSE348499）上的重复，纳入门槛为每类内皮 ≥ 30（偏离冻结的 ≥ 200，看结果前声明）；只含 `all_patients` 子集 |
| `typing_params.json` | 分型的标记基因和阈值 |
| `typing_params_tnbc.json` | 乳腺数据分型的标记基因和阈值 |

列说明：`fold` 是相对切片内置换期望的倍数（`exp(cohort_excess_logratio)`）；`raw_logratio_patient_mean` 是未减置换期望的对数比；`patients_positive / negative` 是患者方向；`perm_p` 是置换 p，1,000 次，下限 0.001。主结果是 `contrast=ESM1_ge3_vs_0`、`scheme=tile_x_depth`、`radius=50`、`subset=all_patients`。
