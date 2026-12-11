# 20261211_xenium_pancancer_modules_v1

[冻结方案](../methods/xenium-pancancer-modules-plan-v1-20261211.md) · [脚本](../scripts/xenium_pancancer_modules_v1/) · [结果表与图](../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/) · [任务日志](../logs/codex/2026/2026-12-11_xenium-pancancer-modules.md) · [上级计划 v2](../docs/T3_SPATIAL_DISCOVERY_PLAN_v2_20261209.md)

状态：完成（2026-12-11，WEHI）。只放汇总表，每单位和每细胞的表留在 `${SPATIAL_ROOT}/spatial_xenium/analysis/pancancer_modules_v1/`。

- 28 个队列注释完成；发现 11 个，其中 GSE311609（NSCLC）对半 ARI 0.499 < 0.50，按规则不进匹配，实际 10 个队列、7 个癌种。
- 22 个元模块在 ≥2 队列出现，10 个在 ≥3 癌种出现，归为 6 家族。
- 匹配零分布：换类平均 0.63 个、最多 4 个（p=0.002，500 次的下限）；固定实质类更严的版本平均 2.8、最多 6。即 10 个里约 3 个可能是偶然匹配，单个模块没有各自的 p。
- 余弦阈值 0.90/0.85/0.80/0.75/0.70 → 3/8/10/10/11 个。SM06、SM09 在 0.85 时不足 3 癌种。
- 成对邻近（15–50 µm，相对 200 µm 局部组成）：9 对在 7/7 癌种为正，其中跨家族 5 对：内皮–周细胞/SMC、B–CD4T、CD4T–DC、CD8T–DC、浆细胞–CD4T。
限制见方案；另：中性粒细胞标签弱（关口召回 0.66、精确 0.63（膀胱）；PDAC 作者粒细胞只有 54% 一致），SM05 慎用；T 细胞作者一致率 TNBC 70%、PDAC 63%；HCC/膀胱/黑色素瘤/SCLC 的单位不是确认的患者。

## 图

![模块组成与占比](../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig1_modules.png)

![细胞类成对邻近](../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig2_pairs.png)

![组织中的模块分布](../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/figures/fig3_maps.png)

图3为各队列淋巴模块占比最高的切片，是挑选的示例，不代表典型切片。肺癌示例里中性粒模块成片分布，可能是坏死或伪影，未核查。

## 运行环境

Slurm；conda 环境 scanpy（scikit-learn 1.7.2，numpy 1.26.4）。作业：合成 31644341；注释 31644342、31644350、31644351；标签 31644352；niche 31644353。仓库副本只把绝对路径换成 `SPATIAL_ROOT` 环境变量，并在图3标题中去掉样本编号。
