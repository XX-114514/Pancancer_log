# 2026-12-08 血管生态位空间检验：肾癌 Xenium 上的分型关口、H1、H2

[运行记录](../../../runs/20261208_vascular_niche_spatial_v1.md) · [检验计划](../../../methods/vascular-niche-spatial-test-plan-v1-20261208.md) · [结果表与图](../../../inventories/analysis/2026-12-08/vascular_niche_spatial_v1/) · [脚本](../../../scripts/vascular_niche_spatial_v1/)

时间为服务器时钟（UTC+8）；UTC 记为 unknown。

## 用户要求

“开始空间检验”：执行检验计划的第 1–2 步（肾癌 Xenium 分型关口，H1、H2）。

## 开始前的状态

检验计划 v1 已写定并推送（提交 `784a314`），尚未执行。肾癌 Xenium 对象在盘，无作者注释。

## 执行过的步骤

1. 读对象结构：42 张切片各为连续行块；中位转录本数 34–1,776，差异很大。
2. 核对面板内可用的各类标记基因。
3. 写 `sp_typing.py`，在两张切片（一张核心、一张交界）上试跑，查看类内 / 类外主标记检出率和三个生态位基因的计数分布。
4. 把阳性阈值、切片纳入标准、置换方案、主读数写入运行目录的 README。**此时没有计算过任何邻域统计量。**
5. 全量分型 42 张切片。
6. `sp_h1h2.py`：以 ESM1⁺ / ESM1⁻ 内皮为中心，50 和 100 µm 内各类细胞计数；三种分层方案各 1,000 次置换；患者和队列汇总。
7. H1 否证后按计划做回退分析：以 FOLR2⁺ / FOLR2⁻ 巨噬为中心，同一脚本加 `mac` 参数。
8. `sp_fig.py` 作图。

## 关键发现

见运行记录。H1 否证（FOLR2⁺ 巨噬 0.97，3 / 9 名患者为多）；H2 在主数据集得到支持（T 细胞 0.96，7 / 9 为少，p=0.001），未重复。

## 对计划的偏离（都在看结果前决定，除最后一条）

- 置换分层加入了细胞测序深度上下半。
- H2 的匹配用 200 µm 方块限制置换实现，没有显式计算到肿瘤边界的距离；另做了按肿瘤细胞占比分层的敏感性分析。
- 计划写“10 名患者中至少 8 名”，实际纳入 9 名（ICB 后那名未达切片纳入标准）。
- 队列统计量用“切片对数比减去该切片置换期望”。运行目录 README 冻结时写的是对数比本身；减去置换期望是写脚本时定的，早于看到结果，但晚于 README。两种读数都在结果表里（`cohort_excess_logratio` 与 `raw_logratio_patient_mean`），方向一致。

## 失败尝试与修正

- 置换随机种子第一版用了 Python 的 `hash()`，每个进程不同，不可复现；改为 `zlib.crc32`。H1 / H2 的结果是改后的版本。
- 取图时到服务器的连接中断一次，重试。

## 验证

- 分型关口在全部切片上对四个用到的类通过（一张切片髓系 CD163 为 0.24，低于 0.30）。
- 阈值敏感性（ESM1 ≥ 2 对 < 2）和三种分层方案下，H1、H2 的方向一致。
- 回退分析里 FOLR2⁺ 巨噬彼此成簇（1.70，10 / 10），是分型和邻域计算可用的一个内部对照。

## 未验证

- 没有参考映射或作者注释对照分型；未分型细胞 28%–82%。
- 没有在第二个数据集重复 H2。
- H3–H6 未做。
- 图只在生成后检查了一次。

## 修改的文件

- `runs/20261208_vascular_niche_spatial_v1.md`
- `logs/codex/2026/2026-12-08_vascular-niche-spatial-h1-h2.md`（本日志）
- `inventories/analysis/2026-12-08/vascular_niche_spatial_v1/`：`README.md`、队列级结果表、分型参数、图
- `scripts/vascular_niche_spatial_v1/`：`sp_typing.py`、`sp_h1h2.py`、`sp_fig.py`

检验计划 v1 没有改动。

## 建议的下一步

在黑色素瘤 Xenium 上重复 H2；核对三阴乳腺癌 Xenium 面板。

## 建议的 commit message

`records: spatial test of the vascular niche on RCC Xenium - H1 falsified, H2 supported in the primary dataset (2026-12-08)`
