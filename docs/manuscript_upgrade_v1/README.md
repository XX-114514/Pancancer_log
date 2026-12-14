# 升级稿工作文档（v1 草稿，2026-12-14）

**这不是预印本版本。** 这是 bioRxiv 预印本 v3 之后那篇升级稿的文字草稿与图件规划，没有任何已渲染图件，也没有装配好的稿件。放在这里是为了让数字、口径与图件要求有一处可追溯的记录。

## 内容

| 文件 | 说明 |
|---|---|
| `OUTLINE.md` | 提纲 v2：定位、标题候选、摘要、Fig. 1–8 与补图、七条讨论边界、方法增量、数据与代码可得性、阻塞项 |
| `RESULTS_FIG1-3.md` | Fig. 1–3 结果段英文草稿、图注、数字核对表、两段方法 |
| `RESULTS_FIG4-8.md` | Fig. 4–8 结果段英文草稿、图注、13 行核对表 |
| `INTRO_DISCUSSION.md` | Introduction 五段、Discussion 七段、与结果段的衔接检查 |
| `FIGURES.md` | **图件清单**：每个面板的源数据位置、可得性与渲染要求 |
| `FIG3B_SOURCES.md` | Fig. 3b 源数据定位与核验，含四处提纲更正（重拟合匹配 0.975 非 0.93、基因清单归属、F9↔F10 仅 0.46、F9 的 T/NK 载荷里 FOXP3 与 CXCL13 并存） |

## 源数据

图源数据表随本次提交入库于 `inventories/analysis/2026-12-13/T415|T416|T417/`，对应运行记录 `runs/20261213_T415.md`、`T416`、`T417`，脚本 `scripts/T4_trajectory/T41*_20261213/`。
Fig. 8 的源数据在 `inventories/analysis/2026-12-10/T5_...`、`2026-12-11/`、`2026-12-12/` 下，先前已入库。

## 未定事项

1. **本稿是另起一篇，还是 bioRxiv 第 2 版** —— 未定。`OUTLINE.md` 第 0 节两案并列。
2. ~~Fig. 3b 源数据在受控环境内~~ —— **已解除**：源数据一直在本库 `inventories/analysis/2026-12-09/` 下（`integration_v2_MOFAcell_malignant_view_v1`、`F9_spatial_TNBC_v1`、`F9_spatial_replication_RCC_MEL_v1`），核验与四处更正见 `FIG3B_SOURCES.md`。**仍缺 3a** 的 tme_v1 侧 F10 逐来源表，在科研服务器上。
3. 新论文的作者贡献、基金与利益冲突声明未落。

## 两处口径陷阱

写作或作图前必读，本版各踩过一次：

- **伙伴对比有四个不同的估计量。** 本文主量是偏相关差 0.579（`T415/intervals.tsv` 的 `II_partial_diff`，条件化于 Tex）。系数标度的 0.602 → 0.240（`T417/blocks.tsv`）是另一个量，**不与主量连成一条衰减曲线**。`T415/contrast.tsv` 的 0.461 未条件化于 Tex，全篇不用。
- **`edges.tsv` 是主模型，`refit_edges.tsv` 是去标记重训**，同名同形、仅靠文件名区分。precursorIn–Tph 只在重训里获得支持（−0.282, q 0.0174），主模型未获支持（−0.176, q 0.180）—— 只在稳健性检查里出现的结果分量更轻，不更重。
