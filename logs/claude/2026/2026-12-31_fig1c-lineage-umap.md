# Figure 1C 风格谱系 UMAP：绘制、检查与上传

时间：2026-12-31（UTC+8）。基础提交 `1e89aeec`。用户要求：按参考论文 Fig. 1C 的样式画 Atlas 与 ICI 各谱系 UMAP；Atlas 先按已有的 10 个 group 画；补画匹配 latent 的 ICI T/NK 版本作对比；全部上传 GitHub。

**读过**：GUARDRAILS 主清单；annotation、publishing 卡片；Atlas31 L4 v1.4 发布说明。

**做了**：
- 用已存坐标画 15 个面板，未重新聚类，未改标签。
- ICI T/NK 另在定标签所用的 25 维 latent 中拟合一版 UMAP（60 万细胞，k 15，min_dist 0.3，种子 20261231）。
- 结果、映射表、代码和 QC 见 [发布目录](../../../assets/publication/20261231_fig1c_lineage_umap/README.md)。
- 在 annotation 卡片新增 G-62。

**验证**：16 个面板全部通过 12 项输出检查。首轮 15 个面板的编号被导出为轮廓而非文字，修正后重画通过。ICI T/NK 同标签近邻比例：Stage-6 为 0.42，匹配 latent 为 0.60，随机期望 0.08。

**未验证**：匹配版只跑了一个种子；公开副本的脚本替换路径后未重跑；并非每张图都在 600 dpi 下人工看过；Atlas 合并谱系的拟合已完成，但未绘制、未审阅。

**下一步**：由用户选定主图采用哪一版 ICI T/NK。
