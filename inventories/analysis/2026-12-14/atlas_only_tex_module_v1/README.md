# Fig. 5f–5g 源数据与绘图脚本（2026-12-14）

整合工作稿 Fig. 5 新增两个面板的图源数据，全部由运行
`20261214_atlas_only_tex_module_discovery_v1` 的结果导出，无细胞级数据、无患者行。

| 文件 | 内容 |
|---|---|
| `atlas_param_edges.tsv` | 三对状态在四种参数化下的 Pearson r（室内比例 / CLR × 是否按来源中心化），6 位小数 |
| `atlas_corr_matrix.tsv` | 579 个采样单位、按来源中心化的 CLR 坐标上 12 种 T/NK 身份的相关矩阵，用于画聚类树 |
| `atlas_cocluster.tsv` | 四簇切分下三对状态的来源层面自助共簇频率 |
| `atlas_designs.tsv` | 三个设计 × 三个 k 的聚类判定，并记录 Tex 所在簇的其他成员 |
| `draw_param.py` | 绘图脚本，输出 `figures/param-recovery.pdf`，宽 500 pt，用 matplotlib（非 ReportLab） |

## 由这批数据纠正的一处正文说法

`atlas_designs.tsv` 的 `tex_cluster_partners` 一列显示：Tex 脱离三元组后的去向
**两个敏感性设计并不相同**——全组织设计（k=4、5）里它与 `CD8T_Tem_GZMK` 同簇，
而门槛加倍设计（k=5）里它与 `CD4T_prolif_MKI67`、`CD8T_prolif_MKI67` 同簇。
先前正文把两者都写成"转投 GZMK⁺ 效应记忆 CD8⁺ T 细胞"，已按此表改正（中英文同步）。
这是画图时核对源数据才发现的。

另记：`discovery.json` 里 `E1c_Treg_Tph_given_Tex` 为空字典，偏相关 0.350 与自助区间
[0.234, 0.459] 来自该运行的另一步，记录在 `runs/20261214_atlas_only_tex_module_discovery_v1.md`。

## 复现

```
python3 draw_param.py <稿件目录>
```

需要 `data/` 下的四个表与 `paper_palette.json`；输出写入 `figures/param-recovery.pdf`。
本机 conda base 有 matplotlib，无 ReportLab，pip 走代理握手失败，故未沿用 `draw.py` 的 ReportLab 路线。
