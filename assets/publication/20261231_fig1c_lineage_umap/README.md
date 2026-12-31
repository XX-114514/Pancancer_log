# Figure 1C 风格的谱系 UMAP：Atlas31 与 ICI（2026-12-31）

![ICI T/NK 两版对比](ICI/04_T_NK/T_NK_comparison.png)

共 19 个面板，每个面板有 `umap`、`umap_notitle`、`legend`、`combined` 四种版式，各存 PDF、SVG、PNG（600 dpi），文字可编辑。

| 目录 | 内容 |
|---|---|
| `Atlas/` | 10 个 group 各一张，按 5 个谱系归档；另有 T/NK、髓系、B/浆细胞的合并版 `*_merged_*`；注释为 Atlas31 L4 v1.4 |
| `ICI/` | 5 个谱系；T/NK 有两版：`T_NK_*` 与 `T_NK_matched_*`；注释为 ICI atlas v2 L4 v1 |
| `source_data/` | 状态映射表、各面板汇总表、运行凭据、输出检查结果；均为汇总，无患者行或细胞坐标 |
| `palettes/` | 编号与颜色 |
| `scripts/` | 拟合、映射、绘图和检查代码 |
| `QC/QC_report.md` | 参数、细胞数、检查结果和已知局限 |

## ICI T/NK 两版的区别
- `T_NK_*`：Stage-6 阶段已存的 UMAP。发布标签后来是在另一个 latent 中定的，所以同类细胞在图上较散。
- `T_NK_matched_*`：在定标签所用的 latent 中新拟合，标签、编号和颜色不变。
- 15 个近邻中同标签的比例分别为 0.42 和 0.60，随机期望均为 0.08。标签本来就定义在后一个 latent 中，数值更高在预期之内，**不能当作标签的独立验证**。

## Atlas 合并版
![Atlas T/NK 合并版](Atlas/04_T_NK/T_NK_merged_umap.png)

- 每个谱系新拟合一张 UMAP，画出全部准入细胞：T/NK 1,165,370，髓系 560,705，B/浆细胞 303,366。编号和颜色与分 group 的图一致。
- 标签是在各 group 内部定的，合并后细分状态混杂更多（T/NK 同标签近邻比例 0.45，分 group 图为 0.55–0.85）。看细分状态用分 group 的图，看群间关系用合并版。
- 合并版中有些颜色接近，请以编号为准。

## 读图时注意
- Atlas 的 10 张分 group 图是各自独立的嵌入，不能跨图比较距离。
- 部分面板只画了子样本；映射表中的细胞数和患者数按全部准入细胞统计。
- 两个队列只共用 12 个编号，T/NK 没有共用编号。共用标准是看过标签迁移表之后定的。
- ICI 肥大细胞和未准入的簇没有画出。

## 复现
脚本中的路径由环境变量给出：`PANCANCER_ROOT`、`PANCANCER_DATA1_ROOT`、`RUN_ROOT`，入口为 `scripts/run.sh`。公开副本只替换了路径，替换后的脚本通过了语法检查，没有重新运行。
