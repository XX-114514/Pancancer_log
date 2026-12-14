# 主图重绘 · 2026-12-15

承接 `2026-12-15_press-conference-revision.md` 的正文改写与 `docs/FIGURE_DESIGN_PLAN_20261215.md` 的视觉方案，本次只重绘六张主图，并把绘图代码入库。

## 事实

- 基线：`origin/main` 的 `935d966f`。改动文件：
  - `assets/publication/six-figures/Fig1.png` … `Fig6.png`（全部重出）
  - `assets/publication/six-figures/code/`（新增：`style.py`、`cluster.py`、`fig1.py`–`fig6.py`）
  - `assets/publication/six-figures/panels/`（新增三张沿用的栅格面板）
  - `assets/publication/six-figures/README.md`（新增 Rendering 一节）
  - `README.md` / `README.zh-CN.md`：各 7 处图注替换，其余正文未动。
- 全部数据来自本目录自带的表：`W.csv`、`enrich.csv`、`modules.tsv`、`edges.csv`、`corr.csv`、`remodel.csv`、`partners.tsv`、`axes.csv`、`adjacency.tsv`、`profiles.tsv`，以及 `preprint-v4/Table_S2_source_registry.tsv`、`Table_S3_Figure1_identity_number_key.tsv`。
- 未改变任何数值、模型、注释、检验家族或合格子集。图中出现的每一个数字都能在上述表中查到，或与正文现有句子一致（图 4 的 5.90 / 3.41 / 0.77，图 5 c 的四个端点）。
- 可复现：从 `code/` 目录运行各脚本，输出与入库的 PNG 逐字节一致（已核对六张）。

### 视觉系统（style.py）

- 双色语义轴：免疫 `#0E8A7D`，血管 `#D1543A`，其余中性灰。
- 尺度刻度条 `contact 10 µm — region 200 µm — gradient 200 µm+`，图 4 高亮 region，图 5 高亮 contact，图 6 高亮 gradient。
- 五级字号、统一外边距（0.052 / 0.978）、画布宽度仍为 2730 px（200 dpi）。

### 逐图

| 图 | 新做 | 沿用栅格 |
|---|---|---|
| 1 | a Sankey（72 来源 → 28 癌种标签，带引线标签）、b 三段漏斗 | c–f 四幅 UMAP 与身份图例（`panels/Fig1_cf_umaps.png`，面板字母由 a–d 重标为 c–f） |
| 2 | 全部四个面板；a 加谱系色带并框出 9/11/16/35/43 列；d 放大并标 r | — |
| 3 | 全部；a 加树状图并改名 Treg / Tph-like / Tex；c 由两点改为 12 条载荷全谱 | — |
| 4 | c 图例重绘（Helper-like CD4 → Tph-like CD4）、d、e | a–b 结直肠 200 µm 视野（`panels/Fig4_ab_field_maps.png`） |
| 5 | 全部；a 降序并加 15–50 µm 环带刻度；d 点面积随单元数 | — |
| 6 | a（相对 5 µm 的变化，升为主面板）、b（三个各自 y 轴的小多图） | c–e 三张瓦片视野（`panels/Fig6_cde_tile_fields.png`） |

## 解读

- 把图 6 的"相对 5 µm 变化"升为 a、绝对曲线拆成三个各自 y 轴的小多图，是为了让三个平台可比的那一张先被看到；原来共轴的绝对曲线让 ccRCC 的高基线主导画面，恰好诱导图注要求读者不要做的跨平台比较。
- 图 3 c 改为展示全部 12 条载荷，是因为"Treg 与 Tph 样是该因子最高的两条"比两个孤立的点更能支撑正文的说法，且数据本来就在 `remodel.csv` 里。
- 图 2 三张热图改为同一套灰阶，颜色只留给两条主线与面板 d 的两条高亮边。

## 待确认

- **图 3a 的树状图是本次用 `cluster.py`（1 − r 上的平均连锁）现算的**，不是论文那次聚类运行的输出。它把 Tex–Tph 样–Treg 分在一支，与正文"k = 3–5 时聚在一起"一致，但严格说是另一次计算。图注已写明这一点；若要以正文的冻结聚类结果出图，需在受控环境重跑。
- 沿用的三组栅格面板仍是 12-14 的渲染，字体与新图略有差别；若要全图统一，需在受控环境用同一套 `style.py` 重出 UMAP 与瓦片图。
- 图 6 c–e 仍共用一个色标（方案建议改为平台内标准化），因瓦片原始数据不在库内，本次未改。
- 两份 PDF（`Atlas-EN-web.pdf` / `Atlas-ZH-web.pdf`）仍是 12-14 版本，未随本次正文与图重排。
