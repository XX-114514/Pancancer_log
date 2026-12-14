# 论文 UMAP 主图与整合方法 scIB 对比（2026-12-14）

## 1. UMAP 绘制方式与预印本一致性核对

核对脚本是 `code/verify_umap.py`，结果见 `verify_umap.json`。该脚本在服务器上直接读取冻结的 zarr，逐元素比对：

| 核对项 | 结果 |
|---|---|
| 图 a/b（整合图谱）坐标 = `integration_v2.zarr` `obsm/X_umap`（4,720,931 个细胞） | 完全相等 |
| 图 c/d（TME 参考图谱）坐标 = `tme_v1.zarr` `obsm/X_umap`（3,347,659 个细胞） | 完全相等 |
| 预印本 `atlas_embedding_PRIVATE.npz` 的 xy = `tme_v1 X_umap[native_rows]` | 完全相等，最大差值为 0 |
| 44 个 identity 的标签：节点名和每个细胞的节点编码都与预印本 npz 一致 | 一致（1,974,309 个细胞） |
| **identity 编号 1–44 与预印本一致** | **v4 中不一致（27 个编号错位），v5 已修正**，`render.py` 中加了断言 |
| benchmark 中 Harmony 列的 UMAP = integration_v2 `X_umap` | 完全相等 |
| benchmark 的 `X_harmony` / `X_pca` = zarr 中的 `X_pca_harmony` / `X_pca`（抽查 20 万行） | 一致 |
| benchmark 与主图使用的 lineage、source、cancer 注释 | 逐细胞一致 |

- 嵌入来源：
  - integration_v2：Harmony（batch=source，theta 2，lambda 1，max_iter 20），基于 50 个未缩放的 PC。
  - tme_v1：Harmony（source，theta 2，lambda 1）。
  - 两者都直接读取已存的 UMAP，没有重新拟合，也没有降采样。
- 与预印本绘图方式的差别只在样式，坐标完全相同：
  - 色板换成新的 `paper_palette`。
  - 点的大小和透明度不同：预印本用 s=0.12、alpha=0.7。
  - 随机绘制顺序：预印本种子为 20261120，这里为 20261213。
  - c/d 图把 TME 中未进入 44 类的细胞画成灰色底图；预印本只画了那 1,974,309 个细胞。

## 2. 文件
- `figures/`：主图 v5（600 dpi）。
  - `Figure_UMAP_composite`：a–d 组合图。
  - 4 张单独面板。
  - `Palette_sheet`：色板说明页。
- `benchmark/`：整合方法对比。
  - `Integration_methods_UMAP.png`：5 种方法 × 3 种着色，每张面板都是全部 4,720,931 个细胞。
  - `Integration_scIB_summary`：scIB 汇总图。
  - `scib/*.tsv`：数值结果。
- `code/`：核心绘图与评测代码。

## 3. 整合方法 scIB 结论

| 标签 | 评测 | Harmony | 第二名 | 未整合 PCA |
|---|---|---|---|---|
| 8 个 lineage | Benchmarker | **0.67** | ComBat 0.63 | 0.59 |
| 44 个 identity | Benchmarker | **0.57** | ComBat / scVI 0.54 | 0.48 |
| 8 个 lineage | 图层面（含 BBKNN，k=69） | **0.70** | BBKNN 0.65 | 0.63 |
| 44 个 identity | 图层面（含 BBKNN） | **0.66** | BBKNN / scVI 0.65 | 0.58 |

- 打分子集为 152,409 个细胞，覆盖 70 个 source，使用 scib-metrics 0.5.6。
- 需要说明的局限：
  - R4 标签本身来自基于 Harmony 的 tme_v1，生物保守类指标可能偏向 Harmony。
  - scVI 用原始 counts，其他方法用 decontX 后的 log1p 值。
  - BBKNN 只参加图层面评测，而且它的全量图断成 3 个连通分量，图中把这些分量平铺展示。
  - Scanorama 没有安装，未纳入。

## 4. 服务器路径
- `/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107/umap_palette_20261213/render_v5/`
- `/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107/integration_benchmark_20261213/`

## 5. 复现
```bash
python code/extract.py <工作目录>/data          # 读取冻结坐标和标签，写出私有 npz（只留在服务器）
python code/render.py <工作目录>/data render_v5 all
python code/plot_benchmark.py all                # 需先跑完 integration_benchmark 的 submit.sh 流程
python code/verify_umap.py > verify_umap.json
```
