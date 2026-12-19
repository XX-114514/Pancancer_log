# v3.1 重新注释：BBKNN 平衡邻居版（atlas31_bbknn_v1）

用户于 2026-12-18 决定以 BBKNN 作为 v3.1 重新注释的整合方法。本目录把 atlas31 注释流程中的"跨单元锚点投票"一步换成批次平衡（BBKNN）邻居，其余输入、判定规则和输出格式都不变。atlas31 原有结果只读，新结果写到隔离目录 `atlas31_bbknn_v1/`。

## 改了什么，没改什么

| 环节 | atlas31（PCA） | atlas31_bbknn_v1 |
|---|---|---|
| 坐标 | 35 维 PCA（`X_integrated`） | 同一套 PCA，不重新拟合 |
| 锚点 | 77,139 个标志锚点（66 个来源） | 同一批锚点 |
| 投票邻居 | 排除本单元后最近的 25 个锚点 | 排除本单元后，每个来源取最近 2 个（共最多 132 个候选），再按距离保留最近 25 个 |
| 权重 | 1/(d+0.001) | 相同 |
| 判定规则 | `atlas31/annotate.py` | 同一规则，抽成纯函数 `bbknn_core.decide` |

邻居定义与 `atlas31/benchmark.py` 中的 BBKNN 对照方案一致（`bbknn.matrix.bbknn`，`neighbors_within_batch=2`，精确搜索，再按距离取最近的若干个）。投票只从查询细胞一侧取邻居，所以 scib31 图复核中指出的高入度枢纽节点（平均度 234，最大入度 14,555）不会影响这一步。全图谱 BBKNN 图（用于聚类和 UMAP）是后续阶段，需要单独处理枢纽问题。

## 内置检查

- `test_bbknn_core_synthetic.py`：拿向量化实现与逐细胞朴素实现对比，覆盖本单元排除、来源锚点不足 2 个、chunk 边界三种情况；容器和服务器上都已通过。
- `annotate_bbknn.py` 逐单元先用 atlas31 自己的 PCA 投票重算标签，要求 `cell_type`、`confidence`、`immune_subtype` 与 atlas31 的 `annotations.tsv.gz` 完全一致，否则中止。这一关通过，才能说明两版的差异只来自投票邻居。
- 全量运行时断言总细胞数为 4,749,576，单元顺序与 `primary_v31/accepted.tsv` 一致。

## 运行

在 v3.1 项目根目录执行（`run_stage.sh` 会设置 `PYTHONPATH=atlas31:atlas31_bbknn_v1`）：

```bash
sbatch -J bbk_pilot_proj -c 8 --mem=32G -t 01:00:00 --export=ALL,PILOT=24 -o atlas31_bbknn_v1/logs/pilot_project_%j.out atlas31_bbknn_v1/run_stage.sh project
```

```bash
sbatch -J bbk_pilot_ann -c 8 --mem=32G -t 01:00:00 --dependency=afterok:<上一步作业号> --export=ALL,PILOT=24 -o atlas31_bbknn_v1/logs/pilot_annotate_%j.out atlas31_bbknn_v1/run_stage.sh annotate
```

试点通过后去掉 `PILOT`，用 `-c 24 --mem=96G` 跑全量 `project`，再跑全量 `annotate`。全量完成后，用 scanpy 环境运行 `python atlas31_bbknn_v1/report_bbknn.py atlas31_bbknn_v1`，生成 `report/` 下的非个体汇总表。

## 输出（均在服务器，逐细胞表不入库）

- `data/NNNN/bbknn_vote.npz`：投票标签、得票份额、投票锚点覆盖的来源数、有效投票数、平均距离。
- `data/NNNN/annotations.tsv.gz`：与 atlas31 同列，另加 `neighbor_sources`、`neighbor_mean_dist`、`pca_cell_type`、`pca_neighbor`、`pca_neighbor_share`。
- `units.tsv`、`crosstab_by_source.tsv`、`neighbor_crosstab_by_source.tsv`：来源或单元级计数，不含个体信息。
- `project_receipt.json`、`annotate_receipt.json`（试点运行为 `pilot_*`）。

## 证据边界

scib31 复测中 PCA 总分第一（0.80），BBKNN 为 0.55–0.61，生物学保留较低（NMI 0.75 对 0.86），批次混合较好（iLISI 0.39–0.47 对 0.06）。选用 BBKNN 是用户的方案决定，不是基准测试得出的结论。两版标签的差异需要结合标志表达和来源组成复核，不能当作哪一版更准确的证据。
