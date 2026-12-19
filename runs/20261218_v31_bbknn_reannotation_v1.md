# v3.1 重新注释 BBKNN 版（atlas31_bbknn_v1）

- 状态：**试点完成**（Slurm 28750、28751，2026-12-18）；全量尚未提交
- 决定依据：[ADR-0005](../decisions/ADR-0005-v31-reannotation-bbknn.md)
- 代码：[scripts/preannotation_v31_bbknn_v1](../scripts/preannotation_v31_bbknn_v1/README.md)

## 环境与输入（已观察）

- 服务器：单节点 Slurm（`master` 分区，192 CPU，约 990 GB 内存，1 GPU）；`/data1` 已用 99%，剩约 511 GB（2026-12-18 约 08:50，服务器本地时间 UTC+8）。
- 环境：`scanpy` conda 环境，scanpy 1.11.5，bbknn 1.6.0，pynndescent/annoy/igraph/leidenalg 可用，faiss/rapids 不可用。
- 输入：v3.1 项目根目录下 `atlas31/reference.npz`（85,517 参考细胞，其中 77,139 个标志锚点，66 个来源，每来源锚点 154–1,549 个），`atlas31/data/NNNN/{pc.npy,calls.npz,qc.tsv.gz,integrated.npz,annotations.tsv.gz}`，均只读。`atlas31/choice` = PCA。
- 输出目录：`atlas31_bbknn_v1/`（2026-12-18 09:01 新建，权限 700）。部署后 5 个脚本的 SHA-256 与仓库版本一致：

| 文件 | SHA-256 |
|---|---|
| bbknn_core.py | bf8fe57446e265d294e0679e5b58e67489bf7548b026b5edea051a501841d8b0 |
| project_bbknn.py | 96662a5ae47606cf37de74555f701eaf0534dbb11e48cf95a4192b70655d239e |
| annotate_bbknn.py | c440b704dfa5859e07415f7ade49c861e63a167d5f1b0e95dd71dac8d30dc6a7 |
| run_stage.sh | 27a4205a15ab28418b17aa774eb965d6a03f45f849b05db22c2af3972bd6cef3 |
| test_bbknn_core_synthetic.py | 0a76e4d70d106c559767b9966fa048d16b92fdf74b925acff764e8700a49c103 |

- 合成测试：容器（numpy 2.5.3）与服务器 scanpy 环境中均为 `PASS synthetic bbknn_core`。

## 计划步骤

1. 试点：`PILOT=24`，`project` 后接 `annotate`（8 核，32 GB，1 小时）。验收：PCA 规则回归检查逐单元通过；记录耗时，并估算全量时间。
2. 全量 `project`（24 核，96 GB）→ 全量 `annotate`。验收：4,749,576 个细胞，1,139 个单元，回归检查全部通过。
3. 汇总：PCA 与 BBKNN 两版按谱系和来源的交叉表、Unknown 和 high 置信度的变化、投票来源多样性；只取回非个体汇总表。
4. 后续阶段（另行设计）：全图谱 BBKNN 图，用于 Leiden 和 UMAP，需先处理高入度枢纽。

## 结果

### 试点（PILOT=24）

- 28750 project：COMPLETED，21 秒；28751 annotate：COMPLETED，2 秒，退出码均为 0。
- 29,568 个细胞，24 个单元（来自 GSE125449、GSE256326 两个来源）；PCA 规则回归检查 24/24 通过；BBKNN 与 PCA 标签一致率 99.23%（228 个细胞改变）。
- Hepatocyte 的邻居得票份额从 0.970 降到 0.558，最终 12/258 改为 Unknown；免疫和内皮谱系基本不变。
- 试点只覆盖 2 个来源，不能代表组织特异谱系的整体影响。

### 全量（2026-12-19）

- 28752 `bbk_full_proj`：COMPLETED，退出码 0。开始 08:11:17，结束 08:24:15（UTC+8；UTC 00:11:17–00:24:15），用时 12 分 58 秒。
- 28753 `bbk_full_ann`：COMPLETED，退出码 0。08:24:17–08:24:41（UTC+8），用时 24 秒。
- `project_receipt.json`：PASS。4,749,576 个细胞，1,139 个单元；77,139 个锚点，来自 66 个来源；每来源取 2 个，k=25；投票者不足 25 的细胞数为 0；按单元加权的平均投票来源数为 15.97。
- `annotate_receipt.json`：PASS。PCA 规则回归检查 1,139/1,139 个单元通过。标签一致率 0.9763（4,637,058 个细胞），邻居投票一致率 0.9524；Unknown 从 521,670 增至 598,124；high 置信度细胞从 3,638,419 降至 3,523,186。
- 汇总：`report_bbknn.py`（SHA-256 bbc8c4b2…，与仓库一致）于 08:47（UTC+8）在服务器上运行，只读两张来源级交叉表，写出 `report/` 下 4 张表：

| 文件 | SHA-256 |
|---|---|
| lineage_summary.tsv | 3834a5493f7eaebffef9c01bf5178d597ddd7219b248dff40b8c765ee6c2fe22 |
| neighbor_summary.tsv | b7441617cb97999c1e552ea8d0527a59a044f1a3f148e482093f618eabc0d298 |
| source_lineage.tsv | a5d5dbc45d3d5478fa05fe64a4458c65fbf33538fb0687bce51a568c15c43e4c |
| transitions.tsv | ad833488128c711eb3a39b5718de3e0ae2fda6f2a1de0ecc894bf4a8f626d3ee |

**按谱系的结果**（"保留"指 BBKNN 版本与 PCA 版本标签相同；"邻居一致"指单看邻居投票时，BBKNN 与 PCA 给出同一标签的比例）：

| 谱系 | PCA 细胞数 | 来源数 | 保留比例 | 改为 Unknown | 由 Unknown 获得 | 净变化 | 邻居一致 |
|---|---|---|---|---|---|---|---|
| Glial | 86,385 | 9 | 0.541 | 39,664 | 27 | −45.9% | 0.532 |
| Neuroendocrine | 40,616 | 19 | 0.617 | 15,557 | 1,024 | −35.8% | 0.014 |
| Hepatocyte | 26,941 | 16 | 0.875 | 3,378 | 80 | −12.2% | 0.473 |
| Mesothelial | 102 | 8 | 0.922 | 8 | 7 | −1.0% | 0.000 |
| Melanocytic | 216,183 | 14 | 0.949 | 11,091 | 27 | −5.1% | 0.918 |
| Epithelial | 986,559 | 63 | 0.995 | 5,222 | 4,238 | −0.1% | 0.997 |
| Neutrophil | 162 | 20 | 0.451 | 89 | 83 | −3.7% | 0.000 |
| NK | 106,193 | 65 | 0.961 | 4,113 | 2,242 | −1.8% | 0.874 |
| Fibroblast | 250,250 | 66 | 0.976 | 6,054 | 1,489 | −1.8% | 0.929 |
| T | 1,259,764 | 66 | 0.999 | 1,739 | 2,410 | +0.05% | 0.994 |
| Macrophage | 439,652 | 66 | 0.994 | 2,848 | 1,727 | −0.3% | 0.976 |
| B | 212,450 | 65 | 0.999 | 240 | 116 | −0.06% | 0.996 |
| Endothelial | 138,454 | 66 | 0.999 | 117 | 181 | +0.05% | 0.999 |

其余谱系（Monocyte、Plasma、Pericyte_SMC、Mast、pDC、DC、Erythroid、Platelet）保留比例 0.971–0.999。**没有任何细胞从一个已知谱系改判到另一个已知谱系**：所有改变都是"已知谱系 ↔ Unknown"，因为判定规则要求标志证据和邻居投票一致。

**集中在少数来源的谱系损失最大**（来源级汇总，只列 ≥50 个细胞的来源）：
- Glial：GSE182109 保留 0.553（71,037 个细胞），GSE173278 保留 0.465（14,648 个）；GSE131907 保留 0.956（675 个）。
- Neuroendocrine：GSE256136 保留 0.607（38,559 个）；GSE139829 保留 0.459（135 个）。
- Hepatocyte：GSE149614 保留 0.809（15,580 个）；GSE299340 保留 0.988（8,763 个）。
- Melanocytic：7 个来源保留 0.866–0.991。

**解读**（推断）：BBKNN 投票每个来源最多提供 2 个候选。一个谱系的锚点若只来自少数几个来源，25 个投票者中最多只有约 2×来源数个同类，得票份额被结构性地压到阈值以下。Glial 的细胞集中在 2 个来源，所以损失最大；Melanocytic 虽然只在 14 个来源出现，但锚点分布较广，基本保住。这与 full318 中按全量 BBKNN 图测得的邻居纯度下降方向一致，但幅度较小，因为本方案只改投票、不改标志证据，而且按距离保留最近 25 个。

（以下为 12-18 原记录，保留）尚无全量结果。全量复测 full318 显示，BBKNN 邻居在局限于少数来源的谱系上纯度崩溃，试点在方案复议前暂停，见 [ADR-0005 补充](../decisions/ADR-0005-v31-reannotation-bbknn.md)。
