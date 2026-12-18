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

尚无全量结果。全量复测 full318 显示，BBKNN 邻居在局限于少数来源的谱系上纯度崩溃，试点在方案复议前暂停，见 [ADR-0005 补充](../decisions/ADR-0005-v31-reannotation-bbknn.md)。
