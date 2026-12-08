# 20261209_spatial_tierB_TNBC_pilot_v1

[冻结方案](../methods/spatial-tierB-TNBC-pilot-plan-v1-20261209.md) · [脚本](../scripts/spatial_tierB_TNBC_pilot_v1/) · [任务日志](../logs/codex/2026/2026-12-09_spatial-tierB-TNBC-pilot.md) · [上级计划 v2](../docs/T3_SPATIAL_DISCOVERY_PLAN_v2_20261209.md) · [S0 运行记录](20261208_spatial_reference_annotation_S0_v1.md)

状态：运行中。结果：待补。

问题：T3 层 B 试点。在三阴乳腺癌 Xenium 5K 队列（GSE348499，44 名治疗前患者）内部，用泛癌参考标签注释细胞，检查与作者粗类标签是否一致；一致才继续做队列内的邻域（niche）发现，并检验单细胞得到的 CM 成员在组织里是否更相邻。不与其他空间数据集合并。

运行目录：`${PANCANCER_ROOT}/Project_v5/runs/20261209_spatial_tierB_TNBC_pilot_v1/`。目录名按用户所在时区的日期；服务器时钟此时仍是 12 月 8 日。

## 输入（只读）

- GSE348499 合并对象（3,251,882 细胞；25 pCR，19 RD）。
- S0 运行目录的参考矩阵和三阴乳腺癌面板的关口结果。
- R4/K15 CoVarNet 的模块成员表（30 个节点有 CM 归属）。

## 方法

见冻结方案。方案与五个脚本的 sha256 于 2026-12-08T14:01:25Z 记入运行目录 `logs/plan_frozen_sha256.txt`，早于读取任何空间细胞的预测标签或邻域成分。方案 sha256 `f02289344114…`。

顺序：合成检验 → 注释 → 与作者标签对照（关口 A）→ niche 发现 → CM 相邻性检验（H1）→ niche 与疗效（探索性）。

环境：`scanpy`（Python 3.10，scikit-learn 1.7.2）。命令：

```text
python 12s_synthetic.py ${RUN_ROOT}
python 12_niche.py ${RUN_ROOT}/synthetic/<name>_out x ${RUN_ROOT}/synthetic/cm.tsv --cells ... --usable ... --kmin 2 --kmax 8 --nperm 2000
python 10_annotate.py ${S0_RUN_ROOT} ${PROCESSED_ROOT}/GSE348499/<object>.h5ad ${RUN_ROOT}/annot --threads 8
python 11_agreement.py ${RUN_ROOT}
python 12_niche.py ${RUN_ROOT} ${S0_RUN_ROOT} ${CM_NODES_TSV} --threads 8
```

## 偏离

1. 环境里没有 pyarrow，逐细胞表由 parquet 改存为 pandas pickle。只改存储格式，发生在读取任何真实数据之前；改后的脚本哈希追加在 `logs/plan_frozen_sha256.txt`。
2. 注释第一遍没有恶性类（参考表里恶性行的癌种名写法不同，过滤没有匹配）。修复后重跑注释和关口 A；第一遍输出改名保留。重跑前没有计算真实数据的邻域成分。
3. 选 k 的对半拆分由 20 次改为 10 次，拆分内 k-means 起点数由 10 改为 3，按 k 并行；最终拟合仍为 10 个起点。只为降低计算量，在看到真实邻域结果之前定下。

## 结果

待补。

## 限制

见冻结方案“已知限制”。
