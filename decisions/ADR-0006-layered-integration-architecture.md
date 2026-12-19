# ADR-0006：泛癌图谱分层整合架构（讨论稿）

- 状态：**最终方案待用户确认**（2026-12-19）：结合 Codex 证据包定稿，见[最终方案](../docs/V31_FINAL_LAYERED_INTEGRATION_SCHEME_20261219.md)；尚未执行
- 记录时间：2026-12-19（UTC+8 当日上午）
- 关联：[ADR-0005](ADR-0005-v31-reannotation-bbknn.md)（v3.1 采用 BBKNN 平衡邻居，已被全量结果动摇），[整合比较汇总](../docs/INTEGRATION_BENCHMARK_SYNTHESIS_20261219.md)，[BBKNN 文献对照](../docs/BBKNN_LITERATURE_COMPARISON_20261218.md)

## 背景

- 本项目先后做过 9 次整合方法比较，没有一种方法始终第一：只含非恶性或免疫细胞时 Harmony 领先；纳入上皮和组织特异谱系后，不整合的 PCA 领先；排名还会因计分是否缩放、评分标签的来源而颠倒。详见[汇总](../docs/INTEGRATION_BENCHMARK_SYNTHESIS_20261219.md)。
- v3.1 全量 BBKNN 投票使 Glial 少了 46%、Neuroendocrine 少了 36%、Hepatocyte 少了 12%（[运行记录](../runs/20261218_v31_bbknn_reannotation_v1.md)）。
- 已发表的泛癌图谱普遍分层：先分大类，大类内重做 HVG 和 PCA 再整合；恶性细胞不做跨样本硬整合。

## 用户提出的架构

| 分析层级 | 推荐方案 |
|---|---|
| 全局图谱展示 | scVI + PCA 双参考 |
| 全局粗注释 | PCA、scVI、marker 和独立参考共识 |
| 免疫细胞精细整合 | fastMNN / scVI / BBKNN 竞争 |
| 基质和血管精细整合 | BBKNN / Harmony / RPCA 竞争 |
| 组织特异性细胞 | PCA + 分器官保守校正 |
| 恶性细胞判定 | 原始表达、CNV、病理与正常参照联合 |
| 差异表达和共变分析 | 原始计数、患者级汇总及来源协变量 |

此前 Claude 提出的三层方案（谱系用 PCA 加标志；区室内用 Harmony（来源 θ2）、scVI 作对照；恶性和组织特异细胞不整合）见[文献对照](../docs/BBKNN_LITERATURE_COMPARISON_20261218.md)末节。用户的架构比它更细，覆盖了展示、精细整合竞争和下游统计。

## 待讨论的修改建议

1. 免疫层加入 Harmony（来源 θ2）作基线：它在本项目三次非恶性细胞比较中都是第一或并列第一。
2. 基质和血管层，BBKNN 只在逐标签纯度达标时采用；可加入 scVI 作对照。
3. 粗注释中，各路证据不一致时标为 `review`，不自动改判；标志证据是必要条件。
4. 增加一层事先约定的统一评测规则：评分标签不来自候选方法的空间；不做 min-max 缩放；只用共有指标；报告逐标签纯度；稳定性分级沿用 Codex 方案；留一来源检验改为检查迁移标签的准确率；总分领先 <0.02 视为并列。
5. 差异表达中，来源与癌种高度重合，来源协变量的用法要按比较目的确定。

## 未决问题

- fastMNN、RPCA 需要 R 环境（batchelor、Seurat），服务器现有 scanpy 环境没有；需要确认环境和内存。
- 各区室评分用哪套细标签：整合前标志标签，还是 ICI v2 Stage 6 的细标签（后者来自 scVI 空间，会偏向 scVI）。
- 是否先计算各来源的细胞组成异质性指标，作为选方法的前置诊断。
- ADR-0005（BBKNN 平衡邻居）是否就此由本架构取代。

## 后果（若采用）

- 全局粗注释不再依赖单一整合方法；v3.1 的 PCA 版标签保留为主线，BBKNN 和 scVI 投票作为证据或复核标记。
- 每个精细层都要跑多种方法并按统一规则评测，计算量和记录量增加，但结论可以注明是否依赖所用嵌入。

## 2026-12-19 补充：用户方向与精简方案

- 用户基本决定采用分层整合注释，但不在每层让多种算法竞争。
- 提议稿 v2：[V31_LAYERED_INTEGRATION_SCHEME_20261219](../docs/V31_LAYERED_INTEGRATION_SCHEME_20261219.md)。全方案只用三种表示：
  - 未整合 PCA：判定谱系和组织特异细胞，并作参照；
  - Harmony（batch=`source_chem`，θ=2）：共享区室整合的主方法；
  - scVI：敏感性对照和全局展示。
- 不再用 BBKNN、fastMNN、RPCA 作主方法。
- 核实后更正：v3.1 不含谱系分选数据，GSE222446 纳入的是活细胞 3' 数据（组成可能被人为平衡，待核实）；Codex 选 scVI 的证据是与 Harmony（文库）并列（0.6654 对 0.6685），不是"依据不足"。详见[汇总 §6](../docs/INTEGRATION_BENCHMARK_SYNTHESIS_20261219.md)。

## 2026-12-19 补充：结合 Codex 证据包定稿

- 证据包 `integration_evidence_20261219_v1.zip`（SHA-256 44689275…5e20），`verify.py` 复核通过。
- 定稿：
  - 输入用原始计数 V2；
  - 谱系判定用 PCA + 标志 + 独立参考，scVI 投票为辅；
  - 免疫区室用 scVI（化学/平台作协变量），基质和血管用 Harmony，两者互为敏感性对照；
  - 组织特异细胞用 PCA，不做跨来源整合；
  - 恶性细胞在样本内做 CNV 和 NMF；
  - fastMNN 只在髓系试点中作为挑战者跑一次。
- 更正：full318 总分是 min-max 缩放值，不缩放时 BBKNN 0.744 ≈ PCA 0.736。
