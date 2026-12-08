# 泛癌 scRNA-seq 图谱整合（中文版）

> 本文件是 [SKILL.md](SKILL.md) 的中文译本，供阅读使用。智能体加载的是英文版 `SKILL.md`；两者内容不一致时以英文版为准。
>
> 适用场景：整合多个研究、多个癌种的 scRNA-seq 数据（几十个公开数据集、百万级细胞）；向已有图谱添加来源；在图谱规模上比较去批次方法；对整合后的图谱做注释。不适用于单个数据集的分析。
>
> 依据：一个 72 个来源、472 万细胞、28 个癌种的图谱（2026 年）。文中数字都来自这次构建，是例子，不是通用常数。

本文假定你已经熟悉单个数据集的 scanpy 或 Seurat 流程，只讲当“批次是整个研究”、矩阵放不进内存时，需要改变的做法。

## 总原则

1. **批次是研究，而研究之间什么都不一样。** 化学版本、解离方法、富集、测序深度、基因注释、上游过滤和癌种都与来源混在一起。先决定哪些数据能进，再决定怎么校正。
2. **每个细胞都保留原始整数计数和出处。** 所有派生层（环境 RNA 校正后的计数、标准化值、嵌入）都要能追溯到原始计数，以及原始来源里的那一行。
3. **不要构造稠密的细胞 × 基因矩阵。** 按来源处理，写成分片，在磁盘上拼接。
4. **没测到的基因不等于 0。** 基因做外连接之后，要记录哪个来源测了哪些基因。
5. **先分出恶性细胞，再整合微环境。** 恶性细胞因为生物学原因按患者聚类，会拉低所有混合指标。
6. **批次变量和方法要在自己的数据上做基准来选。** 已发表的方法排名，不一定适用于 70 个组成差异很大的批次。
7. **注释要分层、人工完成。** 一次全局聚类只是粗略的地图。亚型来自分谱系的多轮分析和证据表；单次 Leiden 的结果不够稳定，不能直接定稿。
8. **校正后的值只用于嵌入。** 差异表达、丰度和打分都用计数，并把来源或样本放进设计。

## 什么时候不该整合

| 情形 | 应该怎么做 |
|---|---|
| 恶性细胞或其他患者特异的细胞 | 不放进跨研究的嵌入；按患者或按癌种分析 |
| CNV 或克隆分析 | 按样本在未校正的计数上做 |
| 某个癌种只有一个来源 | 可以整合，但关于它的每个结论都要注明与来源混杂 |
| 谱系富集的文库（CD45 分选、CD3 分选）与全肿瘤文库混在一起 | 排除，或作为单独的上下文保留；两者的组成不可比 |
| 器官特有的群体（Kupffer 细胞、小胶质细胞、肺泡巨噬细胞） | 先在单个癌种内识别，再从跨癌种的谱系池里移出 |

## 流程

| 阶段 | 要决定的事 | 阅读 |
|---|---|---|
| 1. 来源准入与元数据 | 纳入规则、统一的 obs 字段、患者键和单位键、查重 | [references/zh-CN/01-来源准入与元数据.md](references/zh-CN/01-来源准入与元数据.md) |
| 2. 矩阵处理 | 分片、基因轴、测量掩码、磁盘上拼接、分块、内存 | [references/zh-CN/02-大稀疏矩阵.md](references/zh-CN/02-大稀疏矩阵.md) |
| 3. QC、环境 RNA、恶性细胞 | 统一的逐样本 QC、按单位做 decontX、恶性判定共识 | [references/zh-CN/03-QC-环境RNA-恶性细胞.md](references/zh-CN/03-QC-环境RNA-恶性细胞.md) |
| 4. 整合与基准 | 跨来源选 HVG、批次变量、方法、scIB 和图指标 | [references/zh-CN/04-批次整合与基准.md](references/zh-CN/04-批次整合与基准.md) |
| 5. 注释 | 各癌种的大类、分谱系多轮、证据表、低深度细胞、稳定性 | [references/zh-CN/05-注释.md](references/zh-CN/05-注释.md) |
| 6. 验收与发布 | 回读检查、组成表、需要记录的内容 | [references/zh-CN/06-验收与记录.md](references/zh-CN/06-验收与记录.md) |

按顺序做。第 4 阶段在全部细胞上跑一次，得到的是总览用的嵌入；第 3 阶段完成后，在非恶性细胞上重跑一次，得到下游分析使用的嵌入。

## 脚本

与具体来源无关的几个阶段有可直接运行的脚本。每个都是独立的命令行脚本，用 `--help` 查看参数。

| 脚本 | 阶段 | 作用 |
|---|---|---|
| [scripts/check_sources.py](scripts/check_sources.py) | 1 | 逐来源生成准入表（计数是否为整数、obs 字段、测到的基因数、患者数、深度相对跨来源中位数的倍数）；加 `--duplicates` 用全谱指纹查找跨来源重复细胞 |
| [scripts/select_hvg_two_pass.py](scripts/select_hvg_two_pass.py) | 2、4 | 在共同测到的基因上逐来源做 `seurat_v3` 排名、合并排名、剔除技术基因、输出 measured 掩码；细胞数太少、loess 拟合不了的来源会被合并成一个批次 |
| [scripts/integrate_out_of_core.py](scripts/integrate_out_of_core.py) | 2、4 | 逐来源归一化、`concat_on_disk`、中心化稀疏 PCA、Harmony、k-NN 图，可选 UMAP 和 Leiden；把嵌入、`var` 标记、measured 掩码和处理配方写入 zarr；记录峰值内存 |
| [scripts/mixing_metrics.py](scripts/mixing_metrics.py) | 4、6 | 对 store 中任意嵌入计算同批次邻居比例、iLISI、标签纯度、图连通性，可按区室分别报告；列出被单一批次主导的簇 |
| [scripts/readback_check.py](scripts/readback_check.py) | 6 | 只读地对照输入分片验证 store；有检查不通过时以非零状态退出，并写出 JSON |
| [scripts/make_synthetic_sources.py](scripts/make_synthetic_sources.py) | 测试 | 生成基因集合和批次效应各不相同的小型合成分片，用来试跑整条链 |

```bash
python scripts/make_synthetic_sources.py --out demo --inject-duplicates 5
python scripts/check_sources.py --shards demo/shards --out demo/admission.tsv --duplicates --min-genes-measured 2000
python scripts/select_hvg_two_pass.py --shards demo/shards --out demo/hvg --n-hvg 800 --n-candidates 1200
python scripts/integrate_out_of_core.py --shards demo/shards --hvg demo/hvg --out demo/atlas --batch source --umap --leiden 0.5
python scripts/mixing_metrics.py --store demo/atlas/atlas.zarr --reps X_pca,X_pca_harmony --batch source --label true_label --out demo/mixing
python scripts/readback_check.py --store demo/atlas/atlas.zarr --shards demo/shards --n-hvg 800
```

范围与状态：

- 输入是每个来源一个原始计数 h5ad 分片，`var_names` 为基因符号，obs 字段符合阶段 1 的约定。如何生成这些分片因来源而异，这里没有脚本。
- 这些脚本是案例代码的通用化重写。它们在合成数据（6 个来源、约 1 万细胞）上、在 [scripts/requirements-tested.txt](scripts/requirements-tested.txt) 列出的两套版本下都完整跑通。这一版本没有在百万级细胞上运行过；第一次用真实数据时请实测内存。
- 没有脚本的部分：环境 RNA 校正、恶性细胞判定、scVI/Scanorama/BBKNN/ComBat 的运行、scib-metrics、注释、zarr 重分块。这些见参考文件。

## 在 472 万细胞上可行的默认做法

从这里开始，再用自己数据的子样本确认。

| 选择 | 默认 | 原因 |
|---|---|---|
| 按来源存储 | 每个来源一个原始计数的 h5ad 分片 | 不同来源不会同时占内存 |
| 基因键 | 基因 symbol，重复的 symbol 求和 | 各来源的基因注释不同时仍然可用 |
| 用于选 HVG 的基因 | 只用所有来源都测到的基因 | 避免结构性 0 抬高方差 |
| HVG | 每个来源在原始计数上分别算 `seurat_v3`，合并排名，去掉技术基因，保留 4,000 个 | 与 scanpy 的 `batch_key` 等价，但不用同时加载所有来源 |
| 标准化 | 在环境 RNA 校正后的计数上做 `normalize_total(1e4)` 再 `log1p` | 标准做法 |
| PCA | 50 个主成分，中心化，ARPACK，不缩放 | 缩放会让矩阵变稠密；中心化的稀疏 PCA 不会 |
| 去批次 | Harmony，批次 = 来源，theta 2，lambda 1 | 在下面的基准中折中最好 |
| 图 | 在 Harmony 嵌入上取 15 近邻；UMAP `min_dist` 0.3 | 标准做法 |
| 聚类 | 多个分辨率的 Leiden，用 10 个种子重复 | 单次运行不稳定 |

## 方法选择速览

基准在同一个 30 万细胞的子样本上进行，细胞是来自 70 个来源的非恶性细胞。生物学标签是只由表达计算的单细胞 marker 标签，所以标签的来历不偏向任何方法。

| 方法 | 同来源近邻比例（越低混合越充分） | 来源 iLISI | 细标签纯度 | scIB 总分 |
|---|---|---|---|---|
| 未整合 | 0.628 | 2.11 | 0.738 | 0.594 |
| **Harmony，来源，theta 2** | **0.154** | **5.64** | **0.701** | **0.661** |
| Scanorama | 0.375 | 3.38 | 0.744 | 0.633 |
| ComBat | 0.489 | 2.86 | 0.728 | 0.632 |
| scVI，批次 = 样本 | 0.212 | 4.62 | 0.703 | 0.621 |
| scVI，批次 = 来源 | 0.335 | 3.67 | 0.709 | 0.592 |
| BBKNN，来源 | 0.014 | 7.56 | 0.633 | 只有图 |
| Harmony 后接 BBKNN | 0.049 | 6.84 | 0.621 | 只有图 |
| Harmony，来源 theta 2 + 样本 theta 1 | 0.602 | 2.24 | 0.656 | 0.546 |

从中得到的结论：

- 批次变量和方法同样重要。Harmony 加上样本作为第二个变量后几乎没有混合；scVI 则相反，按样本比按来源好。
- BBKNN 混合得最充分，标签纯度也损失最多。强制每个细胞在 70 个组成差异很大的批次里都找近邻，会过度混合。
- 前三名的 scIB 总分相差不到 0.03。要和分区室的混合情况、标签纯度一起读，不能只看总分。
- 在子样本上，Harmony 约 1 分钟；scVI 在 GPU 上约 25 分钟。

细节和如何自己做比较，见 [references/zh-CN/04-批次整合与基准.md](references/zh-CN/04-批次整合与基准.md)。

## 常见错误

| 现象 | 可能的原因 | 处理 |
|---|---|---|
| 拼接或选 HVG 时内存不足 | 多个来源同时加载，或缩放、回归让矩阵变稠密 | 按来源分遍处理；用 `concat_on_disk`；中心化的稀疏 PCA；回归改为按样本去均值 |
| 某个 marker 在一些来源里看起来不表达 | 那些来源没有测这个基因（外连接后的结构性 0） | 只在所属来源测到该基因的细胞里算检出率 |
| `seurat_v3` 报 loess 错误 | 某个来源或细胞池的细胞太少 | 把小来源合并成一个 HVG 批次后重试，并记录阈值 |
| 上皮、黑色素或胶质细胞按来源各成一个岛 | 嵌入里有恶性细胞 | 分出恶性细胞，在其余细胞上重算 HVG，重新整合 |
| Harmony 之后混合几乎没变 | 批次变量太多，或选错了 | 比较“只按来源”和“只按样本” |
| iLISI 很好，但细胞类型变模糊 | 过度校正（批次很多时的 BBKNN 尤其常见） | 检查每个标签的纯度和图连通性；降低校正强度 |
| 某个簇有 70% 以上来自同一个样本 | 来源内的样本效应，按来源校正去不掉 | 计入谱系总数，不作为亚型命名 |
| 肝、肺或脑的 marker 在一个池的多数簇里都检出 | 残留的环境 RNA | 只做簇与簇之间的相对比较；要求多个特异 marker 同时出现 |
| 换种子后亚型标签变了 | 该分辨率下的 Leiden 分区不稳定 | 多种子共识；合并互相交换的标签；报告每个细胞的稳定性 |
| 标签转移的验证准确率是 1.0 | 读错了标签列，或有信息泄漏 | 按列名读取；每个标签留出深度最低的细胞做验证 |
| 小文件有几十万个，超出配额 | Zarr 的分块太小 | 用约 400 万元素的分块重写 |
| `sc.pp.neighbors` 报 `'csr_array' object has no attribute 'getnnz'`，或 anndata 拒绝写入字符串列 | 旧版 scanpy 或 anndata 与较新的 scipy、scikit-learn、umap-learn、pynndescent 或 pandas 3 混装 | 安装一套互相匹配的版本，见 `scripts/requirements-tested.txt` |
| 作业排队好几天 | 申请的内存远高于实际用量 | 先测一次峰值内存，再按约 1.5 倍申请 |

## 相关 skill

- 单个数据集的 QC、标准化、聚类：通用的 scanpy 或 Seurat skill。
- scVI、scANVI、scArches 的细节：scvi-tools skill。
- 基于参考的注释（CellTypist、SingleR、Azimuth）：细胞注释 skill。

## 参考文献

- Luecken MD 等. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods 2022.
- Korsunsky I 等. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods 2019.
- Lopez R 等. Deep generative modeling for single-cell transcriptomics. Nat Methods 2018.
- Yang S 等. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biol 2020.
- Wolock SL 等. Scrublet: computational identification of cell doublets. Cell Syst 2019.
- Nofech-Mozes I 等. Pan-cancer classification of single cells in the tumour microenvironment (scATOMIC). Nat Commun 2023.
- Tirosh I 等 Science 2016；Neftel C 等 Cell 2019（CNV 分数和相关性）。
- Lodi F 等. Cell Rep Med 2025, doi:10.1016/j.xcrm.2025.102416（分谱系两轮注释的设计）。
- 案例的记录和代码：https://github.com/XX-114514/Pancancer_log
