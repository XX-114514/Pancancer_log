# ICI atlas v2 整合:完整参数与流程(冻结候选版 v2,2026-12-11)

记录已经跑完的冻结候选版 v2 的每一步、输入输出和参数。设计依据见 `docs/ICI_ATLAS_V2_INTEGRATION_PIPELINE_REVIEW_20261209.md`,结果见 `runs/20261209_ici_atlas_v2_freeze_candidate_v2.md`。
脚本都在 `scripts/ici_atlas_v2_full_integration_prep_v1/`。路径只写运行目录内的相对路径。

## 总览

```
01 注册表          16 来源 / 24 个读取指针 → 每细胞统一字段
05 QC + 双细胞     全部 active 细胞 5,517,335 → 统一 QC 指标、Scrublet 分数、面板 v2 计数缓存
06 准入 + 组装     四档准入 → 骨架上选 HVG → counts_hvg_v2.h5ad(4,933,574 × 4,013)
07 骨架整合 + 映射 骨架 1,593,083:scVI → scANVI;其余 3,340,491:scArches 映射
08 方法比较        骨架分层子样本 81,156:PCA / Harmony×2 / scVI / scANVI,scib-metrics
```
串联脚本:`run_v2.sh`(等待 05 → 06 → 07 与 08 embed 并行 → 08 score)。
首轮运行(`run_full.sh`:02 → 03 与 04 并行)保留,只作概览和基线。

## 01 统一注册表(`01_build_cell_registry.py`,`harmonize.py`)

| 项 | 设置 |
|---|---|
| 输入 | 去重 QC 运行的 `combined_source_registry.tsv`(24 个指针:新来源各拆分对象 + 旧权威对象) |
| 文库键 | 每个拆分对象指定的 obs 列拼接,前缀来源号 |
| 大类 | 10 类:T、NK、B、Plasma、Myeloid、Mast、Epithelial_malignant、Fibroblast、Endothelial、Pericyte_SMC;其余 Unlabelled |
| 映射方式 | 作者大类或细类 → 正则规则,按顺序匹配 Mast → Plasma → NK → T → B → Fibroblast → Pericyte_SMC → Endothelial → Epithelial_malignant → Myeloid;旧对象用固定字典;纯谱系对象(如 GSE315928、GSE266919 各拆分)直接指定 |
| 已知问题 | 作者把浆细胞并入 B 的来源被照搬(第七节);作者 NK 类混有 T |

## 05 统一 QC、双细胞、基因面板(`05_qc_doublet_pass.py`)

| 项 | 设置 |
|---|---|
| 读取 | 每个指针按行连续切片,每片 50,000 行;只保留 active_after_dedup 行 |
| 基因面板 v2 | 稳定 ID 只要在一个来源的任一拆分对象测到即可,取 16 个来源的交集;同一稳定 ID 的多行相加;拆分对象缺的基因补零 → 16,788 基因(旧 13,239,只增不减) |
| QC 指标 | 在全部原始特征上算:检出基因数、总计数、线粒体比例(新来源 13 个线粒体编码基因;旧对象 37 个 MT- 特征) |
| Scrublet | 每个捕获文库(≥200 细胞)单独跑;面板 v2 计数;expected_doublet_rate 0.06,min_counts 2,min_cells 3,min_gene_variability_pctl 85,n_prin_comps 30,random_state 0;用自动阈值,失败时退到固定 0.25 |
| 输出 | `qc_private/*_qc_private.tsv.gz`(逐细胞)、`counts_panel/<指针>/`(CSR 缓存)、`tables/gene_panel_v2.tsv`、`tables/pointer_qc_summary.tsv` |
| 并行 | 12 进程,每进程 4 线程;最慢指针约 10,000 秒 |

## 06 准入与组装(`06_scope_and_assemble_v2.py`)

| 项 | 设置 |
|---|---|
| 统一 QC | 500 ≤ 基因数 ≤ 8,000;1,000 ≤ 总计数 ≤ 100,000;线粒体 < 20%(Shi 2025)。另记 Chu 2023 宽松阈值(200–6,500 基因、线粒体 ≤15%)的通过情况,不用于过滤 |
| 排除 | 未过初筛、未过统一 QC、Scrublet 判双细胞、旧对象复核标记(残留双细胞、环境 RNA 高损失、注释排除)、体外抗原刺激 |
| 组织分类 | 规则表 `tables/tissue_class_rules.tsv`;GSE206325 用作者样本表按样本 ID 补组织、患者和应答(覆盖 93.5%) |
| 四档 | backbone = 肿瘤 × 全组织/全肿瘤捕获(含 GSE246613 的 CD45 阳/阴两份);query_tumour = 肿瘤 × 分选/富集/谱系拆分;reference_nontumour = 血、正常/癌旁、淋巴结、未核实;excluded |
| HVG | 骨架细胞,每指针随机最多 30,000 个;filter_genes min_cells 10;seurat_v3,n_top_genes 4,000,batch_key = 来源 |
| HVG 排除 | 技术基因:MT-、RPS/RPL、TR[ABDG][VDJ]、IG[HKL][VDJ]、血红蛋白、MALAT1、ERCC;应激/热休克:HSP*、DNAJ*、FOS/JUN 家族、IER、EGR、ATF3、DUSP1、NR4A、KLF2/4/6、ZFP36 等;Tirosh S 期和 G2/M 基因 |
| 标志基因 | 74 个常用标志基因强制放进矩阵(`var.marker`),不进模型(`var.hvg` 才进) |
| 输出 | `counts_hvg_v2.h5ad`(整数计数)、`cell_scope_private.tsv.gz`、`tables/scope_*.tsv`、`tables/scope_receipt.json` |

## 07 骨架整合与映射(`07_backbone_scanvi_map.py`)

| 项 | 设置 |
|---|---|
| 输入 | `counts_hvg_v2.h5ad` 的 4,000 个 HVG,原始计数;去掉零计数细胞 |
| 批次 | 捕获文库;不足 50 个细胞的文库按来源合并(骨架 368 个批次,映射 855 个) |
| scVI | n_latent 30,n_layers 2,n_hidden 256,负二项,dispersion = gene;use_layer_norm both,use_batch_norm none,encode_covariates True,dropout 0.2(scArches 兼容设置,Salcher 2022);最多 30 轮,batch 2,048,train_size 0.9,早停 |
| scANVI | 从 scVI 初始化;标签 = 骨架作者大类,Unlabelled 不监督;15 轮,n_samples_per_label 200 |
| 映射 | `SCANVI.load_query_data`,freeze_dropout True;10 轮,weight_decay 0;映射细胞的标签全部置为 Unlabelled,模型看不到 |
| 评估 | 每来源大类一致性(准确率、平衡准确率、最差召回);15 万细胞子样本 30 近邻中他源比例 |
| 输出 | `scanvi_map/X_scANVI.npy`(骨架在前)、`X_scVI_backbone.npy`、`cell_predictions_private.tsv.gz`、三个模型目录、一致性/混合表 |
| 硬件 | 单张 V100 32 GB;共 16,603 秒 |

## 08 方法比较(`08_method_benchmark.py`)

| 项 | 设置 |
|---|---|
| 子样本 | 骨架中有作者大类的细胞,每个来源 × 大类最多 1,500 个 → 81,156 细胞、7 个来源 |
| 嵌入 | 未整合 PCA(normalize_total 1e4、log1p、中心化稀疏 PCA 50、ARPACK);Harmony batch = 来源;Harmony batch = 文库(不足 30 个细胞的按来源合并);theta 2、lambda 1、最多 20 轮;scVI 和 scANVI 取 07 的潜空间 |
| 打分 | scib-metrics Benchmarker,batch = 来源,label = 作者大类;默认的 5 项生物保留和 5 项批次校正指标,不做 min-max 缩放 |
| 没比 | BBKNN、Scanorama、Seurat rPCA |
| 限制 | 标签就是第七节说的有噪声的作者大类;scANVI 训练时见过这些标签 |

## 首轮运行(基线,保留不用作冻结)

| 步 | 设置 |
|---|---|
| 02 组装 | first_pass 5,499,898 细胞;面板 v1 13,239 基因;HVG 4,000(seurat_v3,batch = 来源,每指针 20,000 细胞);只去技术基因 |
| 03 scVI/scANVI | 全部细胞一起训练;批次 = 文库(不足 50 合并);n_latent 30,2 层,256 隐单元,负二项;scVI 12 轮,scANVI 6 轮,batch 2,048 |
| 04 Harmony | normalize 1e4、log1p、PCA 50;Harmony batch = 来源,theta 2、lambda 1、最多 20 轮;跨来源 kNN 投票(每来源 × 大类参考 ≤5,000,k = 15,只用其他来源的邻居) |

## 推断规则

下游关联检验只解释置换 p 和基因零分布 p,不解释模型标准误或 Wald z。
