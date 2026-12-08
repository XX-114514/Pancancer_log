# 服务器空间数据目录：按癌种 × 平台

整理日期 2026-12-07。依据 codex 当日对 `旧服务器` 的只读盘点（`${LOCAL_RECORDS}/spatial-server-audit-20261207/`）重排，之后于 12 月 7 日、8 日登录服务器现场核对。每个数据集只出现一次，不再按 V4 / R4 / Tex 等分析线拆分。逐行明细见 [spatial_datasets.tsv](spatial_datasets.tsv)（52 条，可直接读入筛选）。与其他泛癌空间文章的规模比对、以及各问题的处理结论见 [规模比对与问题处理](scale_comparison_and_issues.md)；本文件的问题清单已按那里的结论更新。

## 怎么读这份目录

**就绪等级**

| 等级 | 含义 | 条数 |
| --- | --- | --- |
| **A** | 计数（或蛋白强度）和空间坐标都已核实，可直接读入做空间分析 | 31（含 1 个蛋白数据集） |
| **A-** | 对象在盘且结构可用，但本轮未读对象头，或只有基因子集、少量切片 | 4 |
| **B** | 原生文件在盘，需要组装、定位或补坐标后才能用 | 7 |
| **C** | 只有续传片段、空目录或区域级数据 | 4 |
| **R** | 正常组织、非肿瘤或方法测试材料 | 6 |

**路径缩写**（服务器基根 `${SERVER_ROOT}`）

- `P` = `Pan-cancer/python/PanCancer`，`W` = `from_WEHI_20261107`
- `L` = `P/Project_v2/Spatial/Spatial`
- `J` = `L/CM_validation_spatial_expansion_20260731`
- `V` = `P/Project_v5/spatial_expansion_20260903`
- `T` = `P/Project_v5/runs/20261203_tex_spatial_validation`
- `R` = `W/spatial_CoVarNet_R4_20261115_v1`

**信息来源**：切片数、矩阵形状和文件体积来自盘点清单；癌种归属在文件名或 codex 报告没有写明时标为"待确认"，没有靠记忆补。

## 2026-12-08 下午复核：重新统计与未解决问题

逐个打开盘上全部 224 个空间对象重新数了一遍（脚本 `recount_20261208b.py`，输出 `recount_20261208b_output.txt`，只读）。223 个 RNA 对象全部带 `obsm['spatial']` 和整数计数；剩下 1 个是 NeoTRIP 蛋白对象。

| 层级 | 对象 / 切片 | 规模 | 癌种 |
| --- | --- | --- | --- |
| spot 级（Visium / legacy ST） | 12 个数据集 154 张切片 | 377,328 spots | 12 个 |
| 细胞级 RNA（Xenium / CosMx / MERFISH，肿瘤） | 14 组 | 14,970,967 细胞（含 17:10 合并的 GSE348499） | 乳腺、肾、肺、结直肠、胰腺、卵巢、黑色素瘤 |
| 细胞级 RNA（非病变结肠） | 2 个对象 | 546,806 细胞 | — |
| Visium HD 8 µm | 结直肠 3 例肿瘤 + 2 例癌旁；前列腺 1 例 | 1,595,565 + 923,325；552,642 bins | 结直肠、前列腺 |
| 细胞级蛋白（IMC / CODEX） | 4 个数据集 | 1,833,940 细胞 | 乳腺、黑色素瘤、肝 |

spot 级上一轮写的是 152 张 / 约 37.2 万，这次逐个对象数是 154 张 / 37.7 万，以这次为准；差的 2 张没能还原上一轮是怎么排除的。细胞级 RNA 的 1,172 万里含 GSE303070 的 9 个正常结肠样本。

**仍未解决**

1. **GSE316387 作者 rds 没下完**：15:43 为 14.46 / 34.85 GB。服务器整个外网出口从上午 9 点起被限到每连接约 17 KB/s（NCBI、AWS、清华镜像都一样），早上 8 点时是 3–7 MB/s。续传循环还在跑，限速解除后会自己接上。组装不依赖它。
2. **乳腺六供者 Xenium 5K**：原生矩阵只在 WEHI，服务器上对应目录是空的，需要在 WEHI 端发起回传。
3. **TNBC GSE348499 已合并（12-08 17:10）**：`E/processed/GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad`，3,251,882 细胞 × 5,101 基因，44 人（25 pCR / 19 RD，标签来自 GEO）。37 人用 5,101 基因面板，7 人用 5,001 基因基础面板，缺的 100 个基因列是补零，跨患者比较请只用 `var['measured_in_all_patients']` 为真的 5,001 个。988,040 个细胞没有作者细胞类型注释，记为 `unannotated`。脚本 `assemble_20261208/a8_GSE348499.py`。
4. **患者键缺失**：GSE310352、GSE316387、GSE320142 公开信息里就没有患者对应（`unknown_<切片>`）。另有 11 组旧对象（Wu、GSE203612、GSE175540、GSE144239、10x 乳腺 Xenium、GSE210041、GSE238264、GSE301720、前列腺 HD、Manley CosMx、Thrane）里没有单独的患者列，只有 `sample_id`，跨数据集按患者汇总前要先补一张样本—患者对照表。
5. **坐标限制**：GSE273952 只有像素坐标，无 scalefactors；GSE326101 是由条码还原的阵列坐标，无图像配准。
6. **非独立切片**：NSCLC CosMx 的 Lung5 ×3、Lung9 ×2；10x 结肠 Base / Add-on。
7. **在盘未组装（B / C 级）**：GSE327192 MERFISH、GSE299786 / GSE299886 / GSE300007 三套 TMA、GSE287472、10x 肺 Prime 5K、Manley 的原始 Rds、GSE271689 GeoMx、GSE195665。HNSCC CosMx（Dryad）没有到盘，目录里只有一个占位文件。
8. **残留已清理（12-08 16:00，经确认）**：删除了 `T/inputs/GSE316387/` 整个旧分块目录（749 个文件，约 3.0 GiB）和 NeoTRIP、Chakraborty 的 3 个 `.part`（约 75 MB）。两个 `*.suffix_ranges` 续传目录未动。
9. **存储**：组配额已用 1,818.8 / 2,048 GiB，GSE348499 合并后剩 224.2 GiB；rds 下完后约剩 205 GiB。`/home` 仍是 99%（剩 2.2 G）。

## 2026-12-08 第二轮：补坐标、取回、组装

与下文旧表不一致处以这里、上一节和 [spatial_datasets.tsv](spatial_datasets.tsv) 为准。新对象都在 `P/Project_v5/data_expansion_20260909/processed/<数据集>/`，`X` 与 `layers['counts']` 为原始整数计数，带 `obsm['spatial']`、`patient_key`、`section_key` 和 `assembly_receipt.json`。脚本在 `assemble_20261208/`，复核输出见 `check_new_objects_20261208_output.txt`。

| 数据集 | 癌种 / 平台 | 规模 | 级别 | 要注意的 |
| --- | --- | --- | --- | --- |
| GSE273952 | 肾癌 Visium | 71,398 spots，19 个文库 | A | 坐标已写入 `obsm['spatial']`（全分辨率像素）和 `spatial_array`，另存新对象，原对象未改；盘上没有 scalefactors |
| GSE316387 | 黑色素瘤 Xenium 5K | 1,118,184 细胞 × 5,001 基因，15 个区域 | A | 原生文件从 GEO 直连取回；没有患者键，只有每个区域的 NF1 基因型 |
| GSE320142 | 肺癌 2 + 卵巢癌 2，Xenium | 1,285,372 细胞 × 380 基因 | A | 从 GEO 直连取回；rep1/rep2 是否同一患者未说明 |
| NanoString NSCLC | 肺癌 CosMx | 800,327 细胞 × 960 基因，8 张切片 5 人 | A | Lung5 三张、Lung9 两张是连续切片 |
| 10x 结肠 Xenium | 结直肠癌 + 非病变结肠 | 肿瘤 647,524 + 587,115；非病变 270,984 + 275,822 | A | Base 与 Add-on 是同一供者的两次运行 |
| 10x IO 面板 Xenium | 结直肠 / 肺 / 卵巢各 1 | 388,175 / 161,000 / 247,636 细胞 × 480 基因 | A | 演示数据，各 1 个供者 |
| GSE280315 | 结直肠 Visium HD 8 µm | 3 例 CRC 共 1,595,565 bins，2 例癌旁 923,325 bins | A | 是 bin 不是细胞；CRC 样本带作者注释 |
| GSE310352 | 胰腺癌 CosMx | 660,190 细胞 × 970 基因，8 张 slide | A- | 没有患者键，只能做 slide / FOV 级分析 |
| GSE326101 | 转移性结直肠癌 Visium | 28,801 spots，8 个样本 7 人 | A- | 坐标由条码还原为阵列位置，没有图像配准 |

**其余结论**

- **NeoTRIP 乳腺 IMC**：按 12 月 8 日的决定不纳入空间转录组分析，只保留作蛋白层的独立验证。
- **乳腺六供者 Xenium 5K**：原生矩阵只在 WEHI，没有公开登记号；本机和这台服务器都没有通往 WEHI 的 SSH 配置，需要在 WEHI 端发起回传。
- **nicheverse**：是一个 3.5 MB 的单芯公开示例（7,824 个细胞），不取。
- **GSE316387 的作者 rds**（34.8 GB）正在 `E/raw/spatial/GSE316387/` 续下；组装不依赖它。
- **组配额**：项目组配额上限 2.0 TiB，12 月 8 日已用约 1.77 TiB，剩约 238 GiB；rds 下完后约剩 214 GiB。

**更新后的可直接读入规模**

| 层级 | 规模 | 癌种 |
| --- | --- | --- |
| spot 级肿瘤切片 | 154 张，377,328 spots（下午复核更正） | 12 个（新增结直肠） |
| 细胞级 RNA（肿瘤） | 约 1,172 万细胞；另有非病变结肠 54.7 万 | 乳腺、肾、肺、结直肠、胰腺、卵巢、黑色素瘤 7 个 |
| Visium HD 8 µm bin | 结直肠 3 例 159.6 万 bins（另 2 例癌旁）；前列腺 55.3 万 bins（基因子集） | 结直肠、前列腺 |
| 细胞级蛋白 | 约 183 万细胞（不纳入转录组分析） | 乳腺、黑色素瘤、肝 |

细胞数多不等于患者多：GSE310352、GSE316387、GSE320142 都没有患者键，10x 演示数据各只有 1 个供者。

## 数据现状（2026-12-07 现场核对，12-08 复核）

登录服务器逐个打开了总表里的 h5ad 对象，检查形状、原始计数和坐标；原生文件核对了数量和体积。脚本和输出见 `check_status.py`、`check_status_output.txt`；12 月 8 日复核输出见 `check_status_output_20261208.txt`，除 S-BIAD4387 下齐并合并外，其余条目与 7 日完全一致。

**可直接读入的规模**

| 层级 | 规模 | 癌种 |
| --- | --- | --- |
| spot 级肿瘤切片 | **144 张，约 34.3 万 spots**（另有 2 张 PDX） | 11 个；每癌种 ≥ 8 张的有 7 个 |
| 细胞级 RNA | **约 582 万细胞**（另有乳腺 TNBC 44 人，全细胞数未统计） | 乳腺、肾、肺、结直肠 |
| 细胞级蛋白 | 约 183 万细胞 | 乳腺、黑色素瘤、肝 |

spot 级按癌种：肾 45、乳腺 45（Wu 6 + GSE203612 3 + HER2ST 36）、膀胱 12、皮肤鳞癌 12、肝 8、头颈 8、黑色素瘤 8、卵巢 2、GIST 2、胰腺 1、子宫内膜 1。

**核对中发现的出入**

- **HER2ST 是 36 张切片**，之前因清单截断只看到 11 张。
- **GSE273952 的对象没有 `obsm/spatial`**：坐标在 `obs` 的 `array_row/col` 和 `pxl_row/col_in_fullres` 里，用前要先写进去。它还带 TLS 标注、肿瘤分区标注和应答标签（9 R / 3 NR / 7 未定）。
- **GSE320142 肺癌 Xenium 不在服务器上**：12 月的预检只留下了本地的 JSON。
- **乳腺六供者 Xenium 5K 没有原生矩阵**：服务器上只有每个供者的网格汇总和图。
- **GSE348499 的坐标文件确认存在**：44 人每人一套矩阵、`cells.parquet.gz` 和作者类型表。
- **Manley 肾癌 CosMx 的 65 个逐 FOV 对象全部可读**，带 `response` 列。
- **S-BIAD4387 已于 12 月 8 日下载齐全并核对**：42 张切片（10 人）共 3,032,235 细胞 × 5,001 基因；文件大小与官方清单全部一致，矩阵条码与 `cells.parquet` 同序一致，逐细胞计数与 `transcript_counts` 100% 相符，坐标无缺失。脚本和输出见 `verify_SBIAD4387.py`、`verify_SBIAD4387_output.txt`。

## 一、癌种 × 平台总览

格子里是 A / A- 级的可用规模；括号内是 B / C 级，尚需处理。

| 癌种 | spot 级转录组（Visium / legacy ST） | 亚细胞 bin（Visium HD） | 单细胞成像 RNA（Xenium / CosMx / MERFISH） | 单细胞成像蛋白（IMC / CODEX） |
| --- | --- | --- | --- | --- |
| **乳腺癌** | Wu 6 片；HER2ST；GSE203612 3 片 | — | GSE348499 TNBC 44 人；10x Rep1/Rep2；（六供者 5K） | NeoTRIP 119 人 |
| **肾癌** | GSE175540 24 片；GSE273952 19 片；GSE210041 2 片 | — | Manley CosMx 65 FOV；S-BIAD4387 Xenium 42 张 | （RNA+蛋白单样本） |
| **黑色素瘤** | Thrane 8 片 | — | （GSE316387 未下完） | Xiao 26 人；Chakraborty 6 人 |
| **肝癌** | GSE238264 7 人；GSE203612 1 片 | — | （GSE327192 MERFISH 8 例，缺计数矩阵） | SPARC CODEX 13 人 |
| **肺癌** | — | — | SCP2510 MERFISH 145.9 万细胞 4 人；（CosMx NSCLC 8 包；GSE320142 1 例；Prime 5K 1 例；GSE327192 7 例；肺腺癌 TMA） | — |
| **头颈鳞癌** | GSE301720 8 片 | — | （Dryad CosMx） | — |
| **膀胱癌** | GSE238145 12 个对象 | — | — | — |
| **结直肠癌** | （GSE326101 8 样本，缺坐标文件） | （GSE280315 5 例） | GSE303070 CosMx 84.6 万细胞；（10x 结肠 Xenium 4 套） | — |
| **前列腺癌** | — | 10x HD 1 例（基因子集） | — | — |
| **皮肤鳞癌** | GSE144239 12 片 | — | — | — |
| **卵巢 / GIST / 胰腺 / 子宫内膜** | GSE203612 共 6 片 | — | （胰腺 GSE310352 CosMx 66.0 万细胞；10x 卵巢示例矩阵） | — |

真正"可直接跨患者比较"的队列是少数几个：**GSE348499（44 人）**、**NeoTRIP（119 人）**、**Xiao IMC（26 人）**、**GSE175540（24 片）**、**SPARC（13 人）**、**GSE238145（12 个对象，带 response）**、**GSE238264（7 人，带应答标签）**。其余多为 1–8 片的小样本。

## 二、按癌种的数据集明细

### 乳腺癌

| 数据集 | 平台 | 规模 | 等级 | 入口 | 注意 |
| --- | --- | --- | --- | --- | --- |
| **GSE348499** TNBC | Xenium Prime 5K | 44 人，每人 1 个矩阵；宽 T 细胞 340,239 | A | `T/inputs/GSE348499/` | 调试用 `GSE348499_pilot/` 的 P35、P66、P93 |
| **Wu 2021** | Visium | 6 片，15,444 spots × 18,714 基因 | A | `L/Wu2021_BRCA_atlas/processed/scanpy_visium_annotation_20260630/h5ad/` | 有病理标注（DCIS、浸润、TLS、坏死等）、`patientid`、hires 坐标 |
| **Andersson HER2ST** | legacy ST | 11,666 spots × 11,871 基因 | A | `L/Andersson_et_al_2020/extracted/processed/scanpy_baseline_20260629/h5ad/` | 有 `patient`、`section`、部分病理标注；切片总数查 `section_manifest.tsv` |
| **GSE203612** 乳腺子集 | Visium | 3 片（BRCA0/1/2） | A | `V/processed/GSE203612/` | BRCA0、BRCA1 另有 R4 cell2location 后验 |
| **10x Xenium Rep1/Rep2** | Xenium v1 | 2 张 | A- | `V/processed/XENIUM_BREAST_10X/` | 公开演示样本，本轮未读对象头 |
| 六供者乳腺 | Xenium 5K | 6 供者 | B | 记录在 `P/Project_v3/runs/20261107_V4_breast_vascular_v1/spatial` | 原生输入路径没有定位到 |
| **NeoTRIP / QUICHE** TNBC | IMC 41 蛋白 | 485,523 细胞，119 人 372 FOV | A | `T/inputs/NeoTRIP_QUICHE/nt_preprocessed.h5ad` | 有 `Patient_ID`、`fov`；无 CXCL13 |
| GSE195665 正常乳腺 | Visium + sc/snRNA | 10 个 Visium 文库 | C | `L/Covarnet_ST/raw_data/GSE195665/` | 只有计数，缺位置和图像 |

### 肾癌

| 数据集 | 平台 | 规模 | 等级 | 入口 | 注意 |
| --- | --- | --- | --- | --- | --- |
| **GSE175540** RCC / TLS | Visium | 24 片（12 FFPE + 12 冰冻），74,220 spots | A | `V/processed/GSE175540/` | 患者数待从原登记核对 |
| **GSE210041** ccRCC | Visium | 2 个对象（T1、T7） | A- | `J/prepared/anndata/GSE210041/` | 肿瘤 / 邻近关系待核 |
| **GSE273952** ccRCC | Visium | 19 个文库，71,398 spots × 24,146 基因 | A | `P/Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad` | 单个合并对象 1.1 GB，12 月 7 日现场确认在盘；患者桥未审 |
| **Manley ccRCC** | CosMx 978-plex | 65 FOV，199,112 细胞 | A- | `P/Project_v5/spatial_expansion_20260904/raw/ccrcc_cosmx_manley2024/seurat_object.Rds` | FOV 名含 RCCn，可作病例键起点；无 CXCL13 |
| **S-BIAD4387** MintFlow | Xenium 5K | 42 张（10 人），3,032,235 细胞 × 5,001 基因；未治疗核心 33 张 / 交界 8 张，ICB 后核心 1 张 | A | 已合并：`P/Project_v5/data_expansion_20260909/processed/S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad` | 5.8 GB；坐标为微米，每张切片各自的玻片坐标系；键 `patient_key`、`section_key`、`treatment`、`region`；原生文件在 `T/inputs/S-BIAD4387/` |
| ccRCC RNA+蛋白 | 成像 | 单样本 | B | `P/Project_v3/runs/20261109_ccRCC_followup_v1/` | 只有处理件 |

### 黑色素瘤

| 数据集 | 平台 | 规模 | 等级 | 入口 | 注意 |
| --- | --- | --- | --- | --- | --- |
| **Thrane** | legacy ST | 8 片（mel1–4 各 2 张），2,345 spots | A | `P/Project_v5/spatial_expansion_20260904/processed/melanoma_thrane__*.raw_spatial.h5ad` | 每片仅 212–383 spots；HE 未定量配准 |
| **Xiao** | IMC 蛋白 | 26 人 158 FOV，662,266 细胞 | A | `T/inputs/Melanoma_Xiao_baseline/` | 耗竭标记稀疏 |
| **Chakraborty** | IMC 蛋白 | 6 人 13 FOV，194,299 细胞 | A | `T/inputs/Melanoma_IMC_15124735/Melanoma_singlecell.csv` | CD4 通道过稀 |
| GSE316387 | Xenium 5K | 2 个扫描区 | C | `T/inputs/GSE316387/` | 目录里只有 `.part` 和 `.ranges`；缺芯–患者键 |

### 肝癌

| 数据集 | 平台 | 规模 | 等级 | 入口 | 注意 |
| --- | --- | --- | --- | --- | --- |
| **GSE238264** 新辅助 | Visium | 7 人 7 片（4 应答 / 3 无应答） | A | `J/prepared/anndata/GSE238264/` | 应答标签写在文件名里 |
| **SPARC** | CODEX 蛋白 | 13 人 24 FOV，491,852 细胞 | A | `T/inputs/HCC_SPARC_baseline/` | 物理尺度为名义值 |
| GSE203612 LIHC1 | Visium | 1 片 | A | `V/processed/GSE203612/` | |
| GSE327192 | MERFISH | 肝 8 例（与肺 7 例同库） | B | `P/Project_v5/data_expansion_20260909/raw/spatial/GSE327192/` | 15 个 `cell_metadata` 在盘，没有细胞 × 基因矩阵 |

### 肺癌

肺癌的 A 级数据只有 12 月 7 日组装的 SCP2510（MERFISH，4 名患者，见"扩充库存"），其余需要先组装。

| 数据集 | 平台 | 规模 | 等级 | 入口 | 注意 |
| --- | --- | --- | --- | --- | --- |
| NanoString NSCLC | CosMx | 8 个 flat 包（Lung5×3、Lung6、Lung9×2、Lung12、Lung13），10.5 GiB | B | `P/Project_v5/xenium_cosmx_20260904/raw/cosmx_nsclc/` | 5 个供者编号；R4 只用过 2 个 |
| GSE320142 | Xenium | 1 例，545,933 细胞 | B | 矩阵路径未列出 | 队列其余样本未到盘 |
| 10x Prime 5K | Xenium | 1 供者 | B | `W/CM_validation_20261118_v1/sources/lung_prime5k_10x/` | |
| GSE327192 | MERFISH | 肺 7 例 | B | 同肝癌条目 | 同上 |

### 其他癌种

| 癌种 | 数据集 | 平台 | 规模 | 等级 | 入口 |
| --- | --- | --- | --- | --- | --- |
| 头颈鳞癌 | **GSE301720** | Visium | 8 片 | A | `J/prepared/anndata/GSE301720/` |
| 头颈鳞癌 | Dryad ICB | CosMx | 目录为空，未到盘 | C | `J/raw_data/DRYAD_HNSCC_ICB_COSMX/` |
| 膀胱癌 | **GSE238145** | Visium | 12 个对象，带 `patient_id`、`response` | A | `J/prepared/anndata/GSE238145/` |
| 皮肤鳞癌 | **GSE144239** | legacy ST | 12 片（P2/P5/P9/P10 各 3 张） | A | `V/processed/GSE144239/` |
| 结直肠癌 | 10x 结肠 | Xenium v1 | 肿瘤与非病变各 Base / Add-on，共 4 套 outs | B | `L/Covarnet_ST/raw_data/10x/` |
| 结直肠癌 | GSE280315 | Visium HD | 3 例 CRC + 2 例癌旁 | B | `P/Project_v5/data_expansion_20260909/raw/spatial/GSE280315/` |
| 结直肠癌 | GSE326101 | Visium | 8 个样本 7 名患者，缺坐标文件 | B | `J/raw_data/GSE326101/` |
| 前列腺癌 | 10x HD | Visium HD | 16 µm 139,060 bins / 32 µm 35,438 bins | A- | `J/prepared/anndata/TENX_VISIUM_HD_PROSTATE_FFPE/` |
| 卵巢癌 | GSE203612 | Visium | 2 片 | A | `V/processed/GSE203612/` |
| GIST / 胰腺 / 子宫内膜 | GSE203612 | Visium | 2 + 1 + 1 片 | A | `V/processed/GSE203612/` |

结直肠癌的两套 B 级数据原生件都齐：10x 结肠 Xenium 有矩阵、转录本、细胞和核边界、3D 形态图、HE；GSE280315 每例有 filtered 矩阵、`tissue_positions.parquet`、scalefactors 和图像。组装成 AnnData 就能升到 A。

### 扩充库存（2026-12-07 已解包核对）

解包位置是各原包旁的 `unpacked/`。详细结论见 [规模比对与问题处理](scale_comparison_and_issues.md) 第四节。

| 数据集 | 癌种与平台 | 规模 | 等级 | 还缺什么 |
| --- | --- | --- | --- | --- |
| **GSE303070** | 结直肠癌 + 正常结肠，CosMx 1k | 846,469 细胞，15 例肿瘤（12 pMMR / 3 dMMR）+ 9 例正常，352 FOV | A | 已组装：`P/Project_v5/data_expansion_20260909/processed/GSE303070/GSE303070_CRC_CosMx.raw_spatial.h5ad`；跨 slide 分析限 864 个共有基因 |
| **SCP2510** | NSCLC，MERFISH 479 基因 | 1,459,214 细胞，4 名患者 | A | 已组装：`P/Project_v5/data_expansion_20260909/processed/SCP2510/SCP2510_NSCLC_MERFISH.raw_spatial.h5ad` |
| **GSE310352** | 胰腺癌，CosMx 1k | 660,190 细胞，8 张 slide | B | 文件里没有患者键 |
| GSE299786 / GSE299886 / GSE300007 | 肺腺癌 + 间皮瘤 TMA，CosMx / MERFISH / Xenium | 同一批 TMA 的三平台重复测量 | B | 没有芯–患者键；不能当独立样本 |
| GSE287472 | 肺腺癌，CosMx | 1 例，约 6.4 万细胞 | B | 单例 |
| GSE326101 | MSS 转移性结直肠癌，Visium | 8 个样本 7 名患者 | B | 没有 `tissue_positions` 和 `scalefactors` |
| GSE271689 | NSCLC，GeoMx | 511 个 dcc，区域级 | C | 非坐标级 |
| Dryad 头颈鳞癌 CosMx | — | 目录为空，未到盘 | C | — |

### 非肿瘤参考

10x 淋巴结和心脏 Visium、Kuppe 心脏对象、10x 正常前列腺 Visium、GSE171406（人肾切除 1 片 + 小鼠 3 个模型）、GSE185477（正常肝 1 片）、GSE197023（特应性皮炎 19 片）、GSE178361（正常远端肺 2 片）。都在 `L/Covarnet_ST/analysis/all_st/results/` 下，有 processed 对象。

## 三、按分析类型选数据

| 想做的分析 | 首选 | 可扩展 |
| --- | --- | --- |
| 细胞级邻域、距离、共定位（RNA） | GSE348499 TNBC | Manley ccRCC CosMx；组装后加 10x 结肠 Xenium、NSCLC CosMx |
| 细胞级邻域（蛋白） | NeoTRIP、Xiao、SPARC | Chakraborty（避开 CD4） |
| 空间域、生态位、解卷积 | GSE175540 RCC | Wu、GSE238145、GSE301720、GSE144239、GSE203612 |
| 病理区域与表达联合 | Wu（标注最全）、HER2ST | GSE144239 和 GSE203612 BRCA0 的 image_spatial 对象 |
| 与疗效关联 | GSE238145 膀胱、GSE238264 肝 | Manley CosMx（需先建 FOV–病例桥）；Thrane 有 `response` 列但含义待核 |
| 跨癌种比较 | spot 级：乳腺、肾、肝、头颈、膀胱、皮肤鳞癌、卵巢共 7 类有 A 级数据 | 细胞级 RNA 目前只有乳腺和肾 |
| 分辨率敏感性 | 前列腺 Visium HD 8/16/32 µm | GSE280315 |

跨癌种分析目前只能在 spot 级展开。细胞级 RNA 要覆盖三个以上癌种，得先把肺 CosMx 和结肠 Xenium 组装出来。

## 四、重排时发现的问题

1. **GSE273952 已定位并现场确认**：`P/Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad`（1.1 GB），12 月盘点没有扫到这个目录。
2. **S-BIAD4387 已补齐**（12 月 8 日）：42 张全部到盘并核对通过。
3. **NicheVerse 目录是空的**（0 字节）。
4. **前列腺 HD 的 h5ad 是基因子集**：8 µm 对象为 552,642 bins × 3,983 基因。做模块投射够用，做全转录组分析才需要从盘上的 `binned_outputs.tar.gz` 重建。
5. **GSE203612 在盘 12 个对象，其中 2 个是 PDX**，V4 计的是 10 片。按癌种只有乳腺有 3 片，其余每类 1–2 片。
6. **Manley 的 `seurat_object.Rds` 有两份同体积文件**（`J/raw_data/ZENODO_RCC_COSMX_ICI/` 和 `spatial_expansion_20260904/raw/`，都是 519.2 MB），没有做哈希比对。
7. **Xenium 队列的坐标文件没有被这轮盘点列出。** 盘点脚本按文件名筛选，只抓到 `cell_feature_matrix.h5`。GSE348499 的质心依据的是 12 月 QC 回执，S-BIAD4387 的坐标已确认是每张切片的 `cells.parquet`；GSE320142 不在服务器上。
8. **清单有展示上限。** 历史库 200 个 h5ad 只列了 110 个，所以 HER2ST 的切片数等以服务器上的 manifest 为准。

## 五、建议的下一步

按投入产出排序：

1. 给 23 个 A 级数据集建一张统一的样本表（`dataset_id / patient / section_or_FOV / 坐标单位 / counts 位置`），之后的空间分析都从这张表读入。
2. 组装结直肠癌两套数据和 NSCLC CosMx，补上细胞级 RNA 的癌种覆盖。
3. S-BIAD4387 已于 12 月 8 日下齐并核对；组装 GSE310352 和 NSCLC CosMx（SCP2510 和 GSE303070 已于 12 月 7 日组装）。
