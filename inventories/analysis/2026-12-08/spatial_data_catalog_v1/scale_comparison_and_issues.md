# 数据规模比对与问题处理

日期 2026-12-07。配套文件：[按癌种 × 平台的目录](README.md)、[数据集总表](spatial_datasets.tsv)。

**取证范围**：GSE273952、S-BIAD4387 和前列腺 HD 的结论来自本地保存的预检脚本、准备摘要和样本表；扩充库存的原包已于 2026-12-07 登录服务器解包核对（第四节第 4 条），脚本和原始输出见 `inspect_packages.sh`、`unpack_and_summarize.sh` 及对应的 `_output.txt`。

## 一、别人的规模

| 文章 | 角色 | 空间数据规模 | 癌种 |
| --- | --- | --- | --- |
| Li Hong 组，Cell Reports Medicine 2026，泛癌 Visium 生态位 | 空间数据里直接发现模块 | 373 张 Visium，约 99.3 万 spots；得到 56 个局部细胞程序、13 个复现生态位 | 12 |
| Pan-tumor "Spatial Groups"，Cell Reports Medicine 2026 | 空间数据里直接发现模块 | 262 例肿瘤的 Visium（早期预印本为 96 例） | 18（早期 12） |
| Cho 等，Science 2026，泛癌 TLS 空间图谱 | 空间发现 + 病理 AI | 340 张空间转录组样本 | 12 |
| CAF 空间亚型，Cancer Cell 2025 | 细胞级空间发现 | 7 个平台合计 1,400 万细胞；发现集是 CosMx + MERSCOPE 的 24 张大切片、570 万细胞 | 10（发现集 8） |
| ASTRA 预印本 | 细胞级空间发现 | 400 例肿瘤，1,999 基因面板；8 个复现邻域 | 13 类组织 |
| Phoenix 预印本 2026 | 细胞级 + 病理预测 | Xenium 2,220 万细胞 | 多癌种 |
| CoVarNet（Shi 等，Nature 2025） | 单细胞发现模块，空间只做验证 | 34 张 Visium | 健康组织为主 |
| Barkley 等，Nature Genetics 2022 | 单细胞发现，空间只做验证 | GSE203612，约 10 张 Visium | 约 6 |

规模数字多数来自摘要、新闻稿和检索摘要。CAF 和 CoVarNet 两篇核对了本地 PDF 原文；Barkley 的切片数取自我们服务器上的 GSE203612 对象数。spots 总数只有第一篇查到。

分两类看：**在空间数据里直接发现模块**的文章，spot 级是 260–370 张、12–18 个癌种，细胞级是数百万到两千万细胞；**用单细胞发现、空间只做验证**的文章，10–34 张切片就够。

## 二、我们的规模（2026-12-07 现场核对后）

**spot 级（可直接读入的肿瘤切片）**

| 癌种 | 切片数 | 来源 |
| --- | --- | --- |
| 肾癌 | 45 | GSE175540 24 + GSE273952 19 + GSE210041 2 |
| 乳腺癌 | 45 | HER2ST 36 + Wu 6 + GSE203612 3 |
| 膀胱癌 | 12 | GSE238145 |
| 皮肤鳞癌 | 12 | GSE144239（4 名患者各 3 张） |
| 肝癌 | 8 | GSE238264 7 + GSE203612 1 |
| 头颈鳞癌 | 8 | GSE301720 |
| 黑色素瘤 | 8 | Thrane |
| 卵巢 / GIST / 胰腺 / 子宫内膜 | 2 / 2 / 1 / 1 | GSE203612 |
| **合计** | **144 张，11 个癌种，约 34.3 万 spots** | 另有 2 张 PDX 未计入 |

其中 HER2ST 和 Thrane 是 legacy ST，每片只有 110–708 个 spot，按 spots 算贡献很小。

**细胞级 RNA（可直接读入）**：SCP2510 肺癌 145.9 万、GSE303070 结直肠 84.6 万、10x 乳腺 Xenium 28.7 万、Manley 肾癌 CosMx 19.9 万、S-BIAD4387 肾癌 Xenium 303.2 万，合计约 582 万细胞；另有 GSE348499 乳腺 TNBC 44 人（全细胞数未统计）。覆盖 4 个癌种。

**细胞级蛋白**：NeoTRIP 48.6 万、Xiao 66.2 万、SPARC 49.2 万、Chakraborty 19.4 万，合计约 183 万细胞，3 个癌种。

### 2026-12-08 第二轮之后

补坐标、从 GEO 取回并组装了 9 组数据（明细见 [README](README.md) 的"2026-12-08 第二轮"一节）。可直接读入的规模变为：spot 级 152 张、约 37.2 万 spots、12 个癌种；细胞级 RNA 约 1,172 万肿瘤细胞、7 个癌种；另有结直肠 Visium HD 3 例 159.6 万个 8 µm bin。

对照文献：细胞级已超过 CAF 那篇的发现集（570 万），接近其全集（1,400 万）的量级；spot 级仍只有李宏组 373 张的四成。新的短板是患者键：新增的胰腺、黑色素瘤、肺/卵巢 Xenium 都没有公开的患者对应，只能做切片或 FOV 级分析。

## 三、差距在哪

1. **spot 级切片数约为发现型文章的 40–55%，spots 约为 35%。** 144 张对 260–370 张，34.3 万对 99 万。
2. **癌种数看着接近，实际不均衡。** 肾和乳腺各占 31%，有 4 个癌种只有 1–2 张。每癌种至少 8 张的有 7 个：肾、乳腺、膀胱、皮肤鳞癌、肝、头颈、黑色素瘤。
3. **肺癌和结直肠癌在 spot 级是空白。** 这两个是其他泛癌文章的主力癌种。
4. **细胞级 RNA 的量级已经接近**（582 万对 CAF 发现集的 570 万），但患者数少：肺 4 人、结直肠 15 人、肾 Xenium 10 人，乳腺 10x 和肾 CosMx 都是少数标本；其中一半以上的细胞来自肾癌一个癌种。
5. **作为验证集是够的。** 如果模块来自单细胞（CoVarNet 的路线），144 张是 CoVarNet 34 张的四倍。

所以定位取决于路线：**沿用单细胞发现 + 空间验证，现有数据够用；要改成空间数据直接发现，spot 级需要再补 100 张以上，并补齐肺、结直肠、胃、胰腺等癌种。**

**盘上已有、组装后就能缩小差距的数据**（细胞数为解包后实数）

| 数据 | 癌种 | 规模 | 要做的事 |
| --- | --- | --- | --- |
| SCP2510，MERFISH | 肺癌 | 145.9 万细胞，4 名患者 | 已组装 |
| GSE303070，CosMx | 结直肠癌 | 84.6 万细胞，15 例肿瘤 + 9 例正常 | 已组装 |
| GSE310352，CosMx | 胰腺癌 | 66.0 万细胞，8 张 slide | 补患者键后组装 |
| NanoString NSCLC CosMx | 肺癌 | 8 个包，未解 | 解包组装 |
| 10x 结肠 Xenium + GSE280315 Visium HD | 结直肠癌 | 4 套 + 5 例 | 组装 |
| GSE326101，Visium | 转移性结直肠癌 | 8 个样本 7 名患者 | 还原阵列坐标 |
| S-BIAD4387，Xenium | 肾癌 | 303.2 万细胞，42 张 10 人 | 已下齐并核对 |

前两项已组装，S-BIAD4387 已下齐。再组装 GSE310352 后，细胞级 RNA 约 648 万细胞，覆盖乳腺、肾、结直肠、肺、胰腺 5 个癌种。spot 级的缺口靠盘上数据补不上，需要新下载。

## 四、问题处理

### 1. GSE273952：在服务器上，不用重下

- **位置**：`P/Project_v2/Downstream/0716_Data/raw_geo_supplements/QC_adata/GSE273952_QC_adata.h5ad`，1.1 GB，文件日期 7 月 21 日。2026-12-07 已由用户在服务器上确认存在。
- **内容**：单个合并对象，71,398 spots × 24,146 基因，19 个文库。2026-10-16 的预检逐行核对了全部原始计数，库内无重复坐标、无空 spot。
- **为什么 12 月盘点没找到**：盘点脚本在 `Project_v2/Downstream` 下只扫名字带 spatial / visium 等关键词的子目录，`0716_Data` 不匹配。
- **对象里没有 `obsm/spatial`**：坐标在 `obs` 的 `array_row/col` 和 `pxl_row/col_in_fullres`，用前要写进去。
- **自带标注**：TLS、肿瘤分区，以及应答标签（文库层 9 R / 3 NR / 7 未定）。原始 RAW.tar 和整理过的临床表也在同一目录树下。
- **仍缺**：患者身份桥没有审过，对象里的 `patient_id` 列只有一个取值，样本要靠 `sample_label`（P_1–P_19）区分。
- **已现场确认**：下面这条命令的输出显示文件在盘。

```bash
ssh 旧服务器 'D=${PANCANCER_ROOT}/Project_v2/Downstream/0716_Data/immunotherapy_4cohort_analysis/20260803_v1; grep -o "\"input_h5ad\": *\"[^\"]*\"" $D/outputs/spatial/GSE273952_spatial_contract_audit.json | cut -d\" -f4 | xargs ls -lh'
```

### 2. S-BIAD4387：已续下齐全并核对（2026-12-08）

- **现状**：公开 42 张（9 名未治疗患者 41 张 + 1 名 ICB 后患者 1 张；肿瘤核心 34 张、肿瘤–正常交界 8 张）。到盘完整的 7 张属于 5 名患者（CV1、CV2、CV4、CV5、CV9），另有 7 个 `.part`。
- **原因**：下载脚本 `stage_rcc_xenium.py` 设计成先取每名患者最小的核心切片，后面的没有跑完，不是文件损坏。
- **缺口很小**：余下 35 张的矩阵加质心一共 **1.69 GiB**，最大的单个矩阵 159 MB。
- **2026-12-08 已下载齐全**。第一版续传几乎不前进：服务器的 curl 是 7.29，`--retry` 重试时会把 `.part` 清零。改用 `logs/stage_rcc_xenium_supervisor_20261207b.sh`（不用 `--retry`，逐文件循环续传到大小一致，6 路并发）后约 2.4 小时下完。
- **核对结果**（`verify_SBIAD4387.py`，只读）：42 张共 3,032,235 细胞 × 5,001 基因（含对照探针共 10,029 个特征，全部切片同一面板）；文件大小 42/42 与官方清单一致；矩阵条码与 `cells.parquet` 的 `cell_id` 同序一致且无重复；计数为整数；逐细胞基因计数与 `transcript_counts` 100% 相符；坐标无缺失；零计数细胞 2,426 个。
- **构成**：未治疗肿瘤核心 33 张（9 人，213.6 万细胞）、未治疗肿瘤–正常交界 8 张（7 人，84.6 万细胞）、ICB 后核心 1 张（DI10，5.0 万细胞）。每名患者：CV1 5 张、CV2 4、CV3 5、CV4 5、CV5 4、CV6 5、CV7 5、CV8 2、CV9 6、DI10 1。
- **已合并成一个对象**（2026-12-08，`assemble_SBIAD4387.py`）：`P/Project_v5/data_expansion_20260909/processed/S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad`，3,032,235 × 5,001，约 14.7 亿个非零计数，5.8 GB，sha256 `8510cf31…`，同目录有 `assembly_receipt.json`。`X` 与 `layers['counts']` 为原始整数计数，`obsm['spatial']` 为细胞质心（微米，每张切片各自的玻片坐标系）。
- **还没有的**：只下了矩阵和质心，没有图像、转录本和细胞边界。
- **局限不变**：续下解决的是切片数；12 月试点里 Tph 候选细胞极少是面板和捕获深度的问题，补切片不会改变。

最初的续下命令（留作记录，已被上面的第二版脚本取代）：

```bash
python stage_rcc_xenium.py S-BIAD4387_samples.tsv ${PANCANCER_ROOT}/Project_v5/runs/20261203_tex_spatial_validation/inputs/S-BIAD4387 --workers 3
```

### 3. 前列腺 Visium HD：暂时不必重建

- **现状**：现成的 8 µm 对象是 552,642 bins × **3,983 基因**（4,000 个 CM 映射基因里匹配上的部分）。16 µm 和 32 µm 两套是它的聚合。
- **够用的场景**：把已有模块投射到 HD、做分辨率敏感性比较。这正是当初准备它的目的。
- **需要重建的场景**：在 HD 上做全转录组的空间域发现、找空间可变基因、跑完整的解卷积参考。
- **重建成本低**：3.4 GB 的 `binned_outputs.tar.gz` 就在 `J/raw_data/TENX_VISIUM_HD_PROSTATE_FFPE/`，不用下载，解包后直接读 8 µm 的 filtered 矩阵。
- **判断**：它只是 1 例公开演示标本，对泛癌规模没有贡献。等确实要做全转录组的 HD 分析时再重建。

### 4. 扩充库存的原包：已在服务器上解包核对（2026-12-07）

解包位置是各原包旁的 `unpacked/`，原包没有改动。体积大的转录本和多边形文件留在包里没有解。解包共占约 2.6 GB。

| 数据集 | 癌种与平台 | 核对结果 | 还缺什么 |
| --- | --- | --- | --- |
| **GSE303070** | 结直肠癌 + 正常结肠，CosMx 1k | 846,469 细胞，16 名供者 24 个样本（肿瘤 15 例：12 pMMR / 3 dMMR；正常 9 例），9 张 slide、352 个 FOV。metadata 带全局坐标、MMR、部位、性别、作者细胞类型和 niche 标签 | **已组装**为 `P/Project_v5/data_expansion_20260909/processed/GSE303070/GSE303070_CRC_CosMx.raw_spatial.h5ad`（506 MB）。两版面板，跨 slide 分析限 864 个共有基因；作者标为 QC_fail 的 43,360 个细胞未剔除 |
| **SCP2510** | NSCLC，MERFISH 479 基因 | 1,459,214 细胞，4 名患者（60.8 万 / 52.1 万 / 20.7 万 / 12.3 万）。**已组装**为 `P/Project_v5/data_expansion_20260909/processed/SCP2510/SCP2510_NSCLC_MERFISH.raw_spatial.h5ad`（233 MB） | 坐标单位源文件未注明；面板浅，中位每细胞 38 条转录本、25 个基因 |
| **GSE310352** | 胰腺癌，CosMx 1k（989 基因） | 660,190 细胞，8 张 slide，metadata 带全局坐标 | 文件里没有患者键，要查 GEO 样本注释 |
| **GSE299786** | 肺腺癌 + 间皮瘤 TMA，CosMx 1k | 4 张 TMA，每张约 3.9–6.0 万细胞、36–40 个 FOV | 没有芯–患者键 |
| **GSE299886** | 同一批 TMA，MERFISH 550 基因 | 3 张 TMA，16.5 万 / 20.6 万 / 15.4 万细胞 | 同上 |
| **GSE300007** | 同一批 TMA，Xenium 541 特征 | 3 张 TMA 各有两种分割结果，每次 7.2–14.6 万细胞，含细胞和核边界 | 同上 |
| **GSE287472** | 肺腺癌，CosMx | 1 例，约 6.4 万细胞、251 个 FOV | 单例 |
| **GSE326101** | MSS 转移性结直肠癌（MAYA 试验），Visium | 8 个样本、7 名患者（1 名有治疗前后配对），filtered 矩阵和 HE 图在 | **没有 `tissue_positions` 和 `scalefactors`**，见下 |
| **GSE271689** | NSCLC，GeoMx | 511 个 dcc 文件，区域级 | 不是坐标级数据，未解包 |

几点判断：

- **GSE303070 和 SCP2510 是这批里最有价值的两个**，合计 230 万细胞，把细胞级 RNA 扩到结直肠癌和肺癌。SCP2510 只有 4 名患者，细胞多但患者层分母小。
- **三个 TMA 登录号是同一批组织在三个平台上的重复测量**，GSE300007 里 unimodal / multi_modal 还是同一张 TMA 的两种分割。它们适合做平台和分割的敏感性比较，不能当作独立样本累加。
- **GSE326101 缺空间坐标文件。** Visium 条码对应固定的阵列位置，可以用 10x 的条码白名单还原行列坐标，足够做邻域和空间域分析；但没有 scalefactors，无法与 HE 图做像素配准。疗效标签不在文件名里，要查 GEO。
- **两个 Dryad 目录都是空的**：头颈鳞癌 CosMx（`DRYAD_HNSCC_ICB_COSMX`）只有空的下载片段目录，`DRYAD_KSN02V7B1` 只有空 README。头颈鳞癌 CosMx 实际没有到盘。

### 5. 其余问题

| 问题 | 状态 |
| --- | --- |
| NicheVerse 目录为空 | 未处理。需要时重新下载，目前没有分析依赖它 |
| GSE316387 逐芯 RDS 只有片段 | 未处理。即使下完也缺芯–患者键，优先级低 |
| 两个 Dryad 目录 | 现场确认都是空的，头颈鳞癌 CosMx 没有到盘 |
| Xenium 坐标文件未被盘点列出 | S-BIAD4387 已确认每张切片的坐标是 `cells.parquet`，与矩阵一起下载；GSE348499 的质心文件名仍需现场看一眼 |
| Manley `seurat_object.Rds` 两处同体积 | 未比对哈希。另外发现 `J/prepared/anndata/ZENODO_RCC_COSMX_ICI/` 已有逐 FOV 的 raw_spatial 对象（959 基因，带全局像素坐标），可以直接用，不必从 Rds 转 |
| GSE203612 的 2 张 PDX | 已在总表里与人类切片分开 |

**顺带确认的标签**：GSE301720 头颈鳞癌的 8 张切片在准备摘要里带 Responder / Non-Responder；GSE238145 膀胱癌带 `patient_id`；GSE210041 的两张都是肿瘤–邻近交界。

## 五、建议顺序

1. 组装 SCP2510：已完成（2026-12-07）。逐细胞计数总和与作者 `ntx` 100% 一致，每名患者 1 个文库，患者内无重复坐标，回执在同目录 `assembly_receipt.json`。
2. 导出并组装 GSE303070：已完成（2026-12-07）。846,469 细胞 × 1,322 特征，非本 slide 面板的特征计数为 0，slide 内无重复坐标，回执在同目录 `assembly_receipt.json`。
3. 续下 S-BIAD4387：已完成并核对（2026-12-08），42 张 303.2 万细胞。
4. 查 GSE310352 的患者注释后组装；组装 NSCLC CosMx。
5. 给 GSE326101 还原阵列坐标，并从 GEO 取疗效标签。
6. 如果决定走"空间直接发现"路线，再按癌种缺口检索新的 Visium 队列，优先肺、结直肠、胃、胰腺。

## 来源

- [Pan-cancer analysis of spatial transcriptomics reveals heterogeneous tumor spatial microenvironment（Cell Reports Medicine）](https://www.cell.com/cell-reports-medicine/fulltext/S2666-3791(26)00168-0)
- [中科院新闻稿](https://english.cas.cn/newsroom/research-news/202604/t20260415_1156330.shtml)
- [Pan-tumor spatial transcriptomics reveals conserved properties of tumor organization（Cell Reports Medicine）](https://www.cell.com/cell-reports-medicine/fulltext/S2666-3791(26)00430-1)
- [其早期预印本](https://www.biorxiv.org/content/10.1101/2024.10.18.619136.full.pdf)
- [Pan-cancer spatial atlas of tertiary lymphoid structures（Science）](https://www.science.org/doi/10.1126/science.adz2742)
- [MD Anderson 新闻稿](https://www.mdanderson.org/newsroom/research-newsroom/AI-powered-atlas-of-tertiary-lymphoid-structures.h00-159855345.html)
- [Conserved spatial subtypes and cellular neighborhoods of CAFs（Cancer Cell）](https://www.sciencedirect.com/science/article/abs/pii/S1535610825000832)
- [Phoenix 预印本](https://www.biorxiv.org/content/10.64898/2026.04.25.720812v2.full)
- [ASTRA 预印本](https://www.researchsquare.com/article/rs-11641830)
- [Cross-tissue multicellular coordination and its rewiring in cancer（Nature）](https://www.nature.com/nature-index/article/10.1038/s41586-025-09053-4)
- [S-BIAD4387 官方索引](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-BIAD4387)
- GEO 登录号页面：`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=<GSE 号>`
