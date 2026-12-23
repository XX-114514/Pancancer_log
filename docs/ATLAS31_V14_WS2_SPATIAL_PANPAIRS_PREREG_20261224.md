# Atlas31 L4 v1.4 WS2｜跨癌种状态共变的空间区分：预登记规则（2026-12-24）

- **目的**：对 panpairs 的两条主线（HYPO 髓系–成纤维、ISG 跨谱系），在单细胞/高分辨空间数据里区分**多谱系共同应答／共享组织梯度** 与 **局部空间微环境富集**。
- **性质**：WS2，运行前写定。写本文时已核对面板 `var` 基因表、`obs` 列与 S0 关口表（阶段 0 的事实），**未读取任何空间坐标、未计算任何邻近统计量**。推送本文之后才开始注释与计算。运行后只修代码错误（G-11）。
- **已读卡片**：gene-space、annotation、modules、stats、server。
- **上游**：[panpairs](../runs/20261223_atlas31_panpairs.md)、[WS1 审计](../runs/20261223_atlas31_ws1_audit.md)、[P3.5 空间邻近预登记](ATLAS31_V14_SPATIAL_PROXIMITY_PREREG_20261223.md) 与 [P3 第五步结果](../runs/20261222_atlas31_v14_downstream.md)。
- **G-03**：S0 关口与 TNBC tier-B 注释产物只读复用，既有目录不改动，全部输出写到新运行目录。

## 0. 阶段 0 已确定的事实（决定了本轮能做什么）

关键面板缺口（阶段 0 实测，完整表见运行记录）：

1. **HILPDA 与 SPP1 不在本机任何 Xenium 5K 面板里**（16 个本机来源 + 3 个迁移来源逐一核对；唯一例外是 GSE350571 乳腺有 SPP1）。
2. **CA9 与 BNIP3 不在任何 CosMx 面板里。**
   → 两半代理在成像平台上**严格互斥**：没有任何一套成像面板同时测到 `HILPDA/SPP1` 与 `CA9`。
   **CRC Visium HD（全转录组）是唯一两半都有的数据集**，因此升格为本轮的桥接数据集（仍只作描述，8 µm bin 不是细胞）。
3. **独立非循环缺氧核心在 CosMx 上塌缩**：PDAC/NSCLC CosMx 只有 `NDRG1` 一个（缺 LDHA/PGK1/ADM），CRC CosMx 有 3/4（缺 ADM）。
   PDAC CosMx 另有 `Malignant` 经 S0 判为不可测。→ **Track 2B 第一步在 PDAC CosMx 上无法进行。**
4. **ISG15 不在任何 Xenium 5K 面板**；CosMx 的 I 型集只剩 IFIT1/MX1/OAS1（CRC 另有 IFIT3），II 型集缺 CXCL11/GBP1，缺 IFNL1，缺 MCM2。
5. **角蛋白门控不对称**：KRT8/18/19 在 RCC/MEL 5K **完全缺失**（只有 EPCAM）；TNBC 只有 5101 子集（≈2.90M/3.25M 细胞）有；
   三套 CosMx 全有，**且另有 PanCK 蛋白通道**。
6. **逐细胞标签只有 TNBC 现成**；RCC/MEL/CRC-CosMx/PDAC-CosMx 需要先用仓库内通用注释器在 WEHI 重跑（步骤 WS2-0）。
7. **患者键质量**：MEL 的 15 个键是 region 不是患者；**PDAC CosMx 的 8 个键是 `unknown_slide*`，其中 slide5 / slide5b2 / slide5b3 很可能是同一张切片的三段**，独立单元 ≤6。

## 1. 数据、单元与纳入

**正式检验（患者为统计单元）**：TNBC GSE348499（44）、RCC S-BIAD4387（10，`DI10` 为 Post-ICB，按既有规格**排除在主检验之外**并单独报告）、
MEL GSE316387（15 个 region，按区域计并标注）、CRC GSE303070 CosMx（16 donor，分 pMMR/dMMR，正常组织单独报）、
PDAC GSE310352 CosMx（仅 Track 2B 第二步，单元为切片，并声明 ≤6 独立单元）。
**描述性桥接**：CRC GSE280315 Visium HD（3 瘤 + 2 NAT，4 名患者，P5 两种组织都有）。
**本轮不用**：NSCLC He2022 CosMx（缺 FAP/CA9/LDHA/PGK1，且 5 名患者）、本机 5K 库 16 个来源（**无患者键、S0 未单独关口**，另列为 WS2b）、
MERFISH/IO480/380/结肠面板（缺大部分靶基因）。**不新下载任何数据。**

- 每细胞转录本 < 40 的细胞按既有口径剔除（沿用 S0 的 `MIN_TX = 40`）。
- 一个子群在一张切片里少于 **30 个细胞**时，该切片不进该项检验；网格分解另有格内下限（§3.1）。
- 聚合与重复判定的单元是患者；切片级量先在患者内取中位数，再在患者间看方向。

## 2. 细胞群定义（替代定义，不是精细簇）

沿用 P3.5 的机制：**S0 类合并成广义谱系 + 标志基因阳性（该基因计数 ≥ 1）**。广义谱系的合并规则本文固定：

| 广义谱系 | S0 类 |
|---|---|
| `Mono_Mac` | Mye_Mono + Mye_Mac_MARCO + Myeloid_other |
| `CD8T` | CD8T_Temra + CD8T_Tex（TNBC 上 CD8T_Tex 不可测，只用 CD8T_Temra，显式标注） |
| `CD4T` | CD4T_CXCL13 + CD4T_Treg |
| `EC` | EC_arterial + EC_venous + EC_tip + EC_lymphatic (+ Endothelial_other 若该面板可用) |
| `Fib` | Str_CAF_matrix + Str_CAF_inflam + Str_Fib_PI16 (+ Stromal_other 若可用) |
| `Str_CAF_matrix` | 单独保留（Track 2B 成纤维端） |
| `Malignant` | Malignant（PDAC CosMx 不可测，不用） |

**结论只能说"带这个标志的该谱系细胞"，不能直接说精细簇。** S0 的 F1 与不可测类按 §0 与阶段 0 表逐面板写进结果。

## 3. Track 2A｜ISG：弥漫应答 vs 局部免疫区，I/II 型双轴分离

**绝不把 ISG 合成单一标签**（WS1 Module D：`MonoMac` 内 `IFIT1` 与 `CXCL9` 在双阳患者中 ρ=.079）。两条程序分别定义，分数为**面板内可测基因的阳性个数 ≥ 2**（主口径）与 **≥ 1**（敏感性）：

| 程序 | Xenium 5K 基因 | CosMx 基因 |
|---|---|---|
| Type-I ISG | IFIT1, IFIT2, IFIT3, MX1, RSAD2, OAS1 | IFIT1, MX1, OAS1（CRC 另加 IFIT3） |
| Type-II (IFN-γ) ISG | CXCL9, CXCL10, CXCL11, GBP1, IDO1 | CXCL9, CXCL10, IDO1 |

`STAT1` 两轴共用，**不进任何一个判定集**，只作描述性报告。基因数不同的面板之间不比较效应量大小，只比较方向与是否超对照。

主配对（紧扣 WS1）：Type-I 在 `Mono_Mac × CD8T`（主）与 `Mono_Mac × EC`、`Mono_Mac × Fib`；Type-II 在 `Mono_Mac × EC`、`Mono_Mac × Fib`（主）与 `Mono_Mac × CD8T`。

### 3.1 区域级分解（回答"弥漫 vs 局灶"）

- 每张切片按**固定 200 µm 方格**划分（主口径；敏感性 100 µm / 300 µm），格内细胞数 < 50 的格剔除。
- 每格按 `Malignant` 占比分为**肿瘤巢（≥ 0.5）/ 间质（≤ 0.2）/ 过渡（其余，单独报不进主判）**；PDAC CosMx 无可测 `Malignant`，不做此分区。
- 对每一对谱系，把"多谱系 ISG 同步"分解为两个成分并分别报告：
  1. **患者间整体变异**：患者级两端阳性率的来源内 Spearman（对应 panpairs 口径）；
  2. **同切片格内跨谱系共变**：以格为观测，两端各自谱系内 ISG 阳性率的切片内 Spearman，患者内取中位数后在患者间合并。
- **零分布**：(a) **区内置换**——在同一格内、同一谱系内打乱 ISG 阳性标记 1,000 次；(b) **同谱系阳性率匹配随机基因基线**（见 §3.3）。
- **判读**：成分 2 显著 > 0 且超随机基因基线 → 支持"局灶同区富集"；成分 2 不显著而成分 1 显著 → 支持"弥漫／患者层面共同应答"。两者可并存，报告时不二选一。

### 3.2 多半径细胞邻近

- 统计量同 P3.5：每张切片里 A 群细胞中"半径 r 内至少有一个 B 群细胞"的比例；效应量 log2(观测 / 零分布均值)。
- **半径 15 / 30 / 50 / 80 µm，四个半径地位相同**（修补 P3.5 只在 30 µm 算对照、使 15 µm 的观察无法比较的缺口）。
- 零分布：同切片、同广义谱系内置换阳性标记，候选 1,000 次。

### 3.3 G-43 匹配随机标志对照（硬性，每个半径都做）

- 在 B 端广义谱系内，另取 **30 个**与候选无关、**同谱系内阳性比例与候选标记匹配**的基因作标志，重复主检验，每基因 200 次置换。
- 对照基因池从该面板 `var` 随机抽 400 个基因的阳性率表中按 |阳性率差| 最近选取，排除本轮全部靶基因与 `STAT1`。
- **主判据用基因级聚合的 95 分位**（每个对照基因先算其跨患者中位富集，再在 30 个基因上取 95 分位）；
  **同时报告更严的 (基因 × 患者) 级 95 分位**（P3.5 的修正 9 要求两版都报）。
- **谱系阴性对照**：同一 A 群对 `B_naive`、`Str_Pericyte`，主半径 30 µm。谱系对照不能替代匹配标志对照（G-43）。

### 3.4 上游配体空间溯源

- `IFNG`、`IFNB1` 阳性细胞（Xenium 另有 `IFNL1`）是否空间富集于对应的 Type-II / Type-I 高 ISG 格。
- 检验：高 ISG 格（该切片该程序阳性率上四分位）内的配体阳性细胞比例 vs 其余格，格内置换 1,000 次，患者内中位、患者间合并。
- **同时报检出率**：配体基因在该面板每张切片的阳性细胞数与比例；任一切片阳性细胞 < 30 则该切片不进。
- **分割溢出敏感性**：对配体阳性细胞另按"去掉与相邻细胞质心 < 10 µm 的细胞"重算一遍。
- 预期检出率极低（IFN 配体通常稀疏），**阴性不作为否定，只记为"检出不足，无法检验"**。

### 3.5 平行增殖对照

同一套代码跑 `CD4T` / `CD8T` 的增殖程序（Xenium：MKI67/TOP2A/MCM2；CosMx：MKI67/TOP2A），
按 S0 关口显式标注 T 细胞细类可测性局限（§0 第 7 条与阶段 0 §3）。用于证明统计量不是见谁都正。

## 4. Track 2B｜HYPO 两步法：共享组织梯度 vs 超越梯度的局部富集

**明确标注为代理检验**：单套成像面板不兼有 `HILPDA/SPP1` 与 `CA9`，结论不等同于 `MonoMac_SPP1MacLike_HILPDA` 与 `Fib_MatrixCAFLike_CA9` 这两个精确簇。

| 平台 | 髓系端代理 | 成纤维端代理 |
|---|---|---|
| Xenium 5K（TNBC / RCC / MEL） | `Mono_Mac` 内 `SLC2A1 & BNIP3`（主，WS1 PPV 37.9% / FPR 3.0%）；辅报单 `SLC2A1`（F1 .353） | `Str_CAF_matrix` 内 `CA9`（主，PPV 65.7% / FPR 0.77%）与 `CA9 & FAP`（PPV 71.9%）；`COL11A1` 不用 |
| CosMx 1k（CRC 分 pMMR/dMMR、PDAC） | `Mono_Mac` 内 `HILPDA & SPP1` 与 `SPP1 & SLC2A1`（**禁止单用 `SPP1`**，WS1 FPR 52.5%） | `Str_CAF_matrix` 内 `SLC2A1` 与 `HILPDA`（反向互补代理） |
| CRC Visium HD 8 µm | 描述性：`HILPDA`、`SPP1` | 描述性：`CA9`、`FAP` |

**上皮溢出扣除（WS1 发现 39% `Fib_CA9` 含低丰度角蛋白）**，逐平台按可得性执行并分别报告：
- TNBC（5101 子集）、三套 CosMx：剔除 `EPCAM` 或 ≥2 个 `KRT8/18/19` 阳性的细胞；CosMx 另以 `Mean.PanCK` 上四分位作**正交蛋白门控**敏感性。
- RCC / MEL：只能用 `EPCAM`，**另以"到最近 `Malignant` 或 `Epithelial_nonmalignant` 细胞距离 < 15 µm"作替代扣除**，并声明角蛋白版本在这两个面板上无法复现（TNBC-only 敏感性）。
- 三档一并报告：未扣除 / EPCAM(+KRT) 扣除 / 距离扣除。

### 4.1 第一步：共享组织梯度（统计单元为患者）

自变量两个，分别检验：
1. **血管距离**：到最近 `PECAM1` 或 `CDH5` 阳性内皮细胞（且 S0 标签属 `EC`）的欧氏距离，按 0–20 / 20–50 / 50–100 / 100–200 / >200 µm 分档。
2. **周围恶性细胞的独立非循环缺氧分数**：半径 50 µm 内 `Malignant` 细胞的 `LDHA/PGK1/NDRG1/ADM` 阳性个数均值（**严禁含 CA9/HILPDA/SPP1**；CRC CosMx 用 3 基因变体并标注；PDAC CosMx 无法计算，跳过第一步）。

检验：两类缺氧代理细胞在各自谱系内的阳性率是否**随梯度同向升高**。
统计量为切片内档间 Spearman（档序 vs 阳性率），患者内中位、患者间合并，**来源内置换 9,999 次**（G-10：只解读置换 p 与匹配基因零分布 p，不解读模型 SE/Wald/CI）。
两端同向升高且均超匹配随机基因基线 → **共享组织梯度成立**。

### 4.2 第二步：梯度内残余局部富集

- **分层**：血管距离分档 × 肿瘤/间质分区 × 局部细胞密度三分位（50 µm 内细胞数）× 独立缺氧三分位。层内细胞 < 100 的层剔除。
- 在每层内重复 §3.2 的邻近统计量（15/30/50/80 µm），零分布为**同层内置换**阳性标记 1,000 次。
- 必须**同时**超过 (a) 同层置换零分布与 (b) §3.3 的匹配随机标志 95 分位（基因级为主判，(基因×患者) 级另报）。
- **若只有第一步成立**，结论明确限定为"**共享组织缺氧梯度**"，不主张局部微环境富集。

### 4.3 为 WS3 输出的量

各队列逐切片、逐患者的两端阳性率、双阳率与效应量（聚合后），供湿实验估算样本量。

## 5. 多重性与判据

- **maxT 家族按平台 × track 分别校正**（G-40：样本量差好几倍的组不放进同一个 maxT；本轮 TNBC 44 患者 vs PDAC ≤6 单元相差近 8 倍，共用一个 maxT 必然把阈值推到最小组的零分布上）。
  每个家族 = 该平台该 track 下的全部半径 × 全部配对。置换指标跨检验对齐。
- **置换 p 的下限按 G-19 报告**：候选 1,000 次 → `p < 1/1001`，写出 nboot，不写"极显著"；梯度检验 9,999 次 → `p < 1/10000`。
- **一个配对在某个平台"通过"需同时满足**：
  1. 患者级效应量中位数 > 0；
  2. 家族内 maxT 校正后 p < 0.05；
  3. 超过 §3.3 的匹配随机标志基因级 95 分位；
  4. 方向一致的患者 ≥ 60% 且不少于 3 个患者（MEL 按区域计并标注）。
- **配对级判定**：可测平台中至少 2 个通过记"空间上得到支持"，1 个记"部分"，0 个记"空间上未得到支持"。
- **Track 2B 的最终判定是两步联合的**：第一步成立 + 第二步不成立 = "仅共享梯度"；两步都成立 = "梯度之上另有局部富集"；第一步不成立则第二步不单独解释。

## 6. 执行（WEHI 约定）

- **WS2-0（前置）**：用仓库内通用注释器在 `${PC_SPATIAL_ENV}` 下重跑 RCC / MEL / CRC-CosMx / PDAC-CosMx 的逐细胞 S0 类预测（TNBC 复用既有 `cells_pred_PRIVATE.pkl`，只读）。本步读坐标但**不计算任何邻域统计量**，产物写新目录。
- 环境变量强制 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`（G-20），作业前后各记一次本账户线程总数。
- `sbatch -c 4` 及以上，**显式给定时限**（G-39）；运行目录写 scratch，仅聚合快照进 labshare 与仓库。作业日志第一行记 `repo_commit` 与 `dirty` 计数。
- **先合成测试再实跑**：为 (a) 网格分解、(b) 两步梯度条件置换、(c) G-43 全半径对照，各写合成单元测试（植入已知效应 + 随机零效应），全部通过后才投真实数据作业。
- 脚本 `scripts/atlas31_v14/ws2_spatial_*.py` 与单测；报告 `runs/20261224_atlas31_ws2_spatial.md`；快照 `runs/snapshots/20261224_ws2_spatial/`（**无患者行、无坐标、无绝对路径**，G-30）。

## 7. 不作的主张与已知弱点（都要写进结果）

- **代理不是簇。** §2 与 §4 的"谱系 + 标志阳性"既不是 panpairs 里的精细簇，也不是 WS1 审计的那两个 B 级簇。
- **两半代理互斥。** Xenium 与 CosMx 检验的是同一假设的两个不同投影；两者都阳性也不等于同一群细胞。
- **分割溢出使邻近富集系统性偏正**，所以 G-43 对照是必需的、不是可选的；本轮仍不是分子级邻近。
- **癌种与平台不匹配。** panpairs 覆盖 12–15 个癌种代码，本轮成像只有 TNBC、RCC、MEL、CRC、PDAC 五种；全不通过也不能推广为"在所有癌种里不成立"。
- **PDAC CosMx 独立单元 ≤ 6 且无真实患者键、无可测 `Malignant`**，其结果只作方向性参考。
- **MEL 无患者键**，15 个单元按区域计，区域间不独立。
- **Visium HD 的 8 µm bin 不是细胞**，只作描述，不作人群推断，也不进 maxT 家族。
- **IFN 配体检出率可能过低**，阴性记为"无法检验"。
- 相邻不等于相互作用；本轮没有蛋白（除 CosMx 的 PanCK 门控）、没有下游应答、没有功能扰动。
- 不做 niche 发现，不与已发表 niche 结论比较。

## 8. 与既有规则的关系

G-25 规定空间数据不在主服务器新下载、不新开运行——本轮全部在第二台空间服务器（WEHI）上执行，不下载任何数据，符合该规则。

---

# 附录：阶段 0 只读盘点与面板核对（本预登记的事实基础）

G-02 并行会话检查：仓库内无 WS2 相关提交或日志，`runs/` 无 WS2 目录，无人重复。

## 1. 磁盘上实际已到位的空间数据

### 1.1 迁移集（有统一 `patient_key`/`sample_key`/`section_key`，可做患者单位统计）

| 数据集 | 平台 | 细胞 | 面板基因 | 患者键 | 切片 | 深度 p50 | 可用分层 |
|---|---|---:|---:|---:|---:|---:|---|
| TNBC GSE348499 | Xenium 5K | 3,251,882 | 5,101 / 5,001 混合 | 44 | 44 | 131 | `response` pCR/RD；`panel` 5101=2.90M、5001=0.36M |
| RCC S-BIAD4387 | Xenium 5K | 3,032,235 | 5,001 | 10 | 42 | 584 | `treatment` Post-ICB 仅 `DI10`（50,324 细胞）；`region` 核心/交界 |
| MEL GSE316387 | Xenium 5K | 1,118,184 | 5,001 | 15（**均为 region，非真实患者**） | 15 | 326 | `genotype` NF1 mut/WT |
| CRC GSE303070 | CosMx 1k | 846,469 | 1,322 | 16 donor | 9（多路复用） | 175 | `MMR status` pMMR/dMMR；`Sample_type` T/N；**含 PanCK/CD68/CD45/CD3 蛋白通道** |
| PDAC GSE310352 | CosMx 1k | 660,190 | 989 | **8 个 `unknown_slide*`，无真实患者键** | 8 | 146 | 含 PanCK 蛋白通道 |
| NSCLC He2022 | CosMx 960 | 800,327 | 980 | 5 | 8（含技术重复） | 197 | 含 PanCK 蛋白通道 |
| CRC GSE280315 | Visium HD 8 µm | 2,518,890（5 文件） | 18,085（全转录组） | 4（P1/P2/P5 瘤，P3/P5 NAT） | 5 | — | 作者反卷积标签 `DeconvolutionLabel1/2`、`MacrophageSubtype`、`Periphery` |

其余迁移面板（MERFISH 479、Xenium IO 480 ×3、Xenium 380、结肠基础面板）缺 WS2 所需的大部分靶基因，本轮不用。

### 1.2 WEHI 本机 5K 库（`${XENIUM_DATA_ROOT}/processed/h5ad_5k`）

16 个来源、173 个切片、18.9M 细胞，全部 5001/5006/5101 面板：
10x public ×5（乳腺/宫颈/黑色素瘤/卵巢/前列腺）、GSE311609 NSCLC(6)、GSE313662 PDAC(6)、GSE316387 MEL(15)、
GSE326226 膀胱(5)、GSE332850 HCC(8)、GSE343063 SCLC(6)、GSE343070 PDAC(66，**含作者注释** `major_clusters`/`subclusters`/`tissue_types`)、
GSE347080 LCNEC(5)、GSE348499 TNBC(44)、GSE350571 乳腺(6)、GSE352662 MEL(1)。

**限制：这些文件的 `obs` 只有 `sample_id`/`source`/`context`，没有 `patient_key`**，且 S0 关口未对这些来源单独跑过。
GSE316387、GSE348499 与迁移集重复（同一 GEO 系列，另一套切分）。

### 1.3 本机早期面板库（`processed/h5ad`）与未入库项

已入库 8 个队列（C05 Prime5K lung 278k/5001 基因、S18 GSE300147 HNSCC 17 切片 1.15M/476、S16 LUAD-meso 6/339、
S07 breast 2/313、S10/S11/S12 IO480、C11 skin）。
**`raw/` 有但 `processed/` 无 h5ad：`S20_GSE299786_CosMx_LUAD_meso`、`S21_GSE287472_CosMx_LUAD`、`S22_GSE299886_MERFISH_LUAD_meso`、`S23_GSE328481_LUAD_spatial`、`V01_GSE273952_Visium_ccRCC`。**
（V01 的处理版在迁移集 `GSE273952` 中存在。）

### 1.4 既有 S0 关口与注释产物

- **在本机**：`20261208_spatial_reference_annotation_S0_v1` 全部 135 个文件（9 个面板的 `genes.txt`/`depth.npy`、关口判定、`export_gate/*.final_labels.tsv`、461 MB scRNA 参考 `ref_counts.npz`+`ref_obs.tsv.gz`+`ref_genes.txt`）。
- **在本机**：`20261209_spatial_tierB_TNBC_pilot_v1`，含 **TNBC 的逐细胞预测 `cells_pred_PRIVATE.pkl`（34 类，预测 2,636,052 / 低深度 615,830）** 及通用注释脚本。
- **不在本机（关键缺口）**：`20261216_spatial_layered_annotation_v1` 与 `atlas31_v14_spatial_20261223` 均未迁移。
  即 `spatial_prox.py` 依赖的 `cells_layered_PRIVATE.pkl` 只有 TNBC 一份等价物，**RCC / MEL / 三套 CosMx 的逐细胞标签需要在 WEHI 重跑**。
  重跑所需的一切（S0 参考 + 关口 + 仓库内通用注释器 `scripts/F9_spatial_replication_RCC_MEL_v1/10_annotate_panel.py`）都已在本机，**不需要再向旧服务器要数据**。

## 2. 逐面板靶基因核对（只读 `var`）

`+` = 在面板内，`.` = 不在。

| 基因组 | TNBC 5K | RCC 5K | MEL 5K | CRC CosMx | PDAC CosMx | NSCLC CosMx | CRC VisiumHD |
|---|---|---|---|---|---|---|---|
| **I 型 ISG** IFIT1/2/3, MX1, RSAD2, OAS1 | 全 + | 全 + | 全 + | IFIT1,IFIT3,MX1,OAS1（缺 IFIT2,RSAD2） | IFIT1,MX1,OAS1 | IFIT1,MX1,OAS1 | 全 + |
| ISG15 | **.** | **.** | **.** | + | + | + | + |
| **II 型 ISG** CXCL9/10/11, STAT1, GBP1, IDO1 | 全 + | 全 + | 全 + | 缺 CXCL11,GBP1 | 缺 CXCL11,GBP1 | 缺 CXCL11,GBP1 | 全 + |
| **上游配体** IFNG / IFNB1 / IFNL1 | +/+/+ | +/+/+ | +/+/+ | +/+/**.** | +/+/**.** | +/+/**.** | +/+/+ |
| **髓系 HYPO** SLC2A1 / BNIP3 / HILPDA / SPP1 | +/+/**.**/**.** | +/+/**.**/**.** | +/+/**.**/**.** | +/**.**/+/+ | +/**.**/+/+ | +/**.**/+/+ | +/**.**/+/+ |
| **成纤维 HYPO** CA9 / FAP / COL11A1 | +/+/+ | +/+/+ | +/+/+ | **.**/+/+ | **.**/**.**/+ | **.**/**.**/+ | +/+/+ |
| **独立非循环缺氧核心** LDHA/PGK1/NDRG1/ADM | 全 + | 全 + | 全 + | LDHA,PGK1,NDRG1（缺 ADM） | **仅 NDRG1** | **仅 NDRG1** | PGK1,NDRG1,ADM（缺 LDHA） |
| **血管** PECAM1 / CDH5 | +/+ | +/+ | +/+ | +/+ | +/+ | +/+ | +/+ |
| **上皮门控** EPCAM / KRT8 / KRT18 / KRT19 | 全 +（仅 5101 子集，≈2.90M 细胞） | **仅 EPCAM** | **仅 EPCAM** | 全 + | 全 + | 全 + | EPCAM,KRT19（缺 KRT8） |
| **增殖对照** MKI67 / TOP2A / MCM2 | 全 + | 全 + | 全 + | 缺 MCM2 | 缺 MCM2 | 缺 MCM2 | 全 + |

本机 5K 库 16 个来源逐一核对结果与上表 Xenium 列一致：**HILPDA 全部缺失；SPP1 仅 GSE350571（乳腺，6 切片）有**；
KRT8/18/19 仅 GSE348499（5101 变体）与 GSE350571（KRT8/KRT19）有；其余靶基因全含。

## 3. S0 关口：WS2 所需细胞类在各面板的可测性（F1 = 2·recall·precision/(recall+precision)）

| 类 | TNBC 5K | RCC 5K | MEL 5K | CRC CosMx | PDAC CosMx |
|---|---|---|---|---|---|
| Mye_Mono | 可用 .70 | 可用 .73 | 可用 .72 | 可用 .70 | 可用 .70 |
| Mye_Mac_MARCO | 可用 .67 | 可用 .70 | 可用 .70 | 可用 .68 | 可用 .66 |
| Myeloid_other | 可用 .76 | 可用 .78 | 可用 .78 | 可用 .75 | 可用 .75 |
| CD8T_Temra | 可用 .67 | 可用 .71 | 可用 .71 | 可用 .68 | 可用 .68 |
| CD8T_Tex | **不可测 .64** | 可用 .67 | 可用 .67 | 可用 .66 | 可用 .65 |
| CD4T_CXCL13 / CD4T_Treg | 可用 .77/.82 | 可用 .82/.87 | 可用 .80/.86 | 可用 .76/.82 | 可用 .74/.81 |
| T_NK_other | 可用 .82 | **不可测 .59** | **不可测 .66** | **不可测 .63** | **不可测 .62** |
| EC_arterial/venous/tip/lymphatic | 全可用 .69–.95 | 全可用 .73–.97 | 全可用 .71–.98 | 全可用 .69–.97 | 全可用 .68–.97 |
| Endothelial_other | 可用 .67 | **缺** | **缺** | 不可测 .59 | 不可测 .59 |
| Str_CAF_matrix | 可用 .63 | 可用 .66 | 可用 .65 | 可用 .64 | 可用 .64 |
| Str_CAF_inflam / Str_Fib_PI16 / Str_Pericyte | 全可用 | 全可用 | 全可用 | 全可用 | 全可用 |
| Malignant | 可用 .72 | 可用 .75 | 可用 .79 | 可用 .95 | **不可测 .60** |
| Epithelial_nonmalignant | 可用 .81 | 可用 .83 | 可用 .92 | 可用 .86 | 可用 .70 |

**T 细胞细类局限（按要求显式标注）**：没有任何面板有经 S0 验证的"广义 CD8T"类；
广义 CD8/CD4 分母只能由细类合并（CD8T_Temra + CD8T_Tex、CD4T_CXCL13 + CD4T_Treg），
而 `T_NK_other` 在除 TNBC 外的四个面板上都不可测，意味着**被合并掉的那部分 T/NK 细胞无法定位**，
CD8 侧分母在 RCC/MEL/CosMx 上系统性偏窄。TNBC 另有 `CD8T_Tex` 不可测。

## 4. 环境与资源

- `${PC_SPATIAL_ENV}`：python 3.x + sklearn 1.9.1、scipy 1.17.1、numpy 2.4.6、pandas 2.3.3、anndata 0.12.19、h5py — 注释器与邻近检验所需依赖齐备。
- 存储：labshare 已用 88%，剩约 1.3 TB；inode 1% 使用；本项目目录现 670,685 个文件（对照 2M 上限）。
  → 运行目录写 scratch（剩 243 TB），仅聚合快照进 labshare 与仓库。
- Slurm：本账户当前 4 个 RUNNING（含用户自己的 Google Drive 上传 `gd-spatial2`，不触碰）、4 个 PENDING（均为 `BeginTime` 自续作业，非 `Priority` 堵塞）；集群无 `TimeLimit=UNLIMITED` 作业排在前面（G-39 通过）。
- 线程：本账户当前 73 个线程（G-20 基线，运行中会再记一次）。
