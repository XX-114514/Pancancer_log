# 2026-12-24｜Atlas31 L4 v1.4 WS2 空间验证（WEHI 第二台空间服务器）

## 用户要求

在 WEHI 上启动 WS2：对 panpairs 与 WS1 审计锁定的两项生物学问题，用单细胞/高分辨空间数据区分
**多谱系共同应答／共享组织梯度 vs 局部空间微环境富集**。
先做阶段 0（只读盘点与面板基因核对，严禁读取坐标或计算邻近统计量），整理队列清单与预登记草案交用户确认；
确认后提交预登记并投递 Slurm 作业。两条主线：Track 2A（ISG 弥漫 vs 局灶、I/II 型双轴、上游配体溯源、增殖对照）、
Track 2B（HYPO 两步法：共享梯度 vs 梯度内残余局部富集）。

## 开始前的项目状态

- `origin/main` = `81a5a4ce`。本地 clone 落后 435 个提交且有 3 处未提交修改（`scripts/v7_cm_blisa/jobs/*.sbatch` ×2、未跟踪 `scripts/nmf_benchmark/`），
  按 G-01/G-30 全部内容读自 `origin/main`，写入用 `origin/main` 的临时 worktree。
- G-02 并行会话检查：仓库内无 WS2 相关提交、`runs/` 无 WS2 目录、日志无相关条目 → 无人重复。
- 上游：panpairs（12-23）与 WS1 审计（12-23）均已完成并推送；P3 第五步空间邻近 0/2 通过，教训写成 G-43。

## 已读卡片与文档

卡片：`gene-space`、`annotation`、`modules`、`stats`、`server`（全部读自 `origin/main`）。
文档：`GUARDRAILS.md`、`docs/WEHI_SERVER_WORKFLOW.md`、`scripts/wehi_xenium/README.md`、
`runs/20261223_atlas31_panpairs.md`、`runs/20261223_atlas31_ws1_audit.md`、
`docs/ATLAS31_V14_SPATIAL_PROXIMITY_PREREG_20261223.md`、`runs/20261222_atlas31_v14_downstream.md`（P3 第五步与失败/修正全节）、
复用参考代码 `scripts/atlas31_v14/spatial_prox.py`、`spatial_control_genes.py`、`spatial_combine.py`，
以及 `scripts/F9_spatial_replication_RCC_MEL_v1/10_annotate_panel.py`（通用面板注释器）。

## 阶段 0：只读盘点与面板核对

读取范围限于：面板 `var` 基因名表、`obs` 列名与分类标签计数、既有 S0 关口聚合表、QC 汇总表、迁移清单。
**未读取任何空间坐标，未计算任何邻近统计量。**

完整结果见[预登记附录](../../../docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md)。关键发现：

1. **逐细胞标签只有 TNBC 现成。** `20261216_spatial_layered_annotation_v1` 与 `atlas31_v14_spatial_20261223` 均**未迁移**到 WEHI
   （12-09/12-10 的 43 项迁移早于这两次运行）。本机只有 `20261209_spatial_tierB_TNBC_pilot_v1/annot/cells_pred_PRIVATE.pkl`。
   重跑所需的一切都在本机（S0 参考 461 MB + 9 个面板关口 + 仓库内通用注释器），**不需要再向旧服务器要数据**；
   新增前置步骤 WS2-0 重跑 RCC / MEL / CRC-CosMx / PDAC-CosMx 的逐细胞 S0 类预测。
2. **两半 HYPO 代理在成像平台上严格互斥**：HILPDA 与 SPP1 不在本机任何 Xenium 5K 面板（16 个本机来源逐一核对，唯一例外 GSE350571 有 SPP1）；
   CA9 与 BNIP3 不在任何 CosMx 面板。`SLC2A1 & BNIP3` 与 `CA9`/`CA9 & FAP` 在三套 Xenium 5K 上确实全含，证实 WS1 的判断。
3. **CRC Visium HD（全转录组 18,085 基因）是唯一两半都有的数据集**，升格为本轮唯一桥接数据集（仍只作描述，8 µm bin 不是细胞）。
4. **独立非循环缺氧核心在 CosMx 上塌缩**：PDAC/NSCLC CosMx 只有 `NDRG1`（缺 LDHA/PGK1/ADM），CRC CosMx 有 3/4（缺 ADM）；
   PDAC CosMx 另有 `Malignant` 经 S0 判为不可测 → **Track 2B 第一步在 PDAC CosMx 上无法进行**，该面板只进第二步。
5. **角蛋白门控不对称**：KRT8/18/19 在 RCC/MEL 5K 完全缺失（只有 EPCAM）；TNBC 只有 5101 子集（≈2.90M/3.25M 细胞）有；
   三套 CosMx 全有且另带 `Mean.PanCK` 蛋白通道（正是 WS1 要求湿实验用的 Pan-CK 门控）。
   → WS1 那条 39% 角蛋白发现只能在 TNBC 上复现；RCC/MEL 改用 EPCAM + 上皮距离替代扣除，三档一并报。
6. **ISG15 不在任何 Xenium 5K 面板**（I 型集定为 6 基因）；CosMx 的 I 型只剩 IFIT1/MX1/OAS1（CRC 另有 IFIT3），
   II 型缺 CXCL11/GBP1，缺 IFNL1，缺 MCM2。IFNG/IFNB1 在 CosMx 都有。
7. **患者键质量参差**：MEL 的 15 个键是 region；**PDAC CosMx 的 8 个键是 `unknown_slide*`，其中 slide5/5b2/5b3 很可能是同一张切片的三段**，独立单元 ≤6。
   RCC 的 Post-ICB 单元确认只有一个（50,324 细胞），按既有规格排除出主检验。
8. **T 细胞细类可测性局限**：没有任何面板有经 S0 验证的广义 CD8T 类；`T_NK_other` 在除 TNBC 外的四个面板上都不可测（F1 .59–.63），
   CD8 侧分母系统性偏窄；TNBC 则是 `CD8T_Tex` 不可测。
9. **本机 5K 库另有 16 个来源 / 173 切片 / 18.9M 细胞 / 9 个癌种**（含 GSE343070 PDAC 66 切片带作者注释），
   但 `obs` 只有 `sample_id`、无患者键、S0 未单独关口 → 单列为 WS2b，不进本轮。
10. `raw/` 里 **S20_GSE299786、S21_GSE287472、S22_GSE299886、S23_GSE328481、V01_GSE273952 五套尚无 processed h5ad**
    （V01 的处理版在迁移集 `GSE273952` 中存在）。
11. 资源：labshare 已用 88%（剩约 1.3 TB）、inode 1%、本项目目录 670,685 个文件（对照 2M 上限）
    → 运行目录写 scratch，仅聚合快照进 labshare 与仓库。
    Slurm 无 `TimeLimit=UNLIMITED` 作业排在前（G-39 通过）；本账户基线 73 个线程。
    `${PC_SPATIAL_ENV}` 依赖齐备（sklearn 1.9.1、scipy 1.17.1、numpy 2.4.6、pandas 2.3.3、anndata 0.12.19、h5py）。

## 预登记的设计决定（用户 2026-12-24 确认）

- 正式检验范围：TNBC、RCC（排 Post-ICB 单元）、MEL（按区域）、CRC CosMx（分 pMMR/dMMR）、PDAC CosMx（仅第二步）；
  CRC Visium HD 作描述性桥接。排除 NSCLC He2022 CosMx（缺 FAP/CA9/LDHA/PGK1 且仅 5 患者）与本机 5K 库。
- **maxT 按平台 × track 分别校正**（G-40）：TNBC 44 患者 vs PDAC ≤6 单元相差近 8 倍，共用一个 maxT 会把阈值推到最小组的零分布上，
  P3.5 的 CM03 正是这样失败的。
- **G-43 对照 30 个基因、四个半径（15/30/50/80 µm）全做**；主判据用**基因级**聚合 95 分位，同时报 (基因×患者) 级严格版
  （修补 P3.5 只在 30 µm 算对照的缺口，并执行其修正 9 的两版并报要求）。
- 置换 p 按 G-19 报下限与 nboot；关联检验只解读置换 p 与匹配基因零分布 p（G-10）。

## 修改过的文件

- 新增 `docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md`（预登记 + 阶段 0 附录），**在读取任何坐标之前提交并推送**（G-11）。
- 新增本任务日志；更新 `logs/daily/2026/2026-12-24.md`。

## 验证

- G-30 路径扫描：预登记与日志中无绝对路径、主机名、用户名、患者行。
- 预登记推送后才开始 WS2-0 注释与任何坐标读取。

## 未验证内容

- 本次提交时尚无任何真实空间计算结果；脚本、合成单元测试与 Slurm 作业在预登记推送之后交付。

## 尚未解决的问题

- 本机 5K 库（WS2b）的患者键需要从 GEO 元数据另行构建，S0 关口也需对这些来源补跑。
- `raw/` 中五套未入库数据集的处理优先级待定。

## 建议的下一步

1. 写 `scripts/atlas31_v14/ws2_spatial_*.py` 与合成单元测试（网格分解、两步梯度条件置换、G-43 全半径对照）。
2. 单测全通过后投递 WS2-0 注释作业（RCC / MEL / CRC-CosMx / PDAC-CosMx），再投 Track 2A / 2B 主作业。
3. 完成后写 `runs/20261224_atlas31_ws2_spatial.md` 与 `runs/snapshots/20261224_ws2_spatial/`。

## 建议的 Git commit message

`Pre-register Atlas31 v1.4 WS2 spatial separation of shared gradient vs local enrichment`

## 失败尝试与修正

### R1：预登记的格级零分布写错（2026-12-24，推送 `2bbda236` 之后、读取任何坐标之前）

写代码时发现 §3.1 区域级分解与 §3.4 配体溯源的零分布定义是**设计错误**：两处的统计量都是格级的量，
而规则写的是「在同一格内、同一谱系内打乱阳性标记」——格内置换是该格的一个重排，**每格的阳性个数逐格不变**，
零分布与观测恒等，检验退化、完全不提供信息。§4.1 则漏写了置换对象。
这与 G-19 记录过的「置换单位必须与统计量聚合层级匹配」是同一类问题。

已改为：格级统计量用格级置换（§3.1 切片内打乱格配对，§3.4 切片内打乱格的高/非高 ISG 标签），
§4.1 改为切片内、谱系内打乱细胞的距离档归属；**细胞级**邻近检验（§3.2、§4.2）保留原口径不变，那里层级本就匹配。
修订早于任何坐标读取与任何效应量计算，原文与修订并列保留在预登记 §9（G-11）。

### R2：完整四因素分层在数值上产出零个可检验层（合成烟雾测试发现）

5 档距离 × 3 分区 × 3 密度 × 3 缺氧 = 最多 135 层，每层要 ≥100 细胞且两端各 ≥30 细胞，合成运行得到零层。
已预先固定一条**只按细胞数回退**的阶梯（`L0_full` → `L1_no_density` → `L2_hypo_median` → `L3_coarse_distance` → `L4_compartment_only`），
取第一个给出 ≥3 个可检验层的档位并逐检验报告档位；`L4` 仍为零则报「不可检验」，不再放宽。档位选择不看任何效应量。

### R3：两处实现层缺陷

1. **自配对偏倚**（沿袭自 P3.5 的 `spatial_prox.py`）：A 与 B 是同一池内互斥子集时，观测永不自配对而零分布会，
   合成实测使富集偏负 0.15–0.24 log2。已在统计量构造前无条件把 A 细胞移出 B 池。
   P3.5 未撞上是因为其 A 群总在与池不同的谱系里——但它的**谱系对照**路径本可受影响，其「对照全为负（−0.08 到 −1.31）」
   的解读里可能混有这一项结构性偏负，已在本轮记录。
2. **三分位在强结并变量上塌陷**：独立缺氧分数把大量取值堆在 0，分位边界等于最小值时底层为空（合成实测）。
   已改为按唯一值累计占比下沿分组、同值不拆、占比 <5% 的层不成立，并报告实际层数。

### 合成测试与烟雾运行结果

`test_ws2_spatial.py` 37 个用例全部通过（网格分解 6、两步梯度 12、G-43 全半径对照 9、报告与口径 10）。
端到端烟雾运行在两套合成面板（Xenium 风格与 CosMx 风格，各 16,000 细胞 / 4 切片 / 2 患者）上跑通
Track 2A、Track 2B 与 combine，纯噪声数据下全部正确判为阴性，maxT 按平台 × track 分家生效。

## WS2-0 与主作业投递（2026-12-24）

运行目录在 scratch（labshare 已用 88%，只把聚合快照放仓库）。作业日志首行记 `repo_commit` 与 `dirty=0`；
每个作业前后各记一次本账户线程总数（G-20，实测 4–8）。

- **WS2-0 注释（array 4 项，`-c 8`，12 小时时限）**：RCC / MEL / CRC-CosMx / PDAC-CosMx 全部完成。
  MEL 预测 1,037,739 细胞，与旧服务器 P3.5 记录的「103.8 万」一致，是一次有用的跨服务器复现核对。
  训练精度 RCC/MEL ≈ .82，CosMx ≈ .77–.78（面板基因少）。TNBC 复用 12-09 tier-B 注释（只读，G-03）。
- **主作业（array 9 项，`-c 4`，24 小时时限）**：TNBC/RCC/MEL/CRC 各跑 2A 与 2B，PDAC 只跑 2B。

### 失败与修正（续）

- `sbatch` 脚本里用 `source "$(dirname "$0")/env.sh"` 取不到环境文件：调度器把脚本复制到自己的 spool 目录执行，
  `$0` 指向那份副本。四项全部秒退。改为绝对路径后重投，无其他影响。
- TNBC 的 12-09 注释表没有 `section` 列（早于通用注释器）。TNBC 一人一片（44 对 44，键相同），
  故以患者键代替切片键，并在回执里记录该回退而非静默套用。

### PDAC CosMx 的第二步实际上没有条件化（实测，须写进结论）

PDAC CosMx 的 `Malignant` 经 S0 判为不可测，因此肿瘤/间质分区无法构造；R2 阶梯一路退到 `L4_compartment_only`，
而该档在无分区可用时**只剩一个层**。实测 9 个代理 × 切片组合的 `strata` 中位数均为 1。
也就是说 **PDAC 的「第二步」是一个未经任何条件化的邻近检验，不能读作「超越梯度的残余局部富集」**；
加上该面板第一步本就不可进行（独立缺氧核心只剩 `NDRG1`）、独立单元 ≤6，其结果只能作方向性参考。

## 首轮结果与留言板交接（2026-12-24）

9/9 主作业完成，跨面板合并已跑。**本轮暂不写正式 run 报告**，先把路径与三处待确认问题发到留言板
[20261224_panpairs-next-phase-checklist](../../board/20261224_panpairs-next-phase-checklist.md) 供主服务器 Codex 核对。
服务器端未找到既有留言板文件（旧服务器 SSH 可通，`project-records` 下只有 `methods/workstream-board-20261031.md`，
无本话题），故按仓库即共享通道的约定，新建 `logs/board/` 承载本话题。

### 当前数值状态（待核对，不作结论）

- Track 2A：三套 Xenium 5K 的 6 个配对在 30 µm 全通过四项判据（24 检验中 16 通过，全在 Xenium），
  效应量 0.33–2.96 log2 对基因级对照 95 分位 0.15–1.17；谱系阴性对照 −0.17 到 −0.67，方向正常。
- Track 2B：24 个检验 0 通过，四套面板一致。
- CRC CosMx 2A 实质未跑出（见问题 B）。

### 三处待确认问题

- **A 增殖平行对照产出零行**：`CD4T × CD8T` 的 `MKI67/TOP2A/MCM2` 在任何切片都没清过每端 30 细胞的下限，
  三套面板 `prolif` 候选行数均为 0。预登记写明的增殖对照缺位，「统计量不是见谁都正」目前只由两个谱系对照支撑。
- **B CRC CosMx 患者单元赋值 bug**：该队列 9 张切片各含 2–4 个 donor（最多一个 donor 跨 4 片），
  而两个 track 的逐切片循环用该片第一个细胞的 `patient_key` 当整片单元。单切片单患者的其余四套面板不受影响。
  拟按 (切片 × 患者) 分块重算 CRC CosMx，其余不重跑。
- **C PDAC CosMx 第二步无条件化**：已记录于上。

两条请主服务器一并复核的既往记录：P3.5 谱系对照可能混有 R3-1 的结构性偏负；
WEHI 重跑 MEL 得 1,037,739 预测细胞与 P3.5 的「103.8 万」一致（跨服务器复现核对通过）。

## 2026-12-25 R4：三处实现层缺陷与重算

来源：Codex 审计 `logs/codex/2026/2026-12-24_ws2-progress-audit.md` 两条 + 主 agent 复核一条。
三条均为代码与预登记规则不一致（非规则改写），按 G-11 记入预登记 §9 R4。

1. 2B 第二步分层用错变量：§4.1 的独立缺氧读出是周围恶性细胞核心基因的邻域均值，
   第一步如此，第二步却用每个细胞自身的 0/1 核心标记——第二步并未条件在第一步检验的梯度上，
   且 0/1 切不出三分位。改为共享 `local_hypoxia()`；切不动时退化为单一常数层，层数随行报告。
2. 2B 的 G-43 匹配对照走未分层检验而候选走分层检验，两者条件不同；
   另：对照循环在分块循环之外，会沿用最后一个分块的层编码。
   新增 `stratified_radius_controls()`，并按分块存取层编码。
3. 联合判定对整个 track 的 `panel_pass` 求和，单面板两配对即被读成"空间支持"。
   改为按配对计不同面板数，2B 另要求梯度前提同面板成立。

- 合成测试 40 → 50，全部通过；四组合成烟雾（2A/2B × Xenium/CosMx）+ combine 端到端通过，纯噪声判为 not supported。
- 提交 `23ffd4d1`，已普通 push 到 `origin/main`。
- 重算：2B 全部五面板、2A 仅 CRC CosMx（其余面板分块为恒等变换）；首轮结果保留未覆盖。
- 作业：数组 32007175，任务 2/4/6/7/8/9，`-c 4`，24h，线程基线 75。
