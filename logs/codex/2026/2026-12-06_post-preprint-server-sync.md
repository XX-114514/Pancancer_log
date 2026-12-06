# 预印本之后的服务器工作补录（2026-11-26 至 2026-12-06）

- **取证时间：** 2026-12-06 17:00–17:28 UTC+8（09:00–09:28 UTC）。事件时间取自服务器文件修改时间（服务器时区 UTC+8）。
- **性质：** 补录。下列分析由其他会话在服务器上执行，当时没有同步到本仓库。本任务只读服务器，没有重跑、修改或停止任何分析。

## 用户要求

连接科研服务器，阅读本仓库，判断项目进度和后续方向。随后要求把服务器上已有、但仓库尚未记录的进展补进日志并普通push。

## 开始前状态

- 本地克隆 `main` 从 `cf03592` 快进到远端 `8da930a`，工作区干净。
- 仓库任务日志已覆盖到 2026-12-03（README重组）。11/27–28 的 bioRxiv 投稿准备、预印本 v3 来源与代码公开都已记录。
- `STATUS.md` 和 `TODO.md` 顶部仍停在 2026-11-20。
- 服务器 `Project_v5/runs` 中 2026-11-26、2026-12-03 的运行目录，以及 2026-12-06 的 `Project_v5/cm07_tumour_ddr1_scrna_20261206`，仓库里都没有记录。

## 检查过的内容

- 仓库：`README.md`、`AGENTS.md`、`STATUS.md`、`TODO.md`、`ROADMAP.md`、`docs/RUNTIME_SYNC.md`、`methods/R4-CM-downstream-workplan-20261120.md`、11/20–12/03 任务日志、`logs/codex/2026/2026-11-06_CM07-DDR1-exploration.md`。
- 服务器（只读）：用户进程、各分区占用、`Project_v5` 与 `from_WEHI_20261107` 的目录时间、下列三个运行目录的文件清单、脚本头部和 README。

## 已观察事实

### 1. 淋巴细胞富集来源审计（2026-11-26 09:08–09:11 UTC+8）

服务器目录：`Project_v5/runs/20261126_lymphoid_enrichment_audit_v1`。

- 包含 `audit.py`、`audit_additional.py` 和 13 张汇总表，没有 README。
- `source_evidence.tsv` 为 11 个来源登记了富集方式（CD45⁺、CD3⁺、四聚体等）、用途和计数依据。
- 来源用途分为四类：
  - 主试点：GSE169246、GSE261774；
  - 独立或复制检查：GSE120575、GSE176021、GSE123813；
  - 非分选参照：GSE178341；
  - 需先完成门控或供体连接：GSE115978、GSE123139、GSE146771、GSE169609。另有 GSE292046，只用作技术敏感性。
- `r4_source_yield.tsv` 按来源汇总 R4 细胞中的淋巴谱系细胞数；`r4_unit_yield.tsv` 按单位汇总。
- 没有找到书面结论或下一步说明。用途在本日志中暂记为“为免疫富集验证队列筛选来源”，属于解释。

### 2. 泛癌 Tex 空间验证（2026-12-03 至 12-05）

服务器目录：`Project_v5/runs/20261203_tex_spatial_validation`，共 8.3 GB。

- `results/README.md`：46,438 字节，SHA256 `91df67dc9a344d12962cb5415feb873bad04cd471c2479ef34fe9dd6bcb32c45`，最后修改 2026-12-05 20:17 UTC+8。
- `results/cohort_measurability_20261204.tsv`：SHA256 `ea3b85a6c0bad1e9e6ae4ca5019bb5ff3a137e86cbd3f1e579347235c95ceabf`。

**问题：** 在治疗前组织中，以患者为统计单位，检验 Tex–Treg 与 Tex–Tph 是否存在超额邻近。

**数据资格：** 可测性表登记了 TNBC、ccRCC、黑色素瘤、乳腺、肝癌等 20 余个公开空间队列。

**README 中的主要结果：**

- **TNBC GSE348499（Xenium，RNA 标记）**：44 名治疗前患者通过细胞键和质心质控，共 340,239 个作者宽 T 细胞。30 μm、按肿瘤组成分层、患者等权、各 16 人可估计时：
  - 抑制性 CD8–FOXP3 CD4 为 −0.86 个百分点（95% CI −2.48 至 0.96）；
  - 抑制性 CD8–CXCL13 CD4 为 +1.34（95% CI −0.14 至 2.82）。
  - 两者区间都跨零。
- **同队列血管技术对照**：ESM1⁺ 内皮–RGS5⁺ 周细胞为 +0.74 个百分点（95% CI 0.17 至 1.36，40 人）。
  - README 中的早期三人试样为 −1.26，属于早期小样本，以本队列结果为准。
  - 这一对照与 R4 CM12 血管核心方向相关，但使用的是单标记 RNA 共检出，不等于验证 CM12。
- **NeoTRIP TNBC（IMC 蛋白，作者表型）**：
  - 质控：485,523 个细胞、119 名患者、372 个视野通过连接检查。
  - CD8⁺PD-1⁺–Treg 在 30 μm 下的效应为 −0.49 个百分点（95% CI −1.81 至 +0.93，置换 P=0.463，65 人）。15、60、120 μm 区间均跨零。
  - 面板没有 CXCL13。
- **肝癌 SPARC CODEX**：两条边在 6 名患者、7 个视野的共同交集里，效应随分层和网格起点改变方向或大小。三细胞同邻域检验的进入条件未满足。
- **标签转移资格**：用重建 scRNA 参考做六研究逐一留出：
  - 降到实际面板深度后，Tex 召回为 1.07%–5.08%；
  - 即使给定正确的 CD8 谱系，召回也只有 1.32%–7.43%；
  - Tph 精确率约为 62%–73%。
  - README 判断该参考与分类器的误差不支持正式标签转移。
- **黑色素瘤 GSE316387**：还没有找到从扫描区或组织芯到患者的连接键。32 GB 的逐芯 RDS 尚未完整获取。
- **ccRCC**：
  - CosMx 面板缺 CXCL13，FOV 与患者的对应也未验证；
  - S-BIAD4387 Xenium 中，4 名患者只有 6 个 Tph 候选，无法做患者级估计。

**README 的结论边界：** 目前没有在多个癌种中用可信状态标签重复验证这两条边的证据。

### 3. CM07 肿瘤 DDR1 与 CD8 份额（2026-12-06，进行中且失败）

服务器目录：`Project_v5/cm07_tumour_ddr1_scrna_20261206`。

- 设计：
  - `01_prep.py` 用 0906 的 4,676,787 细胞和 V7 注释，生成样本级伪批量；
  - `02_test.py` 用来源固定效应的二项 GLM，加来源内置换和基因零分布，检验肿瘤细胞 DDR1 与样本 CD8 份额的关系；
  - `config.json` 中种子为 20261206，排除取样时已接受 ICI 的样本，每个来源至少 3 个合格样本。
- 真实结果需要先有 `freeze_receipt.json` 哈希冻结。
- `logs/prep.log` 在 2026-12-06 17:04 UTC+8 以 `ValueError: cannot convert float NaN to bool` 终止。报错发生在 V7 恶性标记列转 bool 处，`inputs/` 为空。
- 取证时仍有一个等待该日志的轮询 shell 进程，没有 `01_prep.py` 进程。
- 这一任务接续 [2026-11-06 CM07 胶原—DDR1 探索](2026-11-06_CM07-DDR1-exploration.md)。它使用 0906 编号的 CM07，与 R4/K15 中同号模块不是同一模块。

### 4. 服务器资源

取证时各分区占用如下：

| 分区 | 已用 | 剩余 |
|---|---|---|
| `/home` | 99% | 2.5 GB |
| `/data1` | 98% | 818 GB |
| `/data3` | 95% | — |
| `/data4`（项目所在） | 93% | 3.2 TB |

`/home` 下的 `from_WEHI_20261107` 存放着 R4 预印本、CM 验证和 11/21 稿件修订回传等结果目录。

## 解释

- 投稿材料完成后，项目开了两条新的验证支线：Tex 空间邻近和 CM07–DDR1。它们都不在 R4 下游工作包 WP0–WP5 内。
- Tex 支线目前只有 RNA 标记和作者蛋白表型的技术或描述性结果。真实状态标签无法可靠迁移到窄面板，这是该支线的主要瓶颈，不是单个队列的数据问题。
- TNBC 的 ESM1–RGS5 对照为正向且区间不跨零，可以作为 CM12 血管核心的辅助线索，但需要单独登记，不能替代 WP1 的冻结检验。

## 修改的文件

- `logs/codex/2026/2026-12-06_post-preprint-server-sync.md`：本日志。
- `logs/daily/2026/2026-12-06.md`：当日补录摘要。
- `STATUS.md`、`TODO.md`：顶部加入 2026-12-06 状态和待办。
- `inventories/runs.tsv`：登记三个服务器运行。

## 验证

- 服务器只读命令的输出与上文数字逐项对照，数字均摘自服务器 README 和汇总表，没有重算。
- 提交前运行 `scripts/validate_repository.sh` 和 `git diff --check`。push 后用 `git ls-remote` 核对远端 SHA。

## 失败尝试

- 第一次用 SSH 别名 `life-bioinfo` 连接失败，正确的主机名是 `life-bioinfo.cn`。在本机沙箱内连接被拒绝，需要在沙箱外执行。
- 一次全盘 `find` 超过 120 秒后被手动停止，没有影响服务器。

## 未验证内容

- Tex README 中的效应值、区间和标签转移指标没有独立重放。
- 淋巴细胞富集审计的科学用途没有书面说明可供核对。
- CM07–DDR1 的设计没有经过方法审阅，失败原因只根据日志判断。

## 未解决问题

- 淋巴细胞富集审计应补 README，说明问题、结论和下一步。
- Tex 支线需要决定：继续寻找有独立状态标签的蛋白队列，还是暂停。
- CM07–DDR1 应先修复 NaN 处理，可以先 `fillna(False)` 或显式定义缺失恶性标签；并在 methods 中写明它与 R4 编号的关系，然后再冻结和运行。
- `/home` 空间需要清理或迁移。

## 建议下一步

1. 作者完成投稿声明后提交 bioRxiv。投稿前不再扩大新的分析线。
2. 把 TNBC 的 ESM1–RGS5 对照纳入 R4 WP1 证据登记，作为外部单标记辅助证据。
3. 释放 `/home` 空间。

## 建议 commit message

`logs: backfill 2026-11-26 to 12-06 server work (lymphoid audit, Tex spatial, CM07-DDR1)`

## 补充节点：CM07–DDR1 预处理修复（2026-12-06 17:30–18:05 UTC+8）

用户在同一会话要求处理该失败。下面是本会话实际执行的修改，不再是补录。

### 诊断（只读）

- **恶性标记中的 NA：** V7 的 `is_malignant_primary_v7` 是可空布尔列，4,676,787 个细胞中 4,050,870 个为 NA。按 `malignancy_tier_v7` 分层：

  | 层 | NA 细胞数 |
  |---|---|
  | not_candidate | 3,520,667 |
  | uncertain | 380,870 |
  | sensitive_union_only | 73,969 |
  | not_evaluable | 45,284 |
  | high_confidence_malignant | 30,080 |

- **high_confidence_malignant 层不一致：** 该层另有 208,338 个细胞的 primary=True，而 `is_malignant_high_confidence_v7` 对该层全部 238,418 个细胞都为 True。因此判断 primary 列对这 30,080 个细胞是冻结时的缺失值。这是解释，冻结流程本身没有复查。
- **元数据连接键：** 原脚本用 `local_sample_id` 连接样本元数据，匹配率为 0。正确的键是 `sample_uid`，1,322/1,322 精确匹配。

### 修改

1. **第一轮：** 两个恶性标记列改为 `fillna(False)`。预处理成功退出，但元数据匹配为 0，`sample_class` 全部为空，下一步检验会筛不出任何合格样本。
   - 产物改名为 `inputs_superseded_run1_localid_join_failed/`（8 个文件），日志改名为 `logs/prep_run1_localid_join_failed.log`；
   - 该轮脚本备份为 `scripts/01_prep.py.run1_fillna`。
2. **第二轮：**
   - 恶性细胞直接按层定义为 high_confidence_malignant 加 cluster_supported_malignant，共 545,111 个细胞，相当于 primary=True 的 515,031 个再加上述 30,080 个；
   - 加入断言：primary=True 必须是这一定义的子集；
   - 高置信子集继续使用 `is_malignant_high_confidence_v7.fillna(False)`，共 238,418 个细胞；
   - 元数据改用 `sample_uid` 连接，并断言全部匹配。
3. **原始文件保留：** 原脚本保存为 `scripts/01_prep.py.orig_20261206T1703`，原失败日志保存为 `logs/prep_failed_20261206T1704_NaN_to_bool.log`。

### 结果

- 第二轮用时 241 秒正常退出。
- 1,322 个样本的 `sample_class` 全部填入：primary_or_unspecified_tumor 692、unknown 284、normal_or_adjacent 177、metastatic_tumor 80、bone_marrow 35、blood 32、lymph_node 22。
- 按 `config.json` 的资格规则，只读取计数和元数据、不读取结局变量：
  - 合格样本 389 个；
  - 加上每个来源至少 3 个样本的规则后剩 380 个，来自 36 个来源、31 个癌种标签。
- `inputs/` 中各文件的 SHA256：

| 文件 | SHA256 |
|---|---|
| sample_table.tsv | c3bdd6809c5bbb4d15ae94796a28897b38c5cc238401bfb64e6539e59ff9de85 |
| mean_mal.npy | 06ac05c54be411e18b7ca4b95fe429d96de7f994464dad188e01235f88dbead1 |
| mean_malhc.npy | 2c95bf38734d3210fbdb8af27b665d7230032cf1a057356e5d1214d16222e688 |
| det_mal.npy | 0f645b8c80fc6721ad6fdb82a08a06918b965dc5e7db3d331451ed134e18e21c |
| mean_cd8.npy | bf6f4713cc2f0059c597dde9d6135557f02febcf9bfefa615f0a782811f6d6ad |
| mean_fib.npy | 1a92b1d57062b2daedef5cd43de7b576d386d18d0cd196ea72e9e0f5a4d9931e |
| genes.txt | 767f4fd8d9cee6d340a3442c5228a2c3b3e8eda2e1e5e3bc4e4fd3691d548499 |
| samples.txt | f56a467e1dbec45ee41bd86367e574f56c0d01bb9efed053e38e5814c47c19e8 |
| scripts/01_prep.py | b13ecc4024152d383421e816fa3165f9d296ac760fe3ae40e076fc4ff8cab1cf |

### 未执行，边界

- 没有生成 `freeze_receipt.json`，没有运行 `02_test.py` 的合成模式或真实检验，也没有看任何效应。
- 恶性定义改为按层定义是一项方法选择，需要作者确认后再冻结。
- 该分析使用 0906 编号的 CM07，与 R4/K15 的同号模块不是同一模块，也不属于预印本主线。
- 另一会话留下的轮询 shell（PID 156663）因为 `pgrep -f` 会匹配到它自己而无法提前退出，大约 57 分钟后自行结束。本会话没有停止它。

## 补充节点：CM07–DDR1 冻结与合成检验（2026-12-06 17:55–18:05 UTC+8）

用户接受按 tier 定义恶性细胞，并要求冻结输入后运行合成检验。

### 冻结

- **v1（09:56:59 UTC）**：涵盖 8 个输入文件、2 个脚本和 config。两种合成模式都在读入阶段失败，没有拟合任何模型。原因是 `02_test.py` 用 `.split()` 读 `samples.txt`，而 GSE201347 的 15 个样本 ID 含空格，1,322 行被拆成 1,337 项。
- **v2（09:58:05 UTC）**：改为按换行切分，但插入注释时把原有的样本顺序断言变成了注释。发现后立即停止运行，此时只写出了 `eligibility.json`，没有结局或效应。该输出已改名为 `outputs_synthetic_effect_run2_aborted_assert_commented/`。
- **v3（09:58:36 UTC）**：恢复断言。`scripts/02_test.py` 的 SHA256 为 `d586f62fcb39e6ccab853bbc330c3ac515f1e1b98ed66e961bc11dd13c10b69c`，输入与 v1 相同。v1 和 v2 的冻结记录以只读方式保留。

### 合成结果（v3）

植入效应为每个来源内标准差 −0.15。

| 分析 | 植入效应 β | 无效应 β（p_perm） |
|---|---|---|
| primary（380 样本，36 来源，31 个癌种标签） | −0.161（p_perm 0.0005，p_gene 0.002） | −0.009（0.33） |
| lung 亚组（103 样本，9 个标签） | −0.152 | +0.016（0.69） |
| 高置信恶性（309 样本） | −0.131 | +0.019（0.82） |
| thyroid 亚组 | 11 样本，不可估计 | 同左 |

植入效应能被检出，无效应时不出现假阳性。

### 发现的问题（已转告负责真实检验的会话）

1. **模型 SE 偏小两个数量级**：所有行的 se 都约为 0.0004，而置换和基因零分布的离散度约为 0.02。次要的 DDR1×COL1A1 交互项没有植入效应，在两种合成模式下却都给出 z≈16–19，而且该行没有置换 p，会被误读为阳性。
2. **lung 亚组的正则包含 `adenocarcinoma`**：该亚组涵盖 9 个癌种标签，可能混入了直肠腺癌和胰腺导管腺癌；癌种标签本身也没有统一。
3. **修正任一项都需要冻结 v4**：两项修正都会改动 `02_test.py` 或 `config.json`。

### 交接

另一会话（泛癌论文初稿撰写）上传了这些脚本。双方约定由它负责真实检验；本会话之后不再改动该服务器目录。真实检验尚未运行。
