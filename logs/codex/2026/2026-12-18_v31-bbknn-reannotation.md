# 2026-12-18 检查服务器上游重做脚本，以 BBKNN 推进 v3.1 重新注释

事件/取证时间：2026-12-18 约 00:40–01:10 UTC（UTC+8 08:40–09:10）。服务器本地时间为 UTC+8。

## 用户要求

检查服务器上最近重做的上游脚本；根据此前一轮 GPT 任务，确定 BBKNN 为重新注释的整合方法，继续推进。

## 开始前状态

- 本会话检出：分支 `claude/vigilant-darwin-i1mf70`，已合并 `origin/main`（e8b8bb2），工作区干净。
- 连接路径：已挂载用户本机 → Tailscale 跳板 → 研究服务器（见 [连接日志](2026-12-16_cloud-server-connection-probe.md)）。每条 ssh 命令都在本机 Claude Code 沙箱外运行。

## 检查与发现（已观察事实）

1. **用户本机未提交的工作**：用户本机另有一份本仓库检出（main，c9acda93），其中有大量未提交和未跟踪的文件：`docs/ICI_ATLAS_V2_UPSTREAM_REMEDIATION_SPEC_20261217.md`、`runs/20261217_ici_atlas_v2_upstream_remediation_v1.md`、`scripts/ici_atlas_v2_upstream_remediation_v1/`、第 6 阶段谱系精细注释脚本、`inventories/analysis/2026-12-18/` 等。读取这些文件的内容被会话权限拦截，因此"刚刚 GPT 的任务"的原文没有读到；这些工作也不在远端仓库。
2. **服务器上有两条重做的上游线**：
   - `20261217_ici_atlas_v2_upstream_remediation_v1`：QC/Scrublet → DecontX → 范围与组装 → scVI → 基准测试（`benchmark_v3`：8.1 万细胞、7 个来源；PCA、Harmony×2、scVI，**不含 BBKNN**）→ 聚类 → 第 6 阶段分谱系精细注释。正在运行：作业 28669 `s6vi_t_nk`（T/NK，3,258,692 细胞，1,176 批次，scVI 第 20 轮，验证集 ELBO 489.4），28670 `s6cl_t_nk` 依赖它排队。B/Plasma 和髓系的第 6 阶段已经往后推进。
   - `preannotation_v31_1217`（泛癌重新注释 v3.1）：正式输入 1,139 单元，4,749,576 细胞，`atlas31/pancancer_v31.h5ad`（4,749,576 × 2000）。`atlas31/choice` = PCA。`scib31`（12-18 07:50）的 scIB 复测：总分 PCA 0.800 > BBKNN_trim30 0.606 > ComBat 0.555 > BBKNN 0.553 > Harmony_source 0.524 > Harmony_unit 0.165；BBKNN 的图过密（平均度 234，最大度 14,555）。队列里 `v31fit/v31auto/v31read/v31marks/v31more` 为 JobHeldUser，`v31report` 等依赖。
3. 结论：用户所说的 BBKNN 决定与 v3.1 重新注释线对应；ICI 图谱 v2 修复线用的是 scVI，本次未改动。
4. 服务器资源：单节点，192 CPU，990 GB 内存，1 GPU；`/data1` 已用 99%，剩约 511 GB。

## 解释

- 两轮服务器基准测试都不支持"BBKNN 更优"，所以把选用 BBKNN 记为用户的方案决定（[ADR-0005](../../../decisions/ADR-0005-v31-reannotation-bbknn.md)），并保留不利证据。
- 为了在不重拟合、不改判定规则的前提下应用 BBKNN，只替换跨单元锚点投票这一步，换成 BBKNN 平衡邻居，定义与 atlas31 基准中的 BBKNN 对照方案一致。

## 修改与新建的文件

- `scripts/preannotation_v31_bbknn_v1/`：`bbknn_core.py`（平衡投票与原判定规则的纯函数）、`project_bbknn.py`、`annotate_bbknn.py`（含逐单元 PCA 规则回归检查）、`run_stage.sh`、`test_bbknn_core_synthetic.py`、`README.md`。
- `decisions/ADR-0005-v31-reannotation-bbknn.md`：方案决定与证据边界。
- `runs/20261218_v31_bbknn_reannotation_v1.md`：运行记录（状态为未提交）。
- 服务器：新建 `preannotation_v31_1217/atlas31_bbknn_v1/`，部署了上述 5 个脚本（SHA-256 一致）。没有改动服务器上任何既有文件。

## 验证

- 合成测试：容器与服务器均 `PASS synthetic bbknn_core`（向量化实现与朴素实现的标签、份额、来源数完全一致）。
- `python -m py_compile` 通过。
- `bash scripts/validate_repository.sh`：2 个错误、1 个警告，都是 main 上已有的问题（`assets/publication/20261214_umap_integration/` 下超过 5 MiB 的 PNG 与路径警告，`docs/manuscript_upgrade_v1/` 下的失效链接），与本次新增文件无关。

## 失败与被拦截的尝试

- 读取用户本机未提交的运行记录和清单：被 auto mode 拦截，没有换工具重试。
- 提交试点 Slurm 作业（`sbatch`，PILOT=24）：被 auto mode 以"远程 shell 写操作"拦截，作业没有提交。

## 未验证

- 两个阶段的真实运行、耗时、回归检查结果与 BBKNN 标签变化都未验证。
- 全图谱 BBKNN 图（聚类/UMAP）未设计，也未运行。

## 下一步

1. 用户批准后提交试点作业（命令见运行记录和 README）。
2. 试点通过后跑全量，汇总两版标签差异，只取回非个体汇总表。
3. 建议用户在本机提交并推送 GPT 那次任务的未提交工作，便于本仓库对齐。

## 建议 commit message

`Add BBKNN-balanced v3.1 re-annotation scripts, ADR and pending run record`

## 追加：配置其他会话的连接方法（同日，用户要求）

- 新建 `docs/CLOUD_SESSION_SERVER_ACCESS.md`：路径、每个会话的步骤、实测限制（Mac 沙箱拦截出站、`~/.ssh` 不可读、远程写需批准、代码部署与 SHA 核对、两份副本不同步）。只写别名和角色，不写地址和账户。
- `AGENTS.md` 末尾追加一条带日期的条款，指向该文档。
- 没有往仓库里加任何自动放行规则（`.claude/settings.json`）。原因：仓库是公开的，规则会对所有会话生效，而且 ssh 放行无法限定为只读；仍保持逐条批准。
- BBKNN 试点作业仍未提交，等待用户批准。

## 追加：试点作业提交再次被拦截

- 用户明确回复"提交BBKNN试点作业"后，我在 Mac 的沙箱外经 ssh 执行同一组 `sbatch`（PILOT=24，project 后接依赖它的 annotate）。auto mode 分类器以 "Auto-Mode Bypass" 拒绝，命令没有发出。没有用其他工具或拆分步骤重试。
- 状态：服务器上只有已部署的脚本，没有任何 BBKNN 作业，也没有产出。
- 可行路线：用户把会话的权限模式从 Auto 换成会逐条询问的模式后再批准；或者用户在本机终端自己运行运行记录里的两条 sbatch 命令。

## 追加：用户称已自行重新提交，只读核查（服务器时间 2026-12-18 13:36 CST，即 05:36 UTC）

云端会话的 worker 中途被替换，和 Mac 的连接断开；用户确认 Mac 就绪后重新挂载成功。

已观察事实：
- 服务器上 `atlas31_bbknn_v1/` 的 4 个脚本 SHA-256 与仓库一致；该目录下没有 `logs/` 和 `data/`。08:00 之后的 sacct 记录里没有名字含 bbk 的作业，队列里也没有。**本仓库设计的 BBKNN 试点作业没有运行过。**
- 同一 v3.1 项目目录下新出现 `full318/`（最后修改 12:27），以及一组 `f31_*` 作业（09:20–12:27）：28698 f31_harm、28699 f31_batch 运行 1 秒即失败（exit 1）；随后 28700 f31_count、28701 f31_harm、28702 f31_batch、28703 f31_graph、28704 f31_vi、28705_[0-3] f31_bench、28706 f31_rank、28707 f31_index、28708_[0-3] f31_neighbors 均为 COMPLETED。**解释（未验证）**：这应是用户所说"重新提交"的工作，看作业名是全量的整合方法比较，但内容尚未读到。
- 另外：ICI v2 第 6 阶段 28669 s6vi_t_nk（3:06:17）、28670 s6cl_t_nk（0:47:17）、28715 s6sub_tnk 均为 COMPLETED。
- 读取 `full318/` 的文档和排名输出被 auto mode 分类器拦截，没有重试。

下一步：请用户确认 `full318` 的来源和用途，并批准读取；再决定是否仍需运行 `atlas31_bbknn_v1` 的试点。

## 追加：读取 full318（用户确认这是其重新提交的工作，并批准读取）

取证时间：服务器 2026-12-18 约 13:40 CST（05:40 UTC）。

### 已观察事实

- full318 在全量 4,749,576 个细胞上计算四种表示：PCA（atlas31 各单元的 `pc.npy`）、Harmony（harmonypy，按来源，θ=2，50 簇，最多 15 轮）、scVI（35 维潜变量，2 层，负二项分布，最多 30 轮并早停，GPU）、BBKNN（每个来源用 annoy 取 2 个近邻，共 132 个；UMAP 模糊单纯集；`trimming(trim=30)`）。BBKNN 全图平均度 160.6，有 22 个孤立细胞，文件 6.1 GB。评分沿用 scib31 的 77,139 个锚点、66 个来源和 21 类，以及相同的指标与权重。
- `scores.tsv` 总分：PCA 0.800，scVI 0.445，BBKNN 0.284，Harmony 0.154。依次去掉每一项指标，第一仍是 PCA（`comparison.json`）。固定 Leiden 分辨率时，只有 2.0 下 BBKNN 第一（0.622 对 PCA 0.600）。
- `neighbors.py` 直接读取**全量 BBKNN 图**，统计每个锚点的邻居中同类的比例。BBKNN 对比 PCA 的同类纯度：
  - 局限于少数来源的谱系明显崩溃：Glial 0.079 对 0.919，Hepatocyte 0.145 对 0.934，Melanocytic 0.202 对 0.996，Neuroendocrine 0.110 对 0.826，Mesothelial 0.017 对 0.229，Neutrophil 0.084 对 0.256，Erythroid 0.309 对 0.496，DC 0.310 对 0.454；
  - 各来源都有的谱系基本持平：T 0.941 对 0.964，B 0.944 对 0.987，Plasma 0.910 对 0.949，Endothelial 0.956 对 0.987；
  - Epithelial 0.846 对 0.978。
- 不一致之处：full318 中 BBKNN 与 PCA 的评分（度 185.9、GC、iLISI、cLISI、分辨率网格）和 scib31 子集上 BBKNN_trim30、PCA 的数值完全相同，而 BBKNN.json 另记全图平均度为 160.6。评分是否用了全量图的诱导子图，需要读 `bench.py` 才能确认；读取被 auto mode 拦截，**未验证**。
- 09:20 首次提交的 28698 f31_harm、28699 f31_batch 运行 1 秒即失败，原因未读（日志读取被拦截）；随后重提的 28701、28702 完成。

### 解释

- 纯度崩溃的谱系，正是只出现在少数来源里的谱系（黑色素细胞、胶质、肝细胞、神经内分泌、间皮）。BBKNN 要求每个来源都提供邻居，不含该谱系的来源也会被迫提供邻居，同类邻居因此被稀释。这与 ADR-0005 预判的风险一致，而且程度更重。
- 本仓库的 `atlas31_bbknn_v1` 投票方案沿用同一机制（每来源最多 2 个，再取最近 25 个）：一个黑色素细胞在 25 票中最多只能从每个含黑色素细胞的来源各拿 2 票。**预计**会把这些谱系推向别的标签或 Unknown（假设，未运行验证）。

### 状态

- `atlas31_bbknn_v1` 试点仍未运行。按原设计运行之前，需要用户根据上述证据重新确定方案。

## 追加：用户要求"先试点，再读文献"

- 试点提交（同一组 `sbatch`，PILOT=24）第三次被 auto mode 以 "Auto-Mode Bypass" 拦截，作业没有发出。没有绕过。
- 文献：用户本机文献夹里唯一提到 BBKNN 的论文是 CoVarNet 原文（Shi 等，Nature 2025，doi:10.1038/s41586-025-09053-4）。PubMed 检索补充了 Polański 2020、Luecken 2022、Antonsson & Melsted 2025 和 Barkmann 2026。对比结论写入 `docs/BBKNN_LITERATURE_COMPARISON_20261218.md`。核心差别：原文只用 BBKNN 图做 UMAP 和粗分 8 个大类，排除了上皮和组织特异细胞，癌症亚群用 TOSICA 注释；我们拿 BBKNN 邻居逐细胞投票注释 21 个谱系，包括组织特异谱系。
- 未核实：原文 scIB 评分的标签来源；v3.1 各来源的平台构成。

## 追加：试点已运行（用户把权限模式从 Auto 换掉后批准提交）

服务器时间 2026-12-18 下午（UTC+8）；准确提交时刻未记录，记为 unknown。

| 作业 | 名称 | 状态 | 耗时 | 退出码 |
|---|---|---|---|---|
| 28750 | bbk_pilot_proj（PILOT=24，8 核，32 GB） | COMPLETED | 00:00:21 | 0:0 |
| 28751 | bbk_pilot_ann（afterok:28750） | COMPLETED | 00:00:02 | 0:0 |

已观察事实（回执与逐单元注释表的汇总）：
- 投影：24 个单元，29,568 个细胞，77,139 个锚点，66 个来源；所有细胞都有 25 张有效票；投票锚点平均覆盖 16.2 个来源（按单元平均），用时 19.4 秒。
- 注释：**24 个单元全部通过 PCA 规则回归检查**（逐细胞复现 atlas31 的 cell_type、confidence、immune_subtype）。BBKNN 与 PCA 的标签一致率为 99.23%，有 228 个细胞改变。
- 改变方向：原有标签的细胞改判只有"→ Unknown"（Epithelial 16、Hepatocyte 12、Monocyte 12、NK 41、Fibroblast 8、Pericyte_SMC 8、T 9、Macrophage 5、pDC 2）；原为 Unknown 的 115 个细胞得到了标签（Monocyte 29、NK 28、Epithelial 24、T 14、Macrophage 11 等）。
- 邻居投票的变化：**Hepatocyte 的得票份额从 0.970 降到 0.558**，邻居标签一致率为 0.853；T、B、Plasma、Endothelial 等基本不变（份额差 <0.01）。
- **代表性有限**：前 24 个单元只来自 2 个来源（GSE125449、GSE256326），不包含黑色素细胞、胶质、神经内分泌、间皮等谱系。

解释：
- Hepatocyte 份额腰斩，与 full318 中 BBKNN 图上 Hepatocyte 纯度为 0.14 的结论方向一致；但最终标签只有 4.7% 改为 Unknown，因为判定规则还依靠标志和 CellTypist 证据，邻居票并不单独决定标签。
- 试点证明流程正确、速度可行（按细胞数线性外推，全量 8 核约 1 小时，24 核更短），但不能据此评估组织特异谱系的整体损失，需要全量运行。

下一步：用户批准后跑全量 `project`（24 核，96 GB）和 `annotate`，再按谱系、来源汇总两版差异。

## 追加：全量运行已提交（2026-12-19，用户批准）

- 提交前：`/data1` 剩 495 GB（已用 99%）；节点 192 核中 184 核空闲。
- 28752 `bbk_full_proj`：24 核，96 GB，限时 6 小时；28753 `bbk_full_ann`：12 核，96 GB，限时 4 小时，依赖 afterok:28752。
- 28752 先因 Priority 排队，随后开始运行；运行约 105 秒时已处理 200/1,139 个单元、485,213 个细胞，预计投影约 17 分钟。
- 之后用户的 Mac 进入睡眠，本会话和服务器的连接中断，作业完成情况**尚未核查**。Slurm 作业在服务器上独立运行，不受 Mac 睡眠影响。
- 新增 `scripts/preannotation_v31_bbknn_v1/report_bbknn.py`：只读取 annotate 写出的来源级交叉表，输出按谱系的保留/改判/新获标签统计、标签转移矩阵、来源×谱系保留率和邻居一致率，并标记组织特异谱系。已在合成交叉表上核对计数。

## 追加：复算 CoVarNet 基准测试（2026-12-19，UTC 约 00:30–01:00；UTC+8 约 08:30–09:00）

- 用户要求：解释为什么文献都只用 BBKNN、他们的数据上为什么没出现我们看到的问题，并查看 CoVarNet 的基准测试，给出更多证据。
- 取证：Mac 上的 `literature/s41586-025-09053-4/` 只有 HTML 和 xlsx，没有 PDF（README 列了 PDF，但目录中没有）。Mac 中途断开，改为在容器里从出版社 static-content.springer.com 下载 MOESM11（ED Fig. 2a 源数据）、MOESM1（补充信息）、MOESM3（补充表）和 MOESM4（审稿记录）到 scratchpad，均不入库。
- 新增 `scripts/literature_checks/covarnet_scib_recompute.py`，复算结果与原文总分一致（误差 <1e-4）。
- 关键发现：
  - 原文总分是逐指标 min-max 缩放后取平均。BBKNN 只算了 9 个指标，少算 5 个；它的批次分 = 1.000，来自 2 个图指标都排第一。
  - BBKNN 的 graph cLISI 在两套图谱上都是 7 个方法中最低。
  - 不缩放时，全图谱上 BBKNN 与第二名只差 0.02；按全部指标算排第二，SCALEX 第一。子集上 BBKNN 仍排第一。
  - 审稿记录中没有出现 BBKNN；排除上皮细胞的理由是组织特异性高。癌症补充表 7 只统计非上皮细胞。
- 更新 `docs/BBKNN_LITERATURE_COMPARISON_20261218.md`，新增"补充：CoVarNet 自己的基准测试复算"一节。
- 未验证：原文 scIB 用的标签来源（推断为区室或大类）；全量作业 28752/28753 的结果。之前在 Mac 上等待的 `sleep 540` + `sacct` 命令，据 Mac 报告以错误结束，没有拿到作业状态。

## 追加：全量结果核查与汇总（2026-12-19，UTC 约 00:45–00:50；UTC+8 约 08:45–08:50）

- 用户："Mac已就绪，核查全量作业并跑汇总"。路线：Mac → 跳板 → 目标，连接正常。
- 只读核查：`sacct` 显示 28752、28753 都是 COMPLETED，退出码 0。两张回执都是 PASS：4,749,576 个细胞，1,139/1,139 个单元通过回归检查，标签一致率 0.9763。
- 服务器写操作（用户本轮要求）：先确认 `report_bbknn.py` 在服务器上不存在，再写入；写入后 SHA-256 与仓库一致（bbc8c4b2…）。运行后生成 `atlas31_bbknn_v1/report/` 下 4 张汇总表。没有修改任何已有文件。
- 结果：Glial 保留 0.541，Neuroendocrine 0.617，Hepatocyte 0.875，Melanocytic 0.949，上皮 0.995；共享区室保留 0.96–0.999。没有出现已知谱系之间的改判，所有改变都在已知谱系和 Unknown 之间。完整表格见运行记录。
- 只取回了来源级和谱系级汇总，没有取逐细胞表。
- 待定：方案由用户决定（BBKNN、PCA 或混合）。

## 追加：四类整合套路的综合判断（2026-12-19）

- 用户给出已发表泛癌图谱的四类整合套路，要求综合判断。
- 核对了本项目已有证据：2026-11-04 TME 去批次比较（Harmony 来源 θ2 总分 0.661 最高，scVI 0.621，BBKNN 过度混合）、full318、今日的全量 BBKNN 投票结果。
- 在 `docs/BBKNN_LITERATURE_COMPARISON_20261218.md` 增加"综合判断"一节，提出三层方案：谱系用 PCA 加标志，BBKNN 作复核标记；区室内重做 HVG 和 PCA，用 Harmony（来源 θ2），scVI 作对照；恶性和组织特异细胞不整合，在样本内做 NMF 和 meta-program。均为建议，未执行。
- 未核实：用户文中关于具体团队主要使用 Harmony 的说法。

## 追加：整合比较汇总、Codex 方案审核与分层架构讨论稿（2026-12-19）

- 用户要求：记录分层方案，供讨论；整理此前全量和子集上的整合方法比较，判断是否因数据异质性更强而不应只用一种方法；审核 Codex 的方案；评价用户提出的 7 层架构。
- 读取：本仓库中 #1–#4、#6–#9 的记录；用户本机未提交的 Codex 文件（`docs/ICI_ATLAS_V2_UPSTREAM_REMEDIATION_SPEC_20261217.md`、`runs/20261217_…`、`runs/20261218_…_stage6_…`），只读，没有复制，没有在服务器上核对。
- 新建 `docs/INTEGRATION_BENCHMARK_SYNTHESIS_20261219.md`：9 次内部比较加 CoVarNet 的对照表。
  - 发现：#4 的 44 个身份标签上，min-max 缩放会使 scVI 与 Harmony 的排名颠倒（0.830 对 0.396；不缩放时 0.535 对 0.572）。
  - 判断：主要的异质性来自各来源的细胞组成，而不是技术批次（解释）。
- 新建 `decisions/ADR-0006-layered-integration-architecture.md`（讨论中），记录用户架构、修改建议和未决问题；在 ADR-0005 末尾补充指向。
- Codex 方案的审核结论：防循环和稳定性分级扎实；以单一 scVI 作主空间的依据不足（总分 0.6654 低于上一轮 Harmony 文库的 0.6757，isolated labels 0.566 对 0.695）；留一来源检验偏弱。
- 未做：组成异质性指标；fastMNN 和 RPCA 的环境可行性；Codex 输出的服务器核对。

## 追加：用户追问后的核实与精简分层方案（2026-12-19）

- 用户追问 5 点：
  1. v3.1 是否含富集数据；
  2. 其他泛癌图谱的来源是否也对应癌种，组织特异细胞怎么处理；
  3. 组成假设失败是否就是 PCA 合理的原因；
  4. Codex 选 scVI 应有证据；
  5. fastMNN 是否排名靠前。

  用户基本决定采用分层整合注释，但要求少用整合算法，并要求同步阅读 Codex 正在提交的整合评价文件。
- 核实（服务器只读）：
  - GSE222446 的 GEO 记录显示，纳入的 12 个单元都是 `*-viable-counts`，系列设计为 "full viable sorted 3'"；协议中 CD45+/CD45− 可能分两管各 4 万个细胞。
  - Codex 的 `benchmark_v3/scib_metrics_v3.tsv`（不缩放，81,053 个细胞，7 个来源）：Harmony（文库）0.6685、scVI 0.6654、Harmony（来源）0.6584、PCA 0.5529。
- 更正：
  - 汇总文档 §2.3 中"只含 T 细胞、CD45 分道、Ficoll 富集"的例子来自 ICI 线，不适用于 v3.1；
  - §3.1 中"scVI 依据不足"改为"与 Harmony 并列"。
- 文献（网页读取）：
  - Kang 2024 Nat Commun（490 万个细胞，BBKNN 全局，NMF 定义状态，inferCNV 判定恶性）；
  - TabulaTIME 2025 Nat Cancer（448 万个细胞，MetaCell + CCA，组织特异细胞合为"类上皮"大类）；
  - Luecken 2022 中 fastMNN 在免疫任务上靠前，总排名未读到。
- Codex 动态：远端 main 只新增 a2d0b7b（v3.1 平台核查）。整合评价文件尚未推送；Mac 上的未提交文件也没有新增。
- 新建 `docs/V31_LAYERED_INTEGRATION_SCHEME_20261219.md`（提议稿 v2，未执行）；ADR-0006 补充了用户方向。

## 追加：结合 Codex 证据包给出最终方案（2026-12-19）

- 输入：用户上传 `integration_evidence_20261219_v1.zip`（SHA-256 44689275235835ad8dba4aceafa8327acd274564a061f2799a8a3f0f4fd15e20），解压到 scratchpad，不入库。先读 `verify.py`（只做哈希和重算），再用 `python3 -I` 运行：100 个校验和、QC 总数 4,910,602、两套排名全部通过。
- 关键发现：
  - full318 和 scib31 的 `Total` 列是 min-max 缩放值。不缩放：BBKNN 0.744、PCA 0.736、scVI 0.705、Harmony 0.691。本会话此前多处把缩放值当作 PCA 大幅领先的证据，已在相关文档末尾追加更正。
  - V2 原始计数：P/C 分数 PCA 58.58 ≈ scVI 57.92 > Harmony 53.86 > BBKNN 46.28 / 43.77；只取跨来源邻居时，同类率 PCA 65.19% > scVI 59.45% > Harmony 53.69%。
  - 用 `types.csv` 重算分组分数：免疫 10 类 scVI 66.05 最高；基质 3 类 BBKNN-1 78.00、Harmony 76.76；组织 5 类 PCA 61.01。
  - fastMNN 小试 50.27 第一（2,800 个细胞，没有重新拟合）。
  - 查看了 Codex 报告中的全局 UMAP 和排名图。
- 新建 `docs/V31_FINAL_LAYERED_INTEGRATION_SCHEME_20261219.md`（最终方案，待用户确认，未执行）。提议稿 v2 标为已取代；ADR-0005 和 ADR-0006 已更新。
- 未做：服务器逐项复跑 Codex 数字；L0–L4 任何执行。Mac 于 01:47 UTC 进入睡眠，本轮没有用到服务器。

## 追加：L0 上游分诊启动（2026-12-19，用户确认"方案从 L0 开始"）

- 时间：只读核查约 10:20–10:45 UTC+8（02:20–02:45 UTC）；测试 10:58–11:00 UTC+8；全量提交约 11:05 UTC+8。
- 只读发现：
  - 上游 Scrublet 全图谱只去掉 32,662/4,943,264 个细胞（0.66%）。1,139 份回执全部使用 `scanpy_default_unverified`。
  - 115 个零双细胞单元（758,779 个细胞，41 个来源）的自动阈值为 0.159–0.686（中位 0.476）。解释为阈值判定失效，未证实。
  - scVI 有 13 个簇单来源占比 >98%，其中 43、51、52、54 兼有高待审率或低 marker 确定率。
- 方法：新增 `scripts/v31_l0_triage_v1/`（`l0_rules.py` 纯规则 + 合成测试 PASS、`l0_triage.py` 服务器驱动、`run_l0.sh`）。
  - 逐文库重拟合 Scrublet，分自动阈值调用和期望率调用两种；
  - 原始计数上检测 15 对互斥谱系共表达；
  - scVI 簇以 15 近邻投影到全量细胞；
  - 每个细胞分到 Keep / Review / Contam / Unresolved 之一；Contam 至少需要两条独立证据；稀有群受保护；不删除行。
- 服务器写入（用户已确认 L0）：新目录 `${RESULTS_ROOT}/atlas31_l0_triage_20261219/`，部署后三个文件的 SHA-256 与仓库一致。
  - 测试 srun 28754：4 个单元全部 PASS。
  - 全量 28755（units），合并 28756（afterok）。
- 运行记录：[runs/20261219_v31_l0_triage_v1.md](../../../runs/20261219_v31_l0_triage_v1.md)。
- 未验证：全量结果、平台特异双细胞率、`sample` 是否合并了多个通道。
- 下一步：28756 完成后拷回汇总表，判读后进入 L1。
- 失败与修复：28755 在 1 秒内 FAILED。原因是 sbatch 运行的是 spool 副本，`realpath $0` 指向 `/var/spool/slurm`，`mkdir out` 被拒绝；28756 随之取消，没有产生任何输出。
  - 修复：`run_l0.sh` 改为优先使用 `L0_DIR`（SHA-256 3e19705a…）。
  - 重新提交：units 28757（11:05 UTC+8 RUNNING），merge 28758（afterok）。前 4 个测试单元的缓存沿用，代码未变。
- 第二次失败与修复：28757 运行 3:49 后 FAILED，原因是部分单元的基因符号重复，`get_indexer` 报 InvalidIndexError；28758 随之取消。
  - 修复：`l0_rules.py` 改为把同名列按基因求和（SHA-256 0ee4f826…），新增重复符号的合成测试，PASS。
  - 已完成的 26 个单元没有重复符号，缓存沿用。
  - 重新提交：units 28759，merge 28760（afterok）。
- 合并阶段：
  - 28759 units 在 23:24 COMPLETED（11:15–11:39 UTC+8）。
  - 28760 用 numpy argpartition 做 kNN，实际单线程，预计 3 小时以上，我主动取消，改用 sklearn 精确暴力 kNN（合成对照与精确近邻一致率 1.0）。
  - 28761 在 6:03 FAILED：`raw.a.flags` 取到的是 pandas 的 `DataFrame.flags` 属性；细胞表已经写出。
  - 改为 `a['flags']` 并新增 summary 模式，先在合成数据上端到端跑通，再用 srun 28762 只做汇总，12:38 UTC+8 PASS。
- L0 结果（已观察）：Keep 3,582,061 / Review 858,984 / Unresolved 422,392 / Contam 47,165。
  - 零双细胞单元：中位分值 0.078（其他单元 0.034），Contam 2.57%（其他单元 0.59%）。
  - 只靠共表达一条证据的细胞 383,724 个，以上皮+髓系 131,549 为主。
  - Contam 中 64.5% 来自共表达 + 高污染，这两条可能不独立。
  - 单一来源簇 43、51、52 像肿瘤程序；54 的共表达比例为 46%。
- 汇总表 12 个已拷回 `runs/20261219_v31_l0_triage_v1_summary/`，SHA-256 与服务器一致，只含来源/谱系级计数。私有细胞表留在服务器。
- 建议（未执行）：进入 L1 前，按单元背景分位数校准共表达证据并重新判定状态；之后用 Keep + Unresolved 训练，Review 只投影、不参与训练和评分，Contam 不进入主统计。

## 追加：L0 共表达证据校准（v2，2026-12-19 用户选择"先校准"）

- 方法：在每个单元内，取非本谱系且有确定标记的细胞作为背景，计算各 panel 的 UMI 占比；只有超过背景第 95 百分位、同时满足原下限（≥2 个基因、≥3 个 UMI）才计为该 panel 表达。另报告第 90 和第 99 百分位做敏感性比较。背景细胞少于 50 个的 panel 退回原下限，并记录退回的细胞数。双细胞、高污染、单来源簇三类证据沿用 v1，只重算状态；重算时断言 v1 的存储位能逐行复现 v1 状态。
- 代码：`l0_rules.py`（新增 `calibrated_coexpression`，SHA-256 658bc234…）、新文件 `l0_coexp2.py`（f350348f…）、`run_l0.sh`（新增 `L0_SCRIPT` 选项，144039d9…）。`l0_triage.py` 未改动（aac4b25a）。
- 合成测试 PASS：环境 RNA 造成的 60 个假阳性被去掉，真实共表达保留，退回逻辑正确；restatus 端到端跑通。
- 服务器：
  - srun 28763 测试 4 个单元，共表达细胞数 79→36、12→11、42→16、1,509→684，均无退回；
  - 全量作业 28764，restatus 28765（afterok），13:25 UTC+8 提交。
- 小失误：本地一条命令里多写了一个读 stdin 的 `cat`，挂起后被我停止。它在本地生成的空占位文件已删除，未提交，也不影响仓库原有文件。
- v2 结果（已观察，13:27 UTC+8）：
  - 28764 运行 1:57、28765 运行 1:14，均 COMPLETED；用 v1 存储位复现 v1 状态的断言通过。
  - 状态：Keep 3,796,391 / Review 642,284 / Unresolved 439,674 / Contam 32,253。
  - 共表达细胞 424,323→145,454；只靠共表达一条证据的细胞 383,724→121,314；上皮+髓系 131,549→24,034；退回原下限的细胞 28,978 个。
  - 分位数敏感性：Review 在 q90/q99 下为 684,667 / 596,061，Contam 为 38,440 / 18,498。
  - 基质谱系的共表达残余为 6–7%。
  - 17 个汇总表已拷回 `runs/20261219_v31_l0_triage_v2_summary/`，SHA-256 与服务器一致。
- 建议（未执行）：L1 用 Keep + Unresolved 训练（4,236,065 个细胞），Review 只投影，Contam 不进入主统计；q90/q99 作敏感性分析。

## 追加：L1 谱系判定开始（2026-12-19，用户"Start L1"）

- 事件/取证时间：2026-12-19 14:05 UTC+8（06:05 UTC）。
- 问题：方案 L1 行要求在 V2 上重跑 atlas31 谱系判定规则，PCA 邻居投票为主、scVI 为辅；两路不一致的细胞标为 review，不自动改判；在共有细胞上与 atlas31 核对一致率。
- 只读取证（已观察）：
  - atlas31 的判定分三步：`features.py`（标志 panel 21×8 + CellTypist Immune_All_Low 线性打分，只对 top<10 且 det≥1 的细胞打分）、`cpu_project.py`（参考锚点 K=25，权重 1/(d+0.001)，排除同单元锚点）、`annotate.py`（决策规则）。
  - 服务器上 CellTypist 模型的 SHA-256（290874d3…）与 atlas31 记录的 `model.sha256` 一致。
  - V2 的 `raw.py` 用原始计数（不经 DecontX）、按 UMI 总数做 CP10k log1p，计算同一标志打分，存为 `meta.marker`。它没有保存 top/gap/det，也没有 CellTypist 结果，所以 L1 需要按单元重算。
- 方法（规则不改，只换输入）：
  - 每个单元从原始计数重算 mark/top/gap/det 和 CellTypist 分数，并逐行断言 mark 等于 V2 `meta.marker`；同时按条形码取 atlas31 的标签，记录共有细胞。
  - 锚点 = V2 参考行（132,000）中有标志且 L0-v2 状态为 Keep 的细胞。
  - 投票分别在 V2 `pca.npy`（主）和 `scVI.npy`（辅）上做；另用全部有标志的参考行作锚点再跑一次 PCA 投票，作为锚点敏感性。
  - 两路各自套用 atlas31 决策规则。L1 标签 = PCA 结果；PCA 为 Unknown 或与 scVI 不同时标 review，不改判。
  - 人群划分：Keep + Unresolved 为主统计；Review 只投影（作为查询，不作锚点）；Contam 不进入主统计。q90/q99 状态按 L0 v2 的逻辑重算，作组成敏感性。
- 回归设计：`regress` 模式先在 atlas31 自己的 x.bin 上重算 4 个单元的 calls，与 `calls.npz` 比对；再用 atlas31 的 calls + vote 逐细胞复现全部 4,749,576 个 atlas31 标签、置信度和亚型。
- 代码：`scripts/v31_l1_lineage_v1/`
  - `l1_rules.py`（SHA-256 0521acb3…）
  - `l1_lineage.py`（ec8b9425…）
  - `run_l1.sh`（eccc6910…）
  - `test_l1_rules.py`（6abee970…）
- 合成测试 PASS：决策函数与 atlas31 字符串版逐行一致（20,000 个随机细胞），稀疏 CellTypist 与稠密计算一致，同单元锚点被排除，combine 不改判。汇总函数在合成细胞上端到端跑通。
- 服务器：脚本部署到 `${RESULTS_ROOT}/atlas31_l1_lineage_20261219`，SHA 一致；测试作业 28768（测试 + regress + 4 单元 calls）14:06 UTC+8 提交。
- 状态：执行中；结果未验证。
- 测试作业 28768（已观察，14:07–14:08 UTC+8，用时 34 秒，COMPLETED 0:0）：
  - 服务器上的合成测试 PASS。
  - regress：atlas31 自己的输入上，单元 0/400/800/1100 重算的 calls 与 `calls.npz` 一致（mark/top/det/ct 逐行相同，gap/best/margin 在容差内）；4,749,576 个 atlas31 标签、置信度和亚型全部逐细胞复现。
  - V2 calls 测试：4 个单元重算的 mark 与 `meta.marker` 逐行一致（断言通过）。atlas31 的细胞全部能在 V2 base 行中按条形码找到（1224/1224、2122/2122、7377/7377、12633/12633）。CellTypist 特征覆盖率 0.85–0.93。
  - sklearn 提示模型由 0.24.1 版本 pickle。代码只读取系数、截距、均值和标准差数组，regress 已证明打分与 atlas31 一致，所以不影响结果。
- 阻塞（14:17 UTC+8）：准备提交全量 calls → vote → decide 链时，用户的 Mac 失去连接，命令没有发出，服务器上没有新作业。待 Mac 重连后提交：calls 作业为 32 核 / 400G / L1_PROCS=24，vote 为 32 核 / 400G（afterok），decide 为 8 核 / 200G（afterok）。
- Mac 重连后于 14:24 UTC+8 提交全量链（14:21 还断开过一次，那次命令同样没有发出）：
  - calls 28771：1:09 完成，1139 个单元的 mark 全部等于 `meta.marker`；
  - vote 28772：9:37 完成，锚点 117,814 个，其中 Keep 104,270 个；
  - decide 28773：1:09 完成，q95 状态与 L0 v2 逐行一致。
  三个作业均 COMPLETED 0:0，14:38 UTC+8 结束。
- L1 结果（已观察，取证时间 14:45 UTC+8）：
  - 主统计 4,236,065 个细胞中，有谱系的占 88.1%。
  - PCA 与 scVI 从不判出不同谱系，这是规则结构决定的：输出只能是 top 或 Unknown。
  - PCA 接受、scVI 否决 76,897 个（1.8%），标 review；反向 41,514 个。
  - NK：scVI 多接受 12,737 个，少接受 4,487 个；Glial、Hepatocyte、Neuroendocrine 的 scVI 否决率为 10–17%；pDC 和 Mast 两路几乎一致。
  - 与 atlas31 的一致率：总一致 97.0%，两边都有谱系时 99.96%；NK 召回率 87.3%。
  - 锚点敏感性 ≥98.7%；q90/q99 下组成变化 ≤4%。
- 15 个汇总表已拷回 `runs/20261219_v31_l1_lineage_v1_summary/`，SHA-256 逐一与服务器一致。运行记录和 STATUS 已更新。
- 解释（未验证）：scVI 否决组织特异谱系，是因为来源批次校正与谱系混杂；NK 的下降来自 PCA 中投票偏向 T。
- 未完成：显示用双 UMAP。
- 下一步建议：L2 淋巴区复核 NK；组织特异谱系做来源内核查。

## 追加：L1 显示用双 UMAP（2026-12-19，用户"make the dual UMAP"）

- 事件时间：16:30–17:10 UTC+8。
- 只读检查（已观察）：V2 `maps_v1/{PCA,scVI}_large.npy` 为 132,000×2，行序与 `reference.npy` 一致（来自 `layout.py`：每个空间的参考图 + `sc.tl.umap`）。
- 新脚本 `scripts/v31_l1_lineage_v1/l1_dual_umap.py`（SHA-256 03f80663…）：不重算坐标，只读 L1 私有表，去掉 Contam。按 dataviz 规则，散点只用前 3 个已验证的分类色，其余用灰色作背景，按区室分面。合成数据先跑通并目视检查。
- 作业 28789：9 秒 COMPLETED，绘制 131,494 个细胞（去掉 506 个 Contam）。
- 传输：经跳板一次性拷贝大文件两次中断（只到 147 KB / 82 KB，部分文件已被覆盖），改为 64 KB 分块、每块重试 3 次，三个文件全部完整，SHA 与服务器一致。文件放在用户 Mac 的 `l1_dual_umap_20261219/`（git 检出目录之外，新建文件夹）。
- PNG 未入库：容器无法取得这两个二进制文件。面板计数表已入库，SHA 一致。
- 目视观察见运行记录，只作展示。
