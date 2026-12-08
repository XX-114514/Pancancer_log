# 2026-12-07 Treg–Tex 通讯补充分析

用户要求按计划为预印本 v3 的 Treg–Tex 耦联补通讯分析，之后要求把发现同步到本仓库。两个会话协作：另一会话在旧服务器完成阶段 0、轴清单冻结、合成检验和重建标签的阶段 1；本会话（WEHI）提供原稿标签、完成换标签重跑并写本记录。结果见[运行记录](../../../runs/20261207_treg_tex_communication_v1.md)。

## 开始前的状态

- 另一会话的阶段 1 结论为 0/24，并注明重建标签的 Tex 有来源偏倚；换原稿标签的重跑脚本已备好，等待 `cells_phaseB_states.tsv.gz`，该文件只在 WEHI。
- 本地克隆落后 origin/main 124 个提交并有无关的未提交修改，所以在独立 worktree 上从 origin/main 开始，未触碰原工作区。

## 本会话执行

1. 在 WEHI 找到原稿标签表（276,787 行，含 `state` 列），记录 sha256 `6f079f81…54e48d65`。
2. 传输到旧服务器。SSH 上行失败：scp 传到 32 KB 超时；rsync 传到 262 KB 后卡住；32 KB 分块仍超时；限速续传循环 27 次全部超时。经用户同意改走 R2 桶，旧服务器用 rclone 拉取，两端 sha256 一致。用户确认后已删除桶中的副本。
3. 启动 `03_rerun_manuscript_labels.sh`。第一次在表头检查处退出，无输出；原因是 `pipefail` 加 `head -1`。把该行换成 awk 检查后重启，细胞键 276,787/276,787 重合，发现集与留出集都跑完。
4. 读两套结果表并写对比说明到服务器运行目录。
5. 按用户要求把 WEHI 上的原稿 T 细胞状态目录从 scratch 搬到持久存储，4,656 个文件逐个校验 sha256 后删除原件，原路径留符号链接。
6. 取回脚本、冻结文件和汇总级结果表入库。

## 关键发现

- 原稿标签下发现集基线耦联为 0.46（重建标签 0.19），留出集两套都是 0.57。
- 原稿标签下 2/24 得到支持；留出集确认 1 项（髓系 CXCL9/10 对 Tex/CD8，r=0.85，n=18）。
- 该信号不解释耦联，方向未定。解释和边界见运行记录。

## 验证

- 两套 `results_discovery.tsv` 的支持数由本会话从文件重新计数：0/24 和 2/24。
- 基线耦联数值取自两套 `baseline_coupling_*.tsv`。
- 阶段 0 的数字取自另一会话的说明，本会话没有从阶段 0 表格重新计算。
- 入库前检查：新增文件不含主机路径、账户名或凭据；未入库逐单位表和矩阵。

## 失败尝试

- 我写的分块传输脚本第一版因 SSH 连接复用套接字路径过长而失败，与链路无关；去掉后仍因上行超时失败。
- 一次进程清理命令匹配到了自身所在的 shell，重跑后正常。

## 未验证与未解决

- 原稿标签的结果是事后换标签，不是独立预登记检验。
- CXCL9/10 与 Tex 的方向、是否有空间共定位，未检验。
- 服务器上另一会话写的 `README.md` 仍是换标签前的结论，未改动；换标签的结果在同目录的 `RESULTS_manuscript_labels.md`。

## 修改的文件

- `runs/20261207_treg_tex_communication_v1.md`、`runs/README.md`
- `methods/treg-tex-communication-frozen-axes-v1-20261207.md`、`…-v2-20261207.md`（冻结文件原样）
- `scripts/treg_tex_communication_v1/`（服务器脚本；`03` 脚本的解释器路径改为环境变量）
- `inventories/analysis/2026-12-07/treg_tex_communication_v1/`
- `logs/daily/2026/2026-12-07.md`、本日志

## 下一步

阶段 2 空间检验，候选为髓系 CXCL9/10 与 Tex 的共定位，队列 GSE348499。v3 正文是否提及这一结果由用户决定。

建议的提交信息：`Record Treg–Tex communication supplement: 0/24 with rebuilt labels, 2/24 with manuscript labels, CXCL9/10–Tex confirmed in hold-out`

## 发布收据

- 内容提交 `d883f909ee4575fffeabfb430443f7b7ac9aa2eb`，普通 push 到 origin main（此前远端为 `8c1385bb`，无需合并），推送时间 2026-12-07T11:19:27Z。
- 核验：推送后 `git ls-remote origin refs/heads/main` 返回同一 SHA。
- 推送前检查：`git diff --check` 通过；`validate_repository.sh` 0 错误；`validate_releases.sh` 0 错误（其中依赖 `rg` 的一步因本机没有该命令未执行）；单元测试 656 项中 4 项报错，原因是本机线程数上限、缺少 `ATLAS_SYMPHONY_WHEEL` 和缺少一个配置文件，均为注释相关的既有测试，与本次新增文件无关。

## 2026-12-08 补记：另一会话的独立核验

用户要求把上一轮发现同步到本仓库并检查文件是否传好。取证时间 2026-12-08（UTC+8 下午；服务器文件时间为服务器本地时钟）。本节由完成阶段 0 和重建标签阶段 1 的会话撰写。

已观察事实：

- 开始时本仓库已有上面的记录（提交 `d883f909`、`ac7507d3`），所以这次没有重复入库结果表，只补核验和状态。
- 旧服务器运行目录的 `incoming_manuscript_labels/cells_phaseB_states.tsv.gz`：1,549,255 字节，`gzip -t` 通过，含表头 276,788 行，sha256 `6f079f81766059620160cca0823809d1b61a7b488820c471fdff0b5054e48d65`，与上文和运行记录一致。列为 `row, leiden_fine, lineage, state, cycling, stress_flag, ct_Low, ct_Low_mv, subcluster`。
- 换标签重跑的产物齐全：`phase1_inputs_manuscript/`、`phase1_results_manuscript/`（发现集与留出集的结果表、基线耦联表、收据）和日志。
- 从 `02_discovery_manuscript.log`、`02_holdout_manuscript.log` 和两张 `baseline_coupling_*.tsv` 逐项读回，运行记录中的数值与之一致：发现集合并 r=0.457（n=76，置换 p=0.0003），留出集合并 r=0.573（n=28，p=0.0008）；E2_B2b 发现集 r=0.480、q=0.0007 / 0.007，留出集 r=0.851、q=0.0001 / 0.003；E3_A3 发现集衰减 0.071、q=0.008 / 0.033，留出集衰减 0.001、p=0.45。收据显示置换 10,000 次、基因零分布 1,000 次、种子 20261207，留出集只跑了这两项。
- 行号对齐检查（本次新增）：标签表的键是图谱行号，不是条形码，所以另外核对了它与参考细胞表是否同序。标签表前几行的 `row` 与 `subcluster` 同参考细胞表逐行相同。原稿标签与重建标签按行号连接后，谱系一致率 76.2%；原稿 Treg 24,351 个中 20,795 个（85%）在重建标签中也是 Treg；原稿 Tex 26,572 个中 15,993 个（60%）在重建标签中也是 Tex，其余主要落在 GZMK Tem 和其他 CD8。重建标签的 Tex 中有 5,713 个在原稿标签里是 CD8 TRM。

解释：

- 行号若错位，Treg 的一致率不会到 85%，所以两套结果的差异来自 Tex 的划界不同，不是键没对上。这与“重建标签的 Tex 有来源偏倚”的既有说明一致。
- 只解释置换 p 和基因零分布 p，未使用模型标准误。

未验证：

- 没有重跑任何检验，只读回已有输出。
- 没有取得原稿的 `phaseB_results.tsv`，所以原稿标签下的基线耦联（发现集 0.46）没有同原稿表逐层对账，只能说与正文报告的范围相符。
- 服务器运行目录的 `README.md` 仍是换标签前的结论，换标签的结果在同目录 `RESULTS_manuscript_labels.md`。

本次修改：`STATUS.md`、`TODO.md`、`logs/daily/2026/2026-12-08.md`、本日志。

建议的提交信息：`records: Treg–Tex communication - independent check of manuscript-label file and rerun, status and phase-2 TODO (2026-12-08)`

## 2026-12-08 补记：阶段 2 空间检验计划冻结

用户要求起草阶段 2 方案。只写计划，没有执行任何空间检验。

- 计划文件：[空间检验计划 v1](../../../methods/treg-tex-spatial-test-plan-v1-20261208.md)，sha256 `429e2209c58e60c7a490221a053573dd4f4a3490bd2ddf79ece52fc2d2df8edb`，冻结时间 2026-12-08T07:41:05Z。
- 写计划前检查过的内容：2026-12-03 Tex 空间验证的说明和可测性表、血管线的空间计划与 TNBC 分型脚本、一名患者矩阵的基因名（核对 CXCL9/10、耗竭和 Treg 标记是否在面板内）。
- 关键设计决定及理由：
  - 状态用标记代理而非标签转移，因为 12 月 4 日的校准显示 Tex 标签在该面板上召回只有 1%–5%。
  - 纳入门槛直接定为每类 30 个锚点。血管线在同一队列上按 200 的门槛只有 2 名患者达标，事后才下调。
  - 除方块内置换外加随机基因对零分布，因为 CXCL9/10 和耗竭标记的检出都依赖局部深度。
  - S2（Treg 是否在同一位置富集）列为主检验，因为它决定对耦联的解读。
- 冻结前看过和没看过的内容写在计划文件末尾。没有计算或读取任何 CXCL9/10 与 T 细胞状态之间的空间统计量。
- 未做：四道关口、合成检验、S1–S3。

本次修改：新增计划文件；更新 `TODO.md`、`logs/daily/2026/2026-12-08.md`、本日志。

建议的提交信息：`methods: frozen spatial test plan for the Treg–Tex communication supplement, phase 2 (2026-12-08)`

## 2026-12-08 补记：阶段 2 执行

用户确认按冻结的计划执行。结果见[运行记录](../../../runs/20261208_treg_tex_spatial_v1.md)。

执行顺序（服务器时钟 UTC+8，2026-12-08 下午；关键时点的 UTC 见哈希文件）：

1. 写 `p2_prep.py`（分型规则照搬血管线的 `sp_typing_tnbc.py`）和 `p2_test.py`，本机语法检查后上传。
2. 预处理第一次启动后发现 7 名患者因面板缺 TNFRSF4 被跳过。停掉，改为缺失的可选标记视为未检出，重跑，44 名患者全部进入。停进程时用的匹配命令把自己的远程 shell 也结束了，确认状态后重新启动。
3. 关口模式（只数合格人数，不算效应）：S1 19 名、S2 23 名、S3 40 名。
4. 合成检验：无效应 0/5 被判为支持，植入 2/2 检出。汇总文件里“植入是否都检出”一栏第一版写成了否，查表发现两个植入种子都满足判定条件，是汇总那一行对全部行取 all 的代码错误；改正并保留原文件。
5. 把关口数字和六处补充、偏离写入运行目录的 README，记哈希（2026-12-08T08:20:16Z），然后才启动真实检验（96 秒）。
6. 读回结果表；补算了一个事后读数（S3 未校正深度的相关及其置换 p），在运行记录中标明为事后、不进入判定。
7. 取回汇总表和脚本入库。入库前检查不含主机路径和账户名。

已观察事实与解释的区分、结论边界写在运行记录里。只解释了置换 p 和基因零分布 p。

未验证与未做：

- 肾癌 Xenium 上的方向性重复没有做。
- 没有第二个人或第二个会话独立复算这些数字。
- 事后补算的那个读数没有基因零分布。

本次修改：新增运行记录、`inventories/analysis/2026-12-08/treg_tex_spatial_v1/`、`scripts/treg_tex_spatial_v1/`；更新 `STATUS.md`、`TODO.md`、`runs/README.md`、`logs/daily/2026/2026-12-08.md`、本日志。

建议的提交信息：`records: Treg–Tex phase 2 on TNBC Xenium - patient-level CXCL9/10–Tex covariation replicates, local enrichment not supported (2026-12-08)`

## 2026-12-08 补记：肾癌方向性重复

用户要求继续。补做计划里列为探索性的肾癌 Xenium 重复。

- 先把执行细则（未治疗患者、切片效应取患者内中位数、只报方向、不做 S3）追加到运行目录的 README，再启动预处理和检验。
- 新脚本 `p2_prep_rcc.py`（分型照搬血管线 `sp_typing.py`）；`p2_test_v2_replicate_mode.py` 在原检验脚本上加了一个只跑 S1、S2 的模式，原脚本保留不动。
- 结果：S1 8 名患者中 6 名为正，均值 +1.68 个百分点；S2 4 / 8，均值 −0.91。已写入[阶段 2 运行记录](../../../runs/20261208_treg_tex_spatial_v1.md)。
- 切片级的 p 没有用于判定，原因写在运行记录里。
- 未验证：仍没有独立复算。

建议的提交信息：`records: Treg–Tex phase 2 - direction-only replication on RCC Xenium (2026-12-08)`

