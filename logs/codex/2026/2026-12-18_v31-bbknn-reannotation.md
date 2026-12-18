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
