# GUARDRAILS：所有 agent 开工前必读

> 状态：**现行**（2026-12-22 改为“主清单 + 专题卡片”结构）。
> 适用于在本项目工作的所有 agent，包括 Claude、Codex、Gemini 以及之后接入的其他工具，也适用于人。
> **以 `origin/main` 为准**：先 `git fetch origin`，再 `git show origin/main:GUARDRAILS.md`；卡片同理，如 `git show origin/main:guardrails/gene-space.md`。

怎么用：先读完本页，再按下面的路由表打开需要的卡片，不用全读。

## 路由表：做这些事之前，先读对应的卡片

| 你准备做的事 | 先读 |
|---|---|
| 读表达矩阵、取基因交集、选 HVG、按基因过滤、判断某基因“测没测到” | [guardrails/gene-space.md](guardrails/gene-space.md) |
| 用 atlas31 标签、给簇命名、算细胞比例，或结论涉及 DC、CD4/CD8 | [guardrails/annotation.md](guardrails/annotation.md) |
| 运行或解读 CoVarNet、DIALOGUE、MOFAcell、CellChat、CellPhoneDB，讨论细胞类型共变 | [guardrails/modules.md](guardrails/modules.md) |
| 做差异表达、引用 logFC、划分验证集，或使用治疗、应答队列 | [guardrails/stats.md](guardrails/stats.md) |
| 在服务器上提交、终止、恢复任务，或写入、下载大量数据 | [guardrails/server.md](guardrails/server.md) |
| 写对外发布的 skill 或文档 | [guardrails/publishing.md](guardrails/publishing.md) |

- **任务中途换了动作，要回来再查一次表。** 例如从看图转到重新取基因，就要补读 gene-space。
- **在任务日志里写明读了哪几张卡**，方便事后核对。

## 全局规则（任何任务都适用）

### 开工前

- **G-01 读 `origin/main`，不要读本地旧副本**。原因：2026-12-08，有会话因为 clone 落后 877 个提交，把旧树里才存在的问题当成了「坏链接」。检查方法：`git rev-list --count HEAD..origin/main` 的结果应为 0，否则改读远端版本，或者从 `origin/main` 开一个 worktree 再写。
- **G-02 开工前先查有没有并行会话在做同一件事**。查法：列出 `${PANCANCER_ROOT}/Project_v5/runs/`，在本仓库里 grep 方法名，并看 `runs/` 和最近的日志。原因：2026-12-07/08，MOFAcell 被重复跑了一遍，而另一会话早已完成预登记的 pilot。如果已有人覆盖了部分内容：只读它的目录，复用代码时复制出来，只做不重叠的部分，并告诉用户如何分工。
- **G-54 预登记冻结之后、开跑之前，再查一次并行会话，并把认领发到留言板**。原因：2026-12-26，本会话推完 §4.3 验收记录后，把「下一步跑 A2」只写在自己的 run 记录里；20 分钟内另一会话复用那份验收读取器，跑完了同一份修订的整个临床分支（含 A2 三项标本检查），等再开工时效应已经不盲，A2 只剩事后核对。G-02 的「开工前查一次」挡不住这种撞车：冻结到开跑之间常隔几小时，而别人正是顺着你刚推上去的记录往下做。检查方法：开跑前再看一遍 `runs/` 与 `origin/main` 的新提交，并发一条 `board.sh notice`，写明认领哪份预登记的哪一节、用哪个 run 目录；已被别人推过的部分只核对，不重跑。→ `runs/20261226_ici_clonal_multisource_tcr_acceptance_v1.md`
  - 状态：现行。失效条件：无。
- **G-03 不碰别人创建的 run 目录**，不覆盖已有输出目录，新输出写到新目录。→ ADR-0007 §0
- **G-04 「5M 数据」指的是 `integration_v2.zarr`（4.72M 细胞）**，snRNA-seq 不纳入。来源分两级准入：`composition_valid` 用于成分分析，`state_valid` 只用于表达状态分析。原因：2026-12-07 用户已定，之后仍有会话用了旧的 V7 merge 对象。→ `docs/NEXT_PHASE_PLAN_20261207.md`

### 统计与解读

- **G-10 关联检验只解读 within-source permutation p 和 matched gene-null p**，不解读模型 SE、Wald z 或基于模型的 CI。没有 permutation p 的行视为不可解读。原因：2026-12-06 做 CM07–DDR1 合成检验时，GLM 的 SE 比置换分布的离散度小约 50 倍，在零假设下 z 也能达到 16–19。
- **G-11 先写规则文件并提交，再运行**。运行之后只修代码错误。如果规则本身错了，两个版本都保留并报告，并标注为 post hoc。原因：v2b、v2d 的阈值都是看过结果之后才定的。→ ADR-0005 §5
- **G-12 不要未经核对就断言原因**。没查过元数据或 run 记录时，原因一律标为「假设」。atlas31 的来源**基本排除了 enriched/sorted 样本**，所以某类细胞少，主要原因通常是组织类型、QC 损失或难以捕获（例如 RNA 含量低的中性粒细胞）。原因：2026-12-20 有会话把这种现象误归因为 CD45 富集。

### 服务器与公开仓库

- **G-20 启动任何 Pool 或 `xargs -P` 之前，先把 BLAS 线程限制为 1**：`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`。启动后检查本账户的线程总数。账户级的线程上限由所有会话共享。原因：2026-12-09 有一个任务未限制线程，导致本账户几分钟内无法新建 ssh 登录，其他会话的任务也无法启动新进程。
- **G-21 删除文件前，必须做完整的引用扫描，并逐项获得用户同意**。不能用 atime 判断数据冷热，因为它已被全盘扫描刷新过，要用 mtime 加 run 记录。旧项目的部分目录仍是上游依赖，**不能批量删除**。原因：2026-12-06 曾在没有副本的情况下删掉 123 GB。→ `inventories/analysis/2026-12-17/server_storage_*`
- **G-30 本仓库是公开的**：
  - 不写绝对服务器路径（用 `${PANCANCER_ROOT}/...`），不写主机名、用户名，不放患者行、矩阵或凭据；
  - 只做普通 push，不 force，不 rebase；
  - 写入前先 `fetch` 并合并 `origin/main`；
  - 本地 clone 有别的会话的未提交修改时，从 `origin/main` 开一个临时 worktree 来写。

## 发现新的提点，写到哪里

只写在自己的日志或私有 memory 里不算。依次问三个问题：

1. **不相关的任务违反了，也会出大事吗？** 是 → 写进本页的全局规则。本页控制在 100 行以内。
2. **只在做某类操作时才会错？** 是 → 写进对应的卡片，并确认路由表里有这个动作。没有合适的卡片就新建一张，并在路由表里加一行。
3. **只和某一个文件或某一次运行有关？** 是 → 写在那个文件旁边或 run 记录里，不进清单。

格式如下，编号接着全仓库最大的 G 编号往后排（目前到 G-54），不重复使用：

```
- **G-xx 规则（一句话，祈使句）**。原因：日期 + 出了什么错 / 用户怎么定的。检查方法：怎么确认没犯。→ 链接
  - 状态：现行 / 待验证。失效条件：什么发生后可以撤掉；长期有效就写“无”。
```

- 卡片里某个小专题超过约 15 行时，拆成单独一张卡，并更新路由表。
- 规则失效后，移到所在文件末尾的“归档”一节，写明日期和原因，编号不变。
- 新增和修改都按 `AGENTS.md` 的流程提交，并记在任务日志里。两份文件冲突时，按更严格的执行。
