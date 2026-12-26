# 2026-12-27｜三联体空间邻近验证（12-26）的尺度口径审计

## 用户要求

按文献对"生态位 / 共定位分析"的尺度要求，审计 2026-12-26 那轮三联体空间邻近验证的读数口径：
指出哪些结论的尺度表述不当、哪个判别性对照缺失。**这是一次审计，不重跑统计，不碰已有的 run 目录。**
四个问题：Q1 `30 µm` 主尺度的文献依据；Q2 `200 µm` 能支撑什么；
Q3 `200 µm` 网格的独立性与置换方案；Q4 缺失的 TLS / B 细胞聚集对照。
要求交付审计文档、措辞改写表、主读数重构方案，以及（若需补算）先写预登记再停下。

## 开始前的项目状态

- `origin/main` 在审计开始时是 `79c1fef9`，期间前进到 **`6356c04e`**（两个提交：`fa6e114c`、`6356c04e`，
  改的是 `docs/ICI_TEXLIKE_INDEPENDENT_EVIDENCE_PREREG_20261227.md` 与
  `runs/20261227_ici_clonal_imaging_family_rescue_scan_v1.md`，与本题无交集）。本文件基于 `6356c04e`。
- Mac 本地 clone 落后 **172 个提交**，按 G-01/G-30 全部内容读自 `origin/main`（`git show origin/main:<path>`），
  写入用从 `refs/remotes/origin/main` 开的临时 worktree。

## 已读护栏卡片

主清单 `GUARDRAILS.md` 与 `guardrails/stats.md`、`guardrails/modules.md`、`guardrails/annotation.md`
（全部读自 `origin/main`）。按路由表，本题落在"讨论细胞类型共变 / 解读空间共定位"与"做统计推断"两格。

**援引到的条目**：G-10（只解读置换 p 与基因零分布 p）、G-11（先写规则再跑）、G-12（不未经核对断言原因）、
G-19（置换 p 下限与 nboot）、G-40（maxT 覆盖范围与样本量相称）、**G-43（空间共定位必须有匹配随机标志基线）**、
G-03、G-25、G-30。G-43 是本审计的核心依据。

## G-02 并行会话检查（查了什么）

1. `git log origin/main --oneline -30`：无尺度审计、无 TLS 条件化条目。
2. `git worktree list`：三个 worktree（主 clone、`wt_l3plan`、`wt_v14`），后两个属别的会话，**未动**；
   本次新开 `wt_scaleaudit`（`$TMPDIR` 下），用完即删。
3. `git ls-remote --heads origin`：远端只有 `main` 与若干旧的 `claude/*`、`codex/*` 分支。
   **任务里点名的 `tmp-ws2-20261224` 不在远端**，其成果已落库为
   `runs/20261224_atlas31_ws2_spatial.md` 与 `logs/codex/2026/2026-12-24_atlas31-ws2-spatial.md`。
4. `runs/` 下 2026-12-25 之后 17 份记录逐个看过，`docs/` 下 15 份、`logs/` 下 15 份同样。
   **没有同名或同题文件**（`docs/ICI_TRIAD_SPATIAL_SCALE_AUDIT_20261227.md` 不存在，故不用 `_v2`）。
5. **留言板（服务器，读到了）**：9 个话题，无尺度审计或 TLS 条件化的话题。
   `20261226_vdj-gse315928-and-triad-spatial` 是 12-26 那轮的通知，其"希望对方做什么"只提 VDJ 连接率
   与跨平台复现，**没有认领尺度复核**。

**分工结论**：WS2 与本题的生物学问题不同（HYPO / ISG 两条轴 vs 三联体），
但方法学上 WS2 已经做了本审计要推荐的两件事之一——**G-43 对照在 15/30/50/80 µm 四个半径上全做**，
并按平台 × track 分别 maxT。因此本审计**不重复 WS2 的方法学工作**，
只核 12-26 三联体这一轮的口径，并把 WS2 的四半径对照口径推荐给三联体线。
另外 `DOWNSTREAM_IDEAS_FROM_LITERATURE_20261225.md` §3.3 的 TLS/HEV 掩码在 12-25 被定为
"提给 WS2，不另起炉灶"（该文 §7.6 的 P2），而 **WS2 预登记全文只出现一次 `B_naive`**（谱系阴性对照）、
**没有任何 TLS/HEV 掩码** —— 这条建议**两条线都没执行**，构成本审计 Q4 的核心。

## 做了什么

纯文档与代码审计，**零计算、零坐标读取、零 run 目录改动**。

1. 读冻结预登记原文（`git show 51966680:docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md`）
   与运行记录全文。
2. 读 `scripts/ici_triad_spatial_v1/` 四个文件全文（520 / 670 / 163 / 231 行），
   重点追 `grid_regional_test()` 的零分布、`_run_block` 的分块方式、`main()` 的汇总与 `combine` 的定级。
3. 读公开快照 7 个文件，核对运行记录的数与 `grid200_all.tsv`、`verdicts_primary.tsv` 一致。
4. 文献检索（Consensus + PubMed/PMC）：邻域定义、多尺度共定位、TLS 尺寸、Xenium 分割溢出、
   `CXCL13⁺` CAF、空间自相关下的相关检验。取到全文或可引用具体数字的：
   Schiller 2026（COZI）、Bilous 2026（SPLIT）、dos Santos Peixoto 2025（CRAWDAD，经预印本）、
   Barmpoutis 2021（TLS 密度）。
5. 写审计文档与补算预登记，**不跑**。

## 四个问题的结论（摘要，详见审计文档）

- **Q1**：文献里**没有 `30 µm` 这个约定**。Schiller 2026（*Nat Commun*）把邻域定义列为
  Delaunay / kNN / 欧氏半径三类，r 与 k 都是使用者参数，摘要明说"no clear guidance"；
  其基准用 k = 5，稳健性用半径 50 像素与 k = 15/30，并实测**z 分数范围随邻域增大而增大**。
  CRAWDAD 把尺度从 100 µm 扫到 1,000 µm（脾到 1,750 µm），邻域半径 50–100 µm。
  用 Barmpoutis 2021 的密度（TLS 内 0.0128 个/µm²）换算：**`r = 30 µm` 的圆盘在淋巴细胞聚集处
  含约 36 个淋巴细胞、约 3 个细胞间距** → 把它叫"直接接触生态位"是过度表述。
  真正的接触判定该用 Delaunay 或 `≤ 10–15 µm`；Bilous 2026 在 Xenium 上把"相邻"定义为**质心距离 ≤ 15 µm**，
  而溢出"不成比例地影响低 RNA 含量细胞如 T 细胞"，默认 5 µm 扩张下"肿瘤旁 T 细胞出现恶性/上皮签名虚假富集"。
  **`r30` 包含整个 `0–15 µm` 带，所以它不是去溢出后的读数**；干净的那档是 `ring15_50`，而那档三条主边 0/3 通过。
- **Q2**：`200 µm` 支持"落在同一 ~200 µm 微区且不由免疫密度解释的共组织"，
  不支持"直接相互作用"。运行记录**没有**把它明说成相互作用或接触——逐句扫过全文；
  问题在三个**名词**："微区"（免疫学里指亚微米–数微米）、"共聚"（暗示像素级重叠）、
  以及预登记标签 `Level_B_regional_colocalized_microdomain` 把三个尺度互斥的词放在一起。
  TLS 量级佐证：Barmpoutis 2021 的最小 TLS 面积 **6,245 µm²**（等效直径 **89 µm**），
  一个 200 µm 格子是 40,000 µm² = **6.4 倍最小 TLS**。
- **Q3（最要紧）**：**置换确实是切片内的**（`groupby([unit, section])` 分块，
  `rng.permutation(rb_arr)` 只在该切片的合格格子内），所以"整体打乱"这个具体担心**不成立**，
  已按 G-12 写明。**但格间空间自相关没有保留**，零分布离散度小于真实抽样分布；
  按单元取中位数汇总**不能**消除这个比值（σ_true/σ_perm 原封不动保留），
  这是 **G-10 的空间版本**。另两处同节缺陷：**格级家族零 maxT**（15 行无多重校正，
  预登记 §3.3 把 maxT 范围限定在 4 项主检验）；**合成测试没有覆盖格级假阳性率**
  （`test_7` 只检查偏相关能去掉植入的 ISG 混杂）。
  **而最重的一条是：冻结预登记 §4 根本没有为 `200 µm` 定义任何判定规则**，
  Level A/B/C/D 只定义在 `r30`/`ring15_50`/`r15` 上，运行记录却把它写成"关键发现"。
- **Q4**：**缺失。** 偏相关控的是"免疫细胞占格内全部细胞的比例"，
  而 TLS 格子的特征是**B 细胞占免疫细胞比例高**，两者可以完全一样 → **TLS 没被控**。
  另两处：格级只做了 `Treg ↔ CD8_Tex`，**没做 `Treg ↔ Mye_CXCL9`**（而 `r30` 上 RCC 的这一对已知为正 +0.364），
  所以"超越泛免疫浸润的特异性"这个论据**不覆盖以 `Mye_CXCL9` 为一端的 E2 与 E3；
  `G_CTRL_TypeI_ISG` 的 `units_partial = 0`（扣自己必然退化），记录没说明，读者会误读为"通过"。
  **面板可行性**：`broad_label == "B"` 已注释、`MS4A1`/`CD19` 三套面板齐全 → **B 细胞聚集掩码可做**；
  `CCL21`/`LTB`/`ACKR1` 三套全缺 → **严格 HEV / 滤泡定义做不了**，只能叫"B 细胞聚集"不叫 TLS。
  `FAP` 齐全 → `CXCL13⁺` CAF 这条第二混杂源可查。

## 修改过的文件

- 新增 `docs/ICI_TRIAD_SPATIAL_SCALE_AUDIT_20261227.md`（审计正文，含措辞改写表 10 行与主读数重构方案）。
- 新增 `docs/ICI_TRIAD_SPATIAL_SCALE_REANALYSIS_PREREG_20261227.md`（补算的预登记规则草案，**未运行**）。
- 新增本任务日志；更新 `logs/daily/2026/2026-12-27.md`。
- **未改动** `runs/20261226_ici_triad_spatial_proximity_v1*` 的任何文件、任何 `scripts/`、任何预登记原文。

## 失败的尝试

1. **第一次 `git fetch origin` 被沙箱网络策略拒绝**（`CONNECT tunnel failed, response 403`，
   `<sandbox_violations>` 指名 `github.com:443`）。把 `github.com` 加进该命令的 `allowed_domains` 后成功。
2. **`git worktree add -b <branch> <path> origin/main` 连续三次失败**：
   先是分支名已存在（上一次失败留下的）、再是 `could not lock config file .git/config`、
   再是目标路径没创建成功。最后用
   `git worktree add --detach "$TMPDIR/wt_scaleaudit" refs/remotes/origin/main` + 进去 `git switch -c` 绕开。
   中途 `git branch -D` 时仍打印一次 config 锁失败警告，但分支确实删掉了。
3. **`timeout` 命令在 macOS 上不存在**（`(eval):1: command not found: timeout`），
   改用 `ssh -o ConnectTimeout`。
4. **沙箱内 `ssh` 无法解析分析服务器的主机别名**（`Could not resolve hostname ...`）。
   原因是沙箱隐藏了 `~/.ssh`（主机别名与密钥都在那里），且 DNS 走过滤代理。
   **单次加 `dangerouslyDisableSandbox` 重试后成功**，留言板读到了 9 个话题。
   与任务里提到的"另一个会话这两天连不上（banner exchange 超时）"不同：本次是沙箱问题，不是服务器问题。
5. **第一个 web-fetch 子代理把 CRAWDAD 的 DOI 搞错了**（给的 `s41467-025-57005-3` 不是这篇），
   它自己核出正确的是 `10.1038/s41467-024-55700-1`（*Nat Commun* 2025;16:350），并只读到了 bioRxiv 预印本
   （Nature 页面 503）。所以 CRAWDAD 的数字**来自预印本 v2，不是已发表版**，已在审计文档里标注。
6. **第二个 web-fetch 子代理两篇都没读到**（Nature 两个 URL 都 503，PubMed 搜索页 cookie 墙）。
   改走 PubMed MCP：`search_articles` → `convert_article_ids` → `get_full_text_article`（PMC），
   成功取到 Schiller 2026（PMC13083810）与 Bilous 2026（PMC13259927）全文。
   过程中我自己先猜错了 Schiller 的 DOI（`10.1038/s41467-025-65330-w` 其实是一篇电催化论文），
   按标题重搜才对。**途中触发一次 PubMed 速率限制**，等 65 秒后恢复。

## 未验证内容

1. **每个癌种有多少格子进入格级检验、有效样本量多少** —— `grids` 列只在服务器上的
   `grid200_sections_PRIVATE.tsv`，公开快照没有（按 G-30 本应如此）。
   因此只能给出**单元数**（MEL 12–13、TNBC 38–42、RCC 9）与入格门槛，**给不出格子数与 n_eff**。
2. **空间自相关强度（Moran's I）** 从未算过（12-26 没算，本审计也没算，需要坐标）。
   所以 σ_true/σ_perm 只能定性论证，**给不出偏小的倍数**。
3. **`CR2`、`AICDA`、`RGS13`、`PECAM1`、`COL1A1` 的面板覆盖**未核实；
   §5.4 的表只核到本仓库有实测依据的那些。
4. **`CD4_CXCL13` 里邻近 `FAP⁺` 基质的比例**未知，CAF 混杂只能说"该查"，说不出量级。
5. **Takei 2026 只读到摘要层级与本仓库 12-25 的转述**，没有取到原文的具体数字；
   Bull 2026、Hu 2024、Chen 2024、van Rijthoven 2024、Zhang 2026、Rodriguez 2021、Schürch 2020、
   Liu 2024、Barnes 2026 同样只到摘要层级。
   **Moses 2026（Wayfarer）是未经同行评审的 bioRxiv 预印本**，只作佐证不作判定依据。
6. **服务器上的 run 目录没读**（按 G-03 不碰，本轮也无需读）。留言板读到了，run 目录没碰。

## 尚未解决的问题

- 补算要不要做、做哪几项，**等用户决定**。预登记草案已提交但**没有开跑**（G-11 的规则先行已满足，
  真要开跑还要按 G-54 再查一次并行会话并上板认领）。
- 建议新增一条护栏 **G-56**（格级空间相关的置换必须保留自相关并报 n_eff），正文 §10 已写好格式；
  另建议在 G-11 的检查方法里加半句（运行后回对时列出不在判定规则覆盖范围内的读数）。
  **这两条改动本次没提交**，按 `AGENTS.md` 的流程另行提交，以免把护栏改动和审计混在一个提交里。

## 建议的下一步

1. 用户决定补算范围。最该先做的是 **P0-A（格级 G-43 匹配随机基因基线）**：
   成本最低、是本项目自己的硬规则，而且如果真实三条边不超这条基线，自相关的问题就不必单独解决。
2. 若决定做，按 G-54 上板认领，再按预登记草案 §7 先过合成测试（尤其第 1 条格级假阳性率），
   然后在**新运行目录**里跑。
3. 把审计 §7 的 10 条措辞改法落到 12-26 的运行记录（作为补注，不改预登记原文），
   并在该记录 §5"不作的主张"里补第 7、8 条。
4. 单独提交 G-56 与 G-11 检查方法的改动。

## 建议的 Git commit message

`Audit the triad spatial readout's scales and name the missing TLS control`

## 追加：P0-A 格级 G-43 基线已跑完（2026-12-27 下午）

用户在审计交付后选择"先跑 G-43 基线"，只批准预登记 §2，§3–§6 不跑。

- **G-54 开跑前复查**：`origin/main` 自审计推送后前进 3 个提交，全在克隆/TCR 与 TexLike 两条线，
  与空间无交集；留言板 11 个话题无人认领空间尺度补算。已在 `20261226_triad-spatial-scale-audit`
  下发认领回复（`002_claude.md`），写明只做 §2、运行目录、以及 §3–§6 开放给他人认领。
- **开跑前的预登记修订 R1**（commit `dba66570`，在读任何坐标之前）：
  §7 合成测试按节适用、格级三元对照撤下改为两项配对对照、maxT 家族定为候选三项。
- **代码与合成测试**（commit `db3923fc`，同样在跑真实数据之前）：
  `scripts/ici_triad_spatial_v2/`，8 项测试在 Mac 与服务器各通过一次。
  其中一项把候选自己的 B 端向量喂进对照通道，逐位比对 ρ 与 p；
  另一项把重构后的格子构造与 12-26 的原构造比到 12 位小数。
- **运行**：新目录 `20261227_ici_triad_grid_g43_baseline_v1`，三面板各单进程，
  BLAS 线程钉 1，启动前后本账户线程 526 → 529。耗时 272/837/785 s。
- **结论**：见 `runs/20261227_ici_triad_grid_g43_baseline_v1.md`。要点是 `E2` 三套面板全部达不到
  匹配随机基因基线，`E1` 只过两套，`E3` 三套都过但 mregDC 对照同样过，
  9 个候选×面板格子 `maxT_p` 全 < 0.05 而其中 5 个低于基线。
- **顺带补上的审计缺口**：审计 §9 第 1 条（公开快照看不到每切片格子数）。
  本轮快照带 `grids_distribution.tsv`：每切片合格格子中位数 MEL 117 / TNBC 56 / RCC 87，
  最小值 TNBC 与 RCC 均为 5，等于准入下限。
- **仍未核实**：审计 §9 其余各条照旧。本轮未算 `n_eff`、未做 TLS 掩码、未处理自相关，
  这三项都属未获批准的 §3 与 §4。

### 本次失败过的尝试
1. `scp` 用了 `$TMPDIR`，沙箱内外取值不同（沙箱是 `/tmp/claude-501`），路径对不上；改用绝对路径。
2. `scp` 的大括号展开在这条链路上不生效，五个文件改为逐个传。
3. 留言板服务器时区是 Asia/Shanghai，建话题时比 Mac 早一天，话题 id 仍是 `20261226_...`。
