# 2026-12-09 T2 免疫治疗图谱 v2：新数据检查与全量整合准备

- 执行者：Claude Code。
- [运行记录](../../../runs/20261209_ici_atlas_v2_full_integration_prep_v1.md) · [脚本](../../../scripts/ici_atlas_v2_full_integration_prep_v1/)
- 时间：服务器时钟 2026-12-08 约 22:00–23:30（UTC+8）；本机日期 2026-12-09。UTC 记为 unknown。

## 用户要求

推进 T2：检查新下载的免疫数据情况，同时准备全量整合和注释。（原话中“新家在等”按“新下载的”理解，这是我的解读。）

## 开始前的状态

- 服务器上有 12/06–07 另一会话留下的六个目录（计划、P1 标签、P2 下载、P3 准备、统一输入、去重与 QC），最后写入 2026-12-07 12:50，无进程在跑。
- 本仓库只有 daily log 提到这条线，没有运行记录。

## 执行过的步骤

1. 只读查看前序目录的登记表、整合计划、QC 收据和读取代码。
2. 新建运行目录；`inspect_objects.py` 逐个读取 20 个对象的 obs、var 和计数类型。
3. `01_build_cell_registry.py` 生成统一逐细胞登记和来源级汇总；合计与前序登记一致。
4. `02_assemble_counts.py`、`03_scvi_scanvi.py` 小样本试跑（36,000 细胞）。
5. 试跑后把 GSE315928 改为固定 T 谱系并重建登记。

## 关键发现

见运行记录。一句话：新数据本身没有问题（整数计数、键和注释齐全），瓶颈是 9 个来源约 331 万细胞没过文库级 QC；整合与大类注释的脚本已备好并通过小样本试跑，全量运行等 QC 口径确定。

## 失败尝试与修正

- 第一次汇总脚本用 heredoc 内联 f-string 报语法错，改为脚本文件。
- `scvi_py311` 环境导入 scanpy 时报 anndata 的 `SparseDataset` 导入错误；改用 `scvi` 环境（scvi-tools 1.4.1，GPU 可用）。
- 第一版把 GSE315928 当作有多个大类的来源，34% 的细胞映射不上；查看标签后确认是纯 T 细胞数据，改为固定谱系。小样本试跑用的是修正前的登记。
- 写 TODO.md 和 STATUS.md 时一行脚本先截断后读取，两个文件被清空；从 HEAD 恢复后重新加节，提交前的 diff 只有新增行。
- 随机抽行读 zarr 很慢（36,000 个细胞约 15 分钟）；全量运行是顺序整块读取，不走这条路径，但耗时未实测。

## 验证

- 登记合计：5,662,335 / 5,499,898 / 2,033,014，与前序 `dedup_qc_registry_receipt.json` 一致。
- 标签映射在本机对 47 个代表性作者标签做了单元核对，全部符合预期。
- 试跑中计数矩阵保持整数；留出来源的平衡准确率 0.76–0.90。

## 未验证

- 全量运行的耗时和内存。
- 作者标签到统一大类的映射表未人工逐条核对。
- GSE294273 文库级 QC 的产物未并入登记。
- 重建后的登记已读回：GSE315928 的 66,813 个细胞全部为 T，合计不变。小样本试跑没有用修正后的登记重跑。

## 修改的文件

- 新增 `runs/20261209_ici_atlas_v2_full_integration_prep_v1.md`、本日志、`scripts/ici_atlas_v2_full_integration_prep_v1/`（5 个脚本，路径由命令行传入；三个只读检查脚本留在运行目录）。
- `TODO.md`、`STATUS.md` 各加一节。

## 追加（同日）：启动全量运行

用户指示小样本通过后继续全量整合，按已有 skill 和之前的整合注释进行。

- 读了工作区的泛癌图谱整合 skill，对照后改了两处：高变基因改为 `seurat_v3`（原始计数、按来源合并排名），技术基因加入 MALAT1；新增 `04_harmony_overview.py`（skill 默认的 PCA + Harmony 配方，加留一来源的近邻标签迁移和混合度诊断）。scVI/scANVI 保留为第二种方法。
- `04_harmony_overview.py` 第一版 JSON 键名写错导致语法错误，改后在小样本上跑通。
- 全量运行由 `run_full.sh` 驱动：先汇集计数，再并行跑 scVI/scANVI（GPU）和 Harmony（CPU 32 线程）。启动前记录了脚本 sha256。服务器当时负载约 170（192 核）。
- QC 口径：用户没有单独回答这个问题，我采用了“初筛通过”。
- 写本节时全量运行处于计数读取阶段；`seurat_v3` 这一改动没有在小样本上试过。

## 建议的下一步

1. 用户定 QC 口径后启动全量整合（建议：初筛通过的 550 万细胞全部进入，文库级 QC 结果作为标志列保留，不作门槛；另以 203 万“QC 就绪”细胞跑一遍作敏感性对照）。
2. 人工核对标签映射表；向作者补充表取 GSE206325 的样本和细胞类型。
3. 定 T 细胞状态的参考标签来源，写 Tex 锚定分析的预登记。

## 建议的 commit message

`records: ICI atlas v2 - new-data check and full-integration preparation; smoke test passed, full run not started (2026-12-09)`

## 流程核查与文献对照(2026-12-09,服务器时间 05:15)

- 用户要求核查现有流程并和其他泛癌文献的整合流程对照。
- 新增只读核查脚本 `scripts/ici_atlas_v2_full_integration_prep_v1/audit_first_pass_scope.py`。
- 事实:first_pass 5,499,898 细胞里外周血 877,523、正常/癌旁 415,784、淋巴结 221,257、组织未登记 2,003,657;旧来源带入体外刺激 66,730、环境 RNA 待复核 70,519、残留双细胞 833;共享面板缺 CD4、CD1C、LILRA4、RGS5、ACKR1。
- 对照六篇文献的结论和建议见 `docs/ICI_ATLAS_V2_INTEGRATION_PIPELINE_REVIEW_20261209.md`。
- 全量运行状态:计数汇集完成,Harmony 和 scVI 两条支路已运行约 1 小时 45 分,均无输出文件;未中断。
- 未改 TODO.md / STATUS.md:TODO.md 有其他会话未提交的改动,为避免混入没有动它。

## 按文献流程修改(2026-12-09,服务器时间 05:30–06:20)

- 用户确认按文献流程修改。
- 新增脚本 05–08 和 `run_v2.sh`,以及只读核查脚本 `audit_panel_markers.py`;设计和事实见 `runs/20261209_ici_atlas_v2_freeze_candidate_v2.md`。
- 查清 CD4 掉出面板的原因(GSE294273 重复映射);新面板 16,788 基因。
- 组织类型:从另一会话已下载的 GEO 样本特征表和作者样本表补齐;直接抓 GEO 页面被验证码拦住,没有绕过。
- 小样本三步都跑通。一次出错:07 里对分类列做大小比较报 TypeError,已改为字符串计数。
- 全量 05 已启动,v2 链挂起等待;首轮全量运行保留。
- 我在自己的运行目录下新建了 `smoke/qc_v2`、`smoke/v2_assemble`、`smoke/v2_map`、`smoke/v2_bench` 和 `v2_candidate`;没有改动其他会话的目录。

## 全量结果读回与治疗前后 CoVarNet 方案(2026-12-10)

- v2 链和首轮运行都已正常结束;结果写进 `runs/20261209_ici_atlas_v2_freeze_candidate_v2.md` 第六节。
- 新增只读脚本 `09_paired_timepoint_audit.py`:肿瘤档 120 个患者有 ≥2 个时间点(6 个来源)。
- 用户提出用 CoVarNet 找治疗前后共变模块,再评估免疫效果和通讯;方案草案写在 `docs/ICI_ATLAS_V2_COVARNET_PREPOST_PLAN_20261210.md`,未冻结,未开始分析。
- 本地检出里 TODO.md 有其他会话未提交的改动,无法快进合并;这次在临时 worktree(基于 origin/main)里提交,没有动那份检出。

## CoVarNet 试点(2026-12-10)

- 用户决定:按修订方案,CoVarNet 只在全组织样本上拟合,先做试点,之后再考虑 DIALOGUE 和状态程序。
- 预登记先推送(`8dd84018`),再看结果。节点:用 R4 注释训练 CellTypist,迁移到 ICI 骨架细胞。
- 出错并修复:预测步 `usecols` 混用列名和列号;4 个浆细胞节点全 0 导致 min–max 失败;3 个全 0 样本被拟合去掉后配对检验找不到列;一个后台等待脚本用了 macOS 没有的 `timeout`,一直不会报告,已停掉换掉。
- 两处方法偏离(大类一致性改按池判断、去掉浆细胞节点)在看配对结果前做出,写在预登记文档第六节。
- 结果:没有模块满足预登记规则;与 Tex–Treg–Tph 对应的 CM04 三个来源都上升,联合 p=0.004,只有 GSE286827 单独显著。
- 应答追加(先推送预登记 `af365fd2` 再运行):CM04 的上升与应答无关(联合 p=0.73,三个来源方向不一致)。第一次运行漏掉了 GSE286827(患者 ID 双前缀),修复后重跑。
- K=8 拆分(预登记 `30d8c193`):CM04 拆为淋巴 CM08(Tex/CXCL13/Treg/NK)和髓系-基质 CM01。CM08 三来源同向上升,联合 p=0.016,只有 GSE286827 单独显著,敏感性对比不维持;两个子模块都与应答无关。试点结束,转 DIALOGUE。

## 运行检查与参数流程(2026-12-11)

- 用户要求检查整合运行情况并输出整体参数流程。
- 两条链都已结束且退出码为 0(结果已由另一会话在 12-10 读回,见运行记录第六节)。
- 新增只读脚本 `audit_t_nk_conflict.py`,发现 scANVI 把 26–41% 的骨架作者 T 细胞(CD3、CD8A 阳性)判成 NK,并查明 GSE236581、GSE246613 的作者 B 类混有浆细胞;写入运行记录第七节。
- 新增 `docs/ICI_ATLAS_V2_INTEGRATION_PARAMETERS_20261211.md`(完整参数与流程)。
- 本地日志仓库工作区有其他会话未提交的改动(TODO.md、DIALOGUE 脚本),快进合并会覆盖它们,所以这次在临时 worktree 里基于远端最新提交,没有动工作区。

## 2026-12-11 DIALOGUE 试点结果

- 两个版本(来源中心化/不中心化)k=5 拟合完成,导出 MCP 基因(23_dialogue_export.R),按预登记跑检验(24_dialogue_tests.py)。
- 主版本:主对比无一 q<0.1(最小 MCP5|CD4T p=0.008,q=0.16,仅 GSE286827 单独显著);判定规则无一满足;应答无关联(最小 q=0.14)。
- 敏感性对比 MCP2 在 T 细胞下降(q=0.011),仅来自 GSE236581,基因像应激/热休克,不当作治疗效应。
- 不中心化版本的程序与 CoVarNet CM01 相关达 ±0.7,主要反映来源/组成;两版本基因重叠低(Jaccard 0.20–0.35)。
- 详见 docs/ICI_ATLAS_V2_DIALOGUE_PILOT_PLAN_20261211.md「结果」。

## 2026-12-11 不用 scANVI 的大类重注释(聚类 + 标志基因 + CellTypist)

- 用户要求:不依赖自训 scANVI 标签,改用公开参考的自动注释或聚类后按标志基因人工注释。
- 新增脚本 `30_scvi_map_all.py`、`31_cluster_marker_annotate.py`、`32_celltypist_reference.py`、`33_consensus_broad.py`、`run_v3.sh`,均已在全量数据上运行完成。参数和结果见运行记录第八节。
- 已观察:
  - 50 个聚类,人工改判 3 个(pDC、肌成纤维/周细胞、低检出 T),3 个保留"不确定"(0.4% 细胞);
  - 免疫细胞与 CellTypist 一致率 0.966;
  - 骨架作者 T→NK 从 scANVI 的 26–41% 降到 0.8–8.7%;
  - 作者 B→浆细胞在 GSE236581、GSE246613、GSE200996 约占一半。
- 失败与修正:31 的 receipt 报 int64 序列化错误;33 的 CellTypist-Low 正则区分大小写,单核细胞标签漏映射。两处已修并重跑。
- 未做:已发表 scANVI 参考迁移(只覆盖肺,且需下载批准);恶性细胞 CNV;细注释。
- 建议 commit:`T2: label-free broad re-annotation (clusters + markers + CellTypist) replacing scANVI labels`

## 2026-12-12 DIALOGUE 留一来源重拟合

- 预登记 88022ca1;四次重拟合(去掉 GSE246613/GSE286827/GSE236581/GSE241934)都完成。
- 没有 MCP 达到稳定阈值;去掉 GSE286827 后全部程序改变,程序结构由它主导。
- MCP5|CD4T 下降在留出 GSE286827 时不复现;MCP2(应激样)在留出 GSE236581 时复现(CD4T p=0.005),单一来源。
- 详见 DIALOGUE 计划文档「结果:留一来源重拟合」。

## 2026-12-12 T/NK 细注释:方案写定并启动

- 用户要求:做 T/NK 细注释。
- 看结果前先写定方案:[T/NK 细注释方案](../../../docs/ICI_ATLAS_V2_TNK_FINE_ANNOTATION_PLAN_20261212.md),包括标签字典、判定规则和验收项。
- 新增脚本:
  - `40_tnk_assemble.py`:取 T/NK 子集,只在 T/NK 上重选 HVG;
  - `41_tnk_scvi.py`:子集 scVI,不用标签;
  - `42_tnk_cluster_review.py`:聚类、复核表、规则建议、稳定性 ARI;
  - `run_v4_tnk.sh`:串联以上步骤。
- `32_celltypist_reference.py` 新增两个选项:可接受 .pkl 路径(以基因 ID 为特征的模型自动改用 ID);`--keep-ids` 限定细胞。
- 小样本试跑通过(每个数据块 3,000 个细胞,scVI 2 个 epoch)。试跑中修了两处:R4 模型的特征是稳定基因 ID,不是基因名;主进程变量名覆盖了全局基因 ID。试跑显示大类 T/NK 中混有少量内皮、上皮、成纤维细胞的聚类,已由污染标记识别。
- 全量运行 2026-12-12 08:45(UTC+8)启动,结果待读回。

## 2026-12-12 新标签重跑(预登记)

- 用户决定用整合会话的新粗标签重跑。新过滤脚本 17_recall_nodes_consensus.py:严格模式下 97.3% 的节点调用不变,1,909 个旧 B 节点细胞改为浆细胞而移除。
- 运行器 run_relabel.sh:CoVarNet author_zero(选中 K + 强制 K=4/8)→ 配对/应答 → 与旧模块比较 → DIALOGUE 中心化拟合与检验 → 与旧 MCP 比较。

## 2026-12-12 T/NK 细注释 v1 完成

- 全量 40→41→42 跑完;新增 43(二级聚类)和 44(套用人工标签、出汇总表)。人工标签表在 `tnk_labels_v1/`:r3 共 48 个聚类,二级共 87 行。
- 结果:36 个标签,96.6% 的 T/NK 细胞有细标签。与 CellTypist-Low 和 R4 的一致度均约 0.70。详见运行记录第九节。
- 看结果后的改动(二级聚类、新增 CD8_Tcm/Tm 和 CD8_Tex_GZMK、污染/未定类别、置信度)已追加到方案文档,原方案未改。
- 未做:r2 与 r3 标签重叠的比较;scVI 未收敛,未重训。
- 建议 commit:`T2: T/NK fine annotation v1 - 36 labels, manual cluster calls with recorded deviations`
