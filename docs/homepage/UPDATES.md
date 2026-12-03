# PanCancer 进展日志

从首页 [README](../../README.zh-CN.md) 移出的逐条进展记录，原文未改动，仅按研究主线分组、组内按日期由新到旧排列。实时状态以 [STATUS.md](../../STATUS.md) 为准。

## 目录

- WEHI R4：黑色素瘤CM空间与跨平台验证（2026-11-19 至 11-20）
- ccRCC 空间分析（2026-11-08 至 11-10）
- V4 CM 验证与乳腺癌血管相关免疫组成主线（2026-11-06 至 11-09）
- V7 注释修正与面板扩展（2026-11-05 至 11-06）
- 研究总览与服务器审计（2026-11-05）

---

## WEHI R4：黑色素瘤CM空间与跨平台验证（2026-11-19 至 11-20）

### 2026-11-20 · 作者图像几何检查

[全部切片与失败记录](../../inventories/analysis/2026-11-20/WEHI_R4_histology_geometry/README.md)：6片相对网格可拟合、2片未通过固定门槛；尚未建立有效条码/H&E配准，未作血管病理定位声明。三种纯图像检测与独立几何重放均记录。

### 2026-11-20 · 直接标记测量补充

[原始RNA网格图、计数及独立复核](../../inventories/analysis/2026-11-20/WEHI_R4_direct_markers/README.md)：ESM1在部分切片仅1–2个阳性spot，另1片缺少该基因行；23个可用标记行、22个可用成对比较全部重放通过。原始标记检出与去卷积状态分开，不据此声称细胞接触。

### 2026-11-20 · 跨平台证据整合 v2

[完整综合与逐目标登记](../../inventories/analysis/2026-11-20/WEHI_R4_integrated_evidence_v2/README.md)：纳入24组空间敏感性和15模块审计。68个来源×癌种组合的核心身份边际筛查仅肝癌/肾癌满足门槛；正式患者核心差异LR目前仅肾癌合格。空间共现、差异通讯和临床预测分开解释，目标继续。

### 2026-11-20 · WEHI R4 全24组空间敏感性完成

[完整结果与审计](../../inventories/analysis/2026-11-20/WEHI_R4_melanoma_all24/README.md)：24/24模型、1440作者分数、7104边指标及15168差值复核通过。CM12血管核心组成校正相关方向保留，但父类内比例、FOLR2相关边及切片异质性限制仍在；尚未证明三方hub或稳定临床预测。此前18/24为历史快照。

### 2026-11-19 · 归档后补充：high/low审计15/15通过

[补充回执](../../inventories/analysis/2026-11-19/WEHI_R4_CM_validation_updates/README.md)：05:44:54 UTC全部15模块审计与联合校正输入SHA核对通过。主归档已推送并独立核验，原05:25 UTC快照保持不变；空间模型仍18/24，总体目标继续。

### 2026-11-19 · WEHI R4 K15 完整任务归档

[完整总结、代码、统计表及审计清单](../../inventories/analysis/2026-11-19/WEHI_R4_CM_validation/README.md)。2026-11-18扩展目标仍进行中：通讯和临床/成像已完成当前分析；high/low审计14/15、空间模型18/24，完整N敏感性待完成。CM12有部分空间核心轴支持，尚未建立完整hub、CM特异患者差异通讯或稳定ICI预测指标。历史CM编号与本版不可互换。

---

## ccRCC 空间分析（2026-11-08 至 11-10）

### 2026-11-10 · ccRCC现身份空间定位

[区域贡献、三张空间图与后续优先级](../../inventories/analysis/2026-11-10/ccrcc_localization_v1/README.md)。身份复查后置，EC—NK及五条表达候选在固定分区删一块后方向保留；优先Mural→B/T CXCL12–CXCR4外部复现，未升级为机制证明。

### 2026-11-09 · ccRCC按现有身份推进

[CM邻域与空间通讯结果](../../inventories/analysis/2026-11-09/ccrcc_followup_v1/README.md)。身份问题仅登记后置；原身份12组成/108 LR已审核，空间CellChat四参数完成并审核；有限MC联合校正未通过，候选与确认分开。

### 2026-11-09 · 历史启动记录（已由上方现身份主线接续）

[独立身份、蛋白与局部血管邻域](../../inventories/analysis/2026-11-09/ccrcc_followup_v1/README.md)。旧EC门槛含ACKR1，新分析改用独立EC marker；服务器新输入恢复及有限复算部署，实际新结果待。

### 2026-11-08 · ccRCC空间检查点

[肾透明细胞癌面板与空间试分析](../../methods/V4-ccRCC-spatial-pilot-20261108.md)：新数据最小下载及本地空间试分析完成；服务器保存待接收。

---

## V4 CM 验证与乳腺癌血管相关免疫组成主线（2026-11-06 至 11-09）

### 2026-11-09 · CM完整验证更新

[任务、全量结果和后续分析](../../inventories/analysis/2026-11-09/v4_CM_validation_review_v1/README.md)。53/53 Visium、53/53 niche、25/25通讯组、13/13成像数组审核完成；六例乳腺输入/计算齐备。ACKR1邻域组成有支持，精确三方特异、通讯机制和临床增量尚未成立。

### 2026-11-08 · 失败原生下载恢复

[持久缓存与实际进度](../../inventories/analysis/2026-11-08/v4_download_recovery_v1/README.md)。18映射/首矩阵复用，其余5份HTTP截断失败已重下；256KiB磁盘缓存、有限重试及CRC/SHA后才ready，两端故障测试通过。下载仍运行。

### 2026-11-08 · Xenium坐标修复

[六源全量核对与服务器重放](../../inventories/analysis/2026-11-08/v4_coordinate_fix_v1/README.md)。作者um字段实际为像素，单位合同已修正，326万原生坐标通过；旧六例断言失败无结果，新服务器阶段等核验输入。

### 2026-11-08 · 血管空间验证的对照已落实

[方法、技术检查点与全66比较](../../inventories/analysis/2026-11-08/v4_vascular_controls_v1/README.md)。状态不作前置；目标/对照EC邻域、共同/单方区域LR及患者级统计已通过合成验证，18作者映射接受。原生矩阵仍待完整接受，尚无新增空间生物学结果；精确CM投射与大类扩展分开。

### 2026-11-07 · 关键组成空间推进

[CM03大类关系结果](../../inventories/analysis/2026-11-07/v4_breast_vascular_v1/keymodule_v1/README.md)。14/53张Visium审核通过并新增大类边计算；来源差异明显，不称普遍复现。缺IGHD/XCL1不阻断组成分析；新18份Xenium映射接受、原生矩阵截断后有限恢复中。

### 2026-11-07 · 研究主线收束为乳腺癌血管相关免疫组成

[空间资源、算法审核与I-SPY2完整结果](../../inventories/analysis/2026-11-07/v4_breast_vascular_v1/README.md)。状态分析不作前置。新Xenium适合血管/募集轴但缺IGHD/XCL1；I-SPY2 69联合治疗+179对照已核，独立审核18模型、两完整家族均0 BH，原CM03程序缺测保留NA。空间原生获取/身份审核仍待。

### 2026-11-07 · 当前V4的TCGA/ICI与免疫结果已独立审核，成像通讯继续

[完整结果、三图及状态](../../inventories/analysis/2026-11-07/v4_spatialCellChat_bulk_v1/README.md)。395临床模型、1325免疫检验完成；六ICI完整家族无BH显著，CM03仅见LGG OS探索线索，不能称泛癌/ICI标志物。13成像机会接续，5个Xenium均缺IGHD/XCL1，不作精确亚型复现；原注释/CM不改。

### 2026-11-07 · 当前V4通讯已有全局/响应结果，完整环境比较继续

[完整结果、两张图及运行预计](../../inventories/analysis/2026-11-07/v4_communication_author_v1/README.md)。正式全局CPDB1,000置换、21个CM—免疫身份响应及CellChat替代算法已完成并独立核验；CM03在作者式响应分支未获q<0.05支持，方向/实测背景分支单列，不混为原文阳性。空间6/53完整通过、niche53/53通过；25组比较3组High已审核，正在CM04 High，通讯剩余规划18–30小时，尚无完整通讯/空间机制结论。

### 2026-11-07 · V4空间实测进度与原文通讯已启动

[状态、预计与完整计划](../../inventories/analysis/2026-11-07/v4_communication_author_v1/README.md)。53张CellCharter逐张审核全通过；空间去卷积4/53完整模型/原文打分/独立审核通过、另2张运行，实测80–87分钟/张，两并行剩余规划35–50小时。当前V4通讯CPU流程已从同560,871细胞启动准备：全局CPDB→25CMT比较、CellChat及细胞因子响应；还没有完整通讯或空间支持结论。

### 2026-11-07 · 当前V4全部CM的Visium检验生产中（尚无最终结论）

[输入、运行状态、留出诊断与方法](../../inventories/analysis/2026-11-07/v4_Visium_author_validation_v1/README.md)。3来源53张合格人类切片；同50标签参考已完成250轮回归/1,000后验并独立核验，前两张切片正在GPU拟合。全部14CM将完整比较原文共定位/60近邻有向Moran，并接独立表达—空间CellCharter niche。XCL1 NK留出重放F1约0.64–0.67，仍有近邻身份混淆；不能把运行中或同标签诊断称空间验证成功。

### 2026-11-07 · 全部V4 CM比较与选择

[14模块完整取舍、来源/分母及重拟合证据](../../inventories/analysis/2026-11-07/v4_CM_selection_v1/README.md)。新增540次受控nsNMF、252因子对应独立核验；优先验证CM03（IGHD B—PECAM1内皮—XCL1 NK），CM06备选。CM09的SPP1因子换种子不稳，CM11受组织/单节点分母影响；当前没有模块完成独立空间与机制验证。

### 2026-11-06 · 当前V4注释的CoVarNet原文CM发现

[全部14因子、完整成员与15张图](../../inventories/analysis/2026-11-06/v7_selective_CoVarNet_author_v1/README.md)。13来源、164样本、560,871非上皮细胞、45节点；K2–20各30次，原文CCC规则选K14，独立核验通过。11个非空网络中10个含跨父类边；3个因子有近零W成员，部分成员重复，不能称14个独立有效生态系统。来源范围敏感性选K19，稳健性与空间验证待推进。

---

## V7 注释修正与面板扩展（2026-11-05 至 11-06）

### 2026-11-06 · V7保留既有亚型的注释修正

[全部50个标签及恢复审计](../../inventories/analysis/2026-11-06/v7_selective_subtype_restore_v4/README.md)。2,843,051细胞沿用原亚型/分类名，只有1,218,888个未完成细分或已有父类纠错记录用大类＋marker；共4,061,939细胞。上一版20名称保留为大类诊断，不再作为完整注释展示。

### 2026-11-06 · V7 B-unresolved与完整当前注释

[16群与6张marker图](../../inventories/analysis/2026-11-06/v7_B_unresolved_review_v1/README.md) · [全部106冻结／142当前标签值](../../inventories/analysis/2026-11-06/v7_B_unresolved_review_v1/CURRENT_ALL_ANNOTATIONS.md) · [Excel](../../inventories/analysis/2026-11-06/v7_B_unresolved_review_v1/V7_current_annotation_20261106.xlsx)。B的157,888目标独立审计通过，101,299大类工作／56,589身份复查；全V7 4,676,787行完整保留，423,375个目标本周期重建，其余明确继承。QC-v4为8,237排除／238暂存／4,668,312保留；导出完整不代表全V7细分终验。

### 2026-11-06 · V7其他unresolved实查

[红系、血小板、HSPC、ILC的59群完整工作表与16张marker图](../../inventories/analysis/2026-11-06/v7_other_unresolved_review_v1/README.md)。实际清理后70,778细胞重建，发现父类误标与共享程序；27,074大类工作记录、43,704身份待复查。QC-v3累计2,916排除／238暂存／4,673,633保留；冻结V7不改，最终细分未接受。

### 2026-11-05 · 组织上皮面板扩展

[完整32项基因与文献表](../../resources/annotation/v7_epithelial_extension_v1/ALL_PANELS.md) · [原始121条基因记录的逐项处置](../../resources/annotation/v7_epithelial_extension_v1/ORIGINAL_GENE_REVIEW.md) · [保留Lodi模块的185项TME兼容版](../../resources/annotation/v7_epithelial_extension_v1/TME_V2_COMPATIBILITY.md)。原文件实际26组，拆分后新增25、复用7；V7扩展对照版137模块。11项检查通过，全V7细胞重新注释尚未完成。

### 2026-11-05 · V7 panel修复

[完整112项基因表与162项旧规则迁移](../../resources/annotation/v7_panel_repair_v1/README.md) · [Excel](../../resources/annotation/v7_panel_repair_v1/V7_panel_repair_v1.xlsx) · [文献与算法说明](../../methods/V7-panel-repair-literature-workflow-20261105.md)。新版规则和验证已交付，全V7逐细胞重新注释仍待完成。

---

## 研究总览与服务器审计（2026-11-05）

### 2026-11-05 · 当前研究工作总览

[当前研究进展、正在推进的分析与下一阶段任务](../../docs/homepage/07_current_work.md)（2026-11-05）。按研究依赖阅读任务、数据/UMAP/CM/空间与临床图件、验证边界及下一步；下文保留历史0906研究叙事。

### 2026-11-05 · 服务器分析最新审计

[系统总览、版本/证据与交接](../../docs/reports/20261105_server_analysis_audit/README.md)。本首页展示历史0906版本；V7重算、扩展72来源TME、空间验证限制和NMF稳定性请以上述新报告为准。
