# 2026-12-12 | CXCL8–CXCR2、VEGFA–KDR 与 PGF–FLT1

探索性分析。服务器目录 Project_v5/runs/20261212_CXCL8_endothelial_audit_v1。设置 ATLAS 为存放 zarr/ 和 R4 目录的私有输入根目录，在运行目录的 scanpy 环境依次运行 python -B extract.py、python -B verify.py、python -B specificity.py、python -B xenium.py。使用全新目录，extract 会复用已有缓存。上游需 12/09 恶性得分细胞表、TNBC 标签及 GSE348499 5K 原始对象。PRIVATE 不发布。

## 口径

- integration_v2 4,720,931 细胞。按 cell_id 对齐 R4 class8/name，恶性清单优先，未映射保留 unknown。detection 的 class、node 和各筛选行有重叠。fraction 是该基因校正计数占全图谱比例，受取材和捕获影响。iCAF 由原注释定义，另在 DCN/COL1A1/PDGFRA 至少一个阳性且无髓系标记的基质中，用 IL6/IL11/CXCL1 至少一个阳性定义炎症代理，避免直接使用 CXCL8 分组。
- 校正计数 ≥1 或 ≥2。EC_clean 要求 PECAM1/VWF/CLDN5/CDH5/EMCN/ESAM 至少两个，排除 PTPRC/LST1/TYROBP/FCER1G/S100A8/A9/FCGR3B/CSF3R/CD14 任一阳性，strict 另要求 decontX 污染估计 ≤10%。ambient_proxy 为细胞原始文库量 × 同单位所有细胞该基因原始占比 × decontX 污染估计之和。无空液滴实测，不将该近似值作为显著性检验或真实转录判据。
- 内皮每单位 ≥20，发送群 ≥10，每来源 ≥5 单位。来源内中心化 log1p CPM，受体和三个预选转录读出（萌芽、早期 MAPK、炎症黏附，基因见 verify.py）。1999 次来源内置换，跨表 BH；不处理患者重复。PGF 取 clean 内皮，存在同谱系组成混杂。转录读出不特异，也不测磷酸化。受体稀少时相关系数不具机制解释力。
- TNBC 44 人全板。clean 要求 PECAM1/CDH5/CLDN5 中至少两个且可测免疫排除标记全阴性。每人同内皮亚型、深度比约 1.5 内、距离 ≤200 µm 一对一贪心匹配受体阳性与阴性中心，至少10对。排除中心本身，50/100 µm 内相应发送谱系配体占总转录本比例，患者内汇总、双侧 Wilcoxon、四项 BH。检测率受面板和分割影响。CXCL8 缺测。PGF 配体限内皮，VEGFA 限恶性。

## 结果与边界

R4 炎性 CAF 16,081 个中 7,961 个校正 CXCL8 ≥1，约占全图谱 CXCL8 校正量的 6.94%；髓系约55%。按来源，至少50个 iCAF 且 CXCL8 总量≥20 的36个来源中无一过半。独立炎症代理基质 CXCL8 为 4916 CPM，其他合格基质463 CPM。严格内皮 89,906 个中 CXCR2 原始阳性53，校正后非零53、≥0.5 为51、≥1 为6、≥2 为1。decontX 有小数，阈值变化不能解释为污染细胞数。严格内皮原始59计数、环境代理17.3，残余可含真实低表达、误分割、混合细胞或背景。Xenium clean 7/10,772 且全为单分子。未证实可重复、足够强的内皮表达。

先看 verified_pathways，再看新增恶性、基质 PGF 的 expanded_pathways（python -B expanded.py，同表40项统一校正）。严格内皮下恶性 VEGFA 与 KDR r=0.145、萌芽 r=0.282，均 q<0.05；内皮 PGF 与萌芽 r=0.403，但与 FLT1 r=0.0015。恶性/基质 PGF 与 FLT1 r=0.110/0.165。CXCL8 仅50单位7来源，未通过校正。优先 VEGFA–KDR 作功能对照，PGF–FLT1 分发送来源跟进。缺乏直接受体活化证据。运行 python -B thresholds.py 看小数阈值，python -B spatial_senders.py 看扩展空间比较（同表8项校正，基质为 Str_，含周细胞等）。
