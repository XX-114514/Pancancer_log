# PGF 条件关联复核

服务器 Project_v5/runs/20261212_PGF_conditional_v1。在 scanpy 环境设置 ATLAS 同上轮，依次执行 python -B prepare.py、python -B model.py、python -B composition.py。依赖上轮 CXCL8 审计的同序私有缓存、12 月 7 日 T4 恶性状态与 integration_v2。bulk_PRIVATE.pkl 仅留服务器。

来源表按全图谱 decontX 校正量计算，含未映射，按原互斥 MP 分组。median_conditional_share 限该类出现且所在大类该基因总量 ≥20 的来源。lineages 门有重叠，严格内皮、髓系要求本系至少两个标记、异系零标记、污染估计 ≤10%，阳性阈值 ≥1。

模型用来源内中心化 log1p CPM。发送群与恶性各 ≥10，接收群 ≥20，每来源 ≥5 单位，至少四来源。控制发送群及恶性 VEGFA，恶性发送只控一次。萌芽取 ANGPT2、ESM1、DLL4、APLN 的平均转换表达。added_R2 为相对来源内总变异的增量。按来源聚类稳健标准误，用来源数减一作 t 自由度。主表单位层面 base 非 paired 共 27 项 BH。另按来源内患者合并、控制细胞数与每细胞深度、逐来源剔除重拟合。positive 为 ≥10 单位且变量有变异的来源中局部偏相关为正的数量。paired 在同时达标的单位比较两谱系 log 表达差值。composition 另控严格内皮中 tip 比例，髓系结局再控 FOLR2 巨噬比例，单独 BH，属事后探索。

## 解读

- 周细胞 RGS5、平滑肌 MYH11 分占全图谱 PGF 的 16.70%、7.44%，COL11A1 CAF 1.43%、CXCL8 CAF 0.68%。恶性内缺氧 11.53%、谷胱甘肽 6.11%、EMT I 5.49%。总量依赖丰度，未映射占全图谱 12.75%。不推断分泌量或状态因果。
- 泛癌单位内皮 PGF 对萌芽偏 r 0.415，q 0.000083，患者合并 0.407，留一来源 0.383–0.437。控制 tip 比例后 0.141，q 0.124。tip 注释与萌芽标记有重叠，调整可能同时消除真实生物变化。恶性、基质和各壁细胞对萌芽与内皮 FLT1 均未通过 BH。iCAF 仅 39 单位 6 来源。
- 内皮 PGF 对髓系 FLT1 偏 r 0.181，q 0.0095。匹配 411 单位后对内皮、髓系分别 −0.001、0.203，差值结局偏 r −0.187，名义 p 0.0014。组成分析要求内皮 ≥20，髓系结局调整 tip 和 FOLR2 比例后 r 0.167，q 0.086，未穷尽 VCAN 等亚型混杂。既往 [TNBC 邻域](../CXCL8_endothelial_audit_v1/expanded_neighborhood.tsv) 未支持富集。泛癌关联不能替代 TNBC 复现。
- 基因表 FLT1 和 FLT1P1 无异构体分辨率。[可溶转录本](https://pubmed.ncbi.nlm.nih.gov/17615362/)无法由总量反推。half 假设膜型占一半，decline/rise 让残差 PGF 每升一标准差膜型比例减/增 5 个百分点，截断至 25%–75%。基质 PGF 对内皮受体偏 r 依次 0.150、−0.033、0.332。纯假设压力测试，不能估算实际蛋白、游离配体或受体活化。
- 暂缓独立 PGF 阻断实验。优先在已有 TNBC 组织验证 tip 与髓系定位，区分膜型与可溶转录本，再决定是否升级。VEGFA–KDR 保留作对照。TSV 缺失字段统一写 NA。
导出后运行 python -B format_tables.py。
