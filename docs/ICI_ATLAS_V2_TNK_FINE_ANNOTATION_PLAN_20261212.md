# ICI 图谱 v2:T/NK 细注释方案(2026-12-12,运行前写定)

状态:方案,写于看到任何 T/NK 子集聚类结果之前。运行后如需改动,另起一节写明改动和理由,不改本节。

## 输入

- 细胞:v3 大类共识里 `final_broad` 为 T 或 NK 的细胞,共 3,368,017 个(T 3,011,964,NK 356,053),包括全部三个范围:骨架、查询肿瘤、非肿瘤参考。依据见[运行记录第八节](../runs/20261209_ici_atlas_v2_freeze_candidate_v2.md)。
- 计数:面板 v2 缓存(16,788 个基因)。
- 已有逐细胞参考注释:CellTypist Immune_All_Low。

## 流程(参照 Zheng 2021 Science 泛癌 T 图谱、Chu 2023 Nat Med 泛癌 T 图谱)

1. **重选 HVG**(`40_tnk_assemble.py`):只用 T/NK 细胞,每个数据块最多抽 3 万个细胞,seurat_v3,batch = 来源,取 3,000 个。剔除以下基因:
   - 技术基因(线粒体、核糖体、TCR/BCR 的 V/D/J、血红蛋白、MALAT1);
   - 应激/热休克基因;
   - Tirosh 细胞周期基因;
   - 性染色体基因(XIST、DDX3Y、UTY、KDM5D、EIF1AY、USP9Y、ZFY)。

   约 110 个 T/NK 标志基因另外保留在矩阵里,只用于打分和人工复核,不进模型。
2. **子集 scVI**(`41_tnk_scvi.py`):在全部 T/NK 细胞上训练,不用任何标签。batch = 文库(<50 个细胞的文库按来源合并);n_latent 30,2 层,256 个隐藏单元,NB 分布;最多 30 个 epoch,带早停。
3. **聚类**(`42_tnk_cluster_review.py`):
   - 按 来源×范围 分层抽 50 万个细胞,k=15 近邻,Leiden 分辨率 1.0 / 2.0 / 3.0;其余细胞按 15 近邻投票归类。
   - 每个聚类输出:标志基因检出比例和均值、CellTypist-Low 组成、R4 节点组成、来源/范围/组织组成、作者细标签组成。
4. **参考迁移**:
   - CellTypist Immune_All_Low(已有);
   - 项目 R4 TME 参考的 CellTypist 模型(只读使用 CoVarNet 试点训练好的模型),在全部 T/NK 细胞上重新预测;
   - 两者都只做对照,不直接定标签。
5. **定标签**:以聚类为单位,按下表规则人工确定,每个聚类写明依据(检出比例)。规则冲突或证据不足的聚类标为"待定",不硬分。

## 标签字典与判定规则

检出比例指聚类内计数 >0 的细胞比例。"高/低"都是相对全部 T/NK 聚类的中位数而言;阈值在复核表里给出实际数值。

**CD4/CD8 判定**:看 CD8A/CD8B 与 CD4/CD40LG 的检出比例。CD4 转录本丢失常见,所以 CD4 侧也看 CD40LG。两侧都不高,且 TRDC 高的,判为 γδ T。

| 标签 | 必需特征 | 支持特征 | 排除 |
|---|---|---|---|
| CD8_Tn | CCR7、SELL、LEF1、TCF7 高 | IL7R | GZMK/GZMB/PDCD1 低 |
| CD8_Tem_GZMK | GZMK 高 | CCR7 低至中,CXCR4 | HAVCR2/ENTPD1 低 |
| CD8_Temra | GZMH、FGFBP2、CX3CR1 高 | KLRG1、GNLY | PDCD1/HAVCR2 低 |
| CD8_Trm | ZNF683 或 ITGAE、CXCR6 高 | | HAVCR2/ENTPD1/LAYN 低 |
| CD8_Tpex | PDCD1 中高 + TCF7 高 | GZMK、CXCR5、TOX | HAVCR2/ENTPD1 低 |
| CD8_Tex | HAVCR2、LAG3、PDCD1、ENTPD1 高 | LAYN、CXCL13、TOX、TIGIT、CTLA4 | TCF7 低 |
| CD8_ISG | ISG15、IFIT1、MX1、IFI6 高 | | |
| CD8_MAIT | SLC4A10、ZBTB16 高,KLRB1 高 | | |
| CD8_NK-like | KIR2DL1/KIR3DL1、KLRC2、TYROBP 高 | | |
| CD4_Tn | CCR7、SELL、LEF1、TCF7 高 | | ANXA1/GZMK 低 |
| CD4_Tcm/Tm | IL7R、ANXA1、GPR183 高 | CCR7 中 | FOXP3 低 |
| CD4_Th17 | RORC、IL23R、CCR6 高(或 IL17A) | KLRB1 | |
| CD4_Tfh | CXCR5、BCL6 高 | CXCL13、ICOS | IFNG/HAVCR2 低 |
| CD4_Tph/Th1-CXCL13 | CXCL13、PDCD1 高 | BHLHE40、IFNG、CXCR5 低 | FOXP3 低 |
| CD4_Treg | FOXP3、IL2RA 高 | 静息型 CCR7/SELL 高;激活型 TNFRSF9/TNFRSF18/LAYN/CTLA4 高(可分两类) | |
| CD4_CTL | GZMH、GNLY、CX3CR1 高 | | FOXP3 低 |
| CD4_ISG | 同 CD8_ISG,CD4 侧 | | |
| T_prolif | MKI67、TOP2A 高 | 按 CD4/CD8 再分 | |
| gdT | TRDC、TRGC1/TRGC2 高 | TRDV2/TRGV9(Vδ2)或 TRDV1 | CD8B 低 |
| NK_CD56bright | NCAM1、XCL1 高,FCGR3A 低 | SELL、GZMK、KLRC1 | CD3D 低 |
| NK_CD56dim | FCGR3A、FGFBP2 高 | CX3CR1、GZMB、PRF1 | CD3D 低 |
| ILC | KIT 或 IL1R1、IL7R 高 | | CD3D/NKG7 低 |
| 低质量/双细胞 | 非 T/NK 谱系标志基因检出 ≥0.3,或检出基因数中位数明显偏低 | | |

Tex 相关的边界:
- Tex 与 Tpex 由 TCF7 和 HAVCR2/ENTPD1 区分。
- CXCL13 在 CD8 Tex 和 CD4 Tph 中都高,先按 CD4/CD8 分。
- 本文件只定义细胞标签;以 Tex 为锚的下游检验另写预登记,不在此规定。

## 验收与报告

- 每个标签报告:细胞数;按来源和范围的分布;与 CellTypist-Low、R4 节点的一致比例;作者细标签组成。
- 稳定性:比较分辨率 2.0 与 3.0 下的标签,报告重叠程度。另用不同随机种子重做抽样和聚类,算 ARI。
- 只描述,不做显著性检验。

## 运行后改动(2026-12-12,看到聚类结果之后)

以下改动都是看了结果才做的,单独列出,上面的方案原文不改。

- **D0 二级聚类**:r3 有 9 个聚类 CD4/CD8 混在一起或信息量低。对这些聚类在同一潜空间上再聚类(`43_tnk_subcluster.py`,Leiden 分辨率 1.0),再按原规则逐个子聚类定标签。这仍然是以聚类为单位人工定,没有逐细胞判定。
- **D1 新增 CD8_Tcm/Tm**:CD8 侧 IL7R、SELL、ANXA1 高,GZMK 低。原字典只在 CD4 侧有这一类,CD8 侧缺。
- **D2 新增 CD8_Tex_GZMK**:GZMK 高,LAG3/PDCD1 中等,HAVCR2 中低,ENTPD1 和 TCF7 低。按原规则它不满足 Tex(要求 HAVCR2/ENTPD1 高),也不满足 Tem_GZMK(要求 HAVCR2/ENTPD1 低),又不是 Tpex(TCF7 低)。对应 Zheng 2021 的 GZMK⁺ 前耗竭 CD8。下游如果要以 Tex 为锚,需在预登记里写明 Tex 只算 `CD8_Tex`,还是算 `CD8_Tex` + `CD8_Tex_GZMK`。
- **D3 新增类别**:污染(非免疫、内皮、B/浆细胞双细胞、髓系双细胞);未定(低信息、热休克、混合、小聚类)。
- **D4 置信度列**:每个标签附 high/medium/low,依据写在标签表的 evidence 列。
- **未出现**:CD8_Tpex(TCF7⁺PD-1⁺)、CD8_MAIT 与 CD8_NK-like 作为独立聚类。MAIT 不再细分 CD8 侧,统一标为 MAIT。
