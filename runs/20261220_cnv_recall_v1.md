# 恶性判定 CNV 重判 v1（2026-12-20）

起因：[CNV 检验](20261220_cnv_audit_v1.md)显示 v1 的 uncertain 中有大量真恶性细胞，逐细胞 CNV 标记特异性差。用户决定重判。
服务器：`${PANCANCER_DATA4}/cnv_recall_20261220/`；逐细胞表 `malignancy_v2_cells_private.tsv.gz` 只在服务器。脚本：[scripts/cnv_recall_v1](../scripts/cnv_recall_v1/)。汇总表：[inventories/analysis/2026-12-20/cnv_recall_v1](../inventories/analysis/2026-12-20/cnv_recall_v1/)。
范围：integration v2 中所有含候选细胞的单位（1,196 个，候选细胞 2,080,872），v1 的 uncertain（367,692）与借参考单位都在其中。Tissue 区室未匹配 integration v2 的约 19 万细胞未做（需从 atlas31 原始数据读取）。第二种 CNV 方法未做。

## 方法（recall.py）
- 参考：本单位免疫/基质细胞（v1 谱系）；不足 100 个时依次借同一患者其他单位、同一来源（最多 600 个），记录 ref_source。25% 参考细胞留作对照。
- infercnvpy 0.6.1，窗口 100、步长 10，hg38 GENCODE v27；屏蔽 MHC、IGH/IGK/IGL、TRA/TRB/TRG 基因座。
- 每个染色体臂（38–39 个，近端着丝粒 p 臂除外）取窗口均值，阈值为对照细胞第 0.5/99.5 百分位。
- CNV 谱 PCA + Leiden（分辨率 1.0）得亚克隆。亚克隆特征 = 同一臂同方向改变在 ≥50% 细胞中出现的臂；参考细胞占比 ≥20% 或 <10 个细胞的簇不给特征。
- 细胞判定：所在亚克隆有特征且细胞自身带其中至少一半 → cnv_high；有特征或细胞改变臂数 ≥k → cnv_low；改变臂数 <k−1 且无特征 → cnv_negative；其余 indeterminate（k 由对照细胞第 99 百分位定，最小 2）。
- 合成新判定（summarize.py）：cnv_high → malignant（scATOMIC 预测为免疫类型的单列 review_cnv_high_immune）；cnv_negative 且 scATOMIC 判正常 → non_malignant；cnv_negative 但 scATOMIC 不判正常 → uncertain_low_cnv；cnv_low/indeterminate → uncertain。非候选细胞沿用 v1。

## 校准过程（16 个试点单位，同一批前后三版）
1. 初版要求细胞改变 ≥k 臂且簇多数阳性：ccRCC 四个单位一个改变亚克隆都没有（ccRCC 常只有 1–2 个臂级改变）。
2. 改为同臂同方向的亚克隆特征后，最常见的特征是单独的 6p−，作者免疫细胞 245 个判 cnv_high：MHC 高表达的免疫参考造成的假缺失。
3. 屏蔽免疫基因座后：作者恶性 94% cnv_high；作者免疫 2/624、正常实质 2/3,522、基质 0/869 判 cnv_high；cnv_high 中 84–86% 带本癌种标志改变（独立对照，见检验记录）。
这些修订是看过试点结果后做的。

## 全量结果（已观察事实）
- 1,196 单位：完成 1,189，不可评估 7。参考来源：本单位 1,082、同患者 33、同来源 81。对照细胞阳性率中位数 0.66%（90% 分位 1.5%）。
- 4,720,931 行：malignant 928,769；non_malignant 3,215,883；uncertain 304,933；uncertain_low_cnv 253,729；review_cnv_high_immune 17,513；not_evaluable 104。
- v1 uncertain 367,692 → malignant 103,984、non_malignant 110,447、uncertain 73,129、uncertain_low_cnv 69,701、review 10,372。
- v1 malignant 1,214,740 → 保持 818,513；uncertain 192,665；uncertain_low_cnv 184,028；non_malignant 15,708；review 3,781。
- v1 non_malignant 候选 → malignant 6,272、uncertain 39,139。
- 作者标签：作者恶性 73,186 中 malignant 54,915（75.0%，v1 78.1%），non_malignant 2,758（v1 1,142）；作者免疫 malignant 1,126（v1 4,153）；作者基质 48（v1 53）。
- 改变亚克隆特征臂数：1 个臂的亚克隆贡献 malignant 135,292，其余来自 ≥2 个臂。
- 低 CNV 癌种 uncertain_low_cnv 比例高：BLADDER 49%、PRAD 37%、UM 33%、PANET 32%、OCSC 29%、THPA 24%。

## 解释
- 新判定把 v1 uncertain 中约 10 万真恶性细胞找回，作者免疫细胞误判恶性减少到约四分之一。
- 代价是对 v1 恶性更保守：37.7 万 v1 恶性细胞降为 uncertain，主要来自低 CNV 肿瘤和亚克隆特征不清的细胞；作者恶性被判非恶性从 1,142 增到 2,758。
- 只有 1 个臂改变的亚克隆（13.5 万 malignant）证据最弱，单臂假象未能完全排除。
- 下游（TME 入组、CoVarNet）用哪一层需另定：建议 TME 只收 non_malignant，uncertain/uncertain_low_cnv/review 都排除。

## 未做
Tissue 未匹配细胞；第二种 CNV 方法（CopyKAT/SCEVAN）抽样验证；把 scATOMIC 免疫预测的候选细胞重新划回参考；对下游对象的回填。
