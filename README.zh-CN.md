<a name="top"></a>
<a name="progress"></a>

# Atlas31｜泛癌髓系、血管与炎症特征

[English](README.md) · [英文研究稿](MANUSCRIPT.md) · [中文核查与验证计划](VALIDATION.zh-CN.md) · [注释发布](releases/atlas31_L4_v1.4/README.md)

## 研究进展 · 2026 年 12 月 27 日

**哪些微环境特征与患者预后相关，哪些能在组织中定位？** 我们从 Atlas31 L4 v1.4 的 237 万个细胞出发，对照 653 万个 Xenium 细胞、TCGA 和免疫治疗队列。三类发现来自对全部 13 个簇级模块的事后探索，患者可同时具有多种特征。

| 研究问题 | 目前证据 |
|---|---|
| 哪些特征与较差预后相关？ | 髓系–基质 CM08 和内皮–髓系 CM04 与恶性细胞缺氧、部分上皮间质转化程序正相关。TCGA 总生存分析纳入 8,518 人，每升高一个标准差的 HR 分别为 **1.169 和 1.105**。两项评分在 OS、PFI、DSS 的癌种分层分析中均达到置换 q = 0.013。 |
| 哪些特征能在组织中定位？ | 血管 CM06、CM07 与部分周血管或内皮邻域组成相似。四个免疫检查点抑制剂（ICI）队列中，应答者 CM06 评分较低（g = −0.307，模型 q = 0.082）。13 项应答比较均未通过 5% FDR。 |
| 炎症程序如何随治疗变化？ | 5 个来源、71 人中，肿瘤 CD8 扩增克隆所占细胞比例的变化与 CXCL9 髓系程序的变化相关（**ρ = 0.474，置换 q = 0.0105**）。另三个 ICI 总生存队列中，CM03 的合并 HR 为 0.835，估计受尿路上皮癌队列影响较大。 |

![13 个模块与恶性程序、TCGA 预后及 ICI 结局的比较](assets/publication/atlas31_abc/overview.png)

星号标示置换多重校正 q < 0.05。右图显示描述性模型估计，HR 以减 1 后的数值展示。各面板色标范围不同。

**证据边界**　CM03、CM06、CM07 受技术覆盖度影响，CM04、CM08 对随机种子敏感。五者都未通过[早期全部质量检查](runs/20261223_atlas31_v14_cluster13.md)。44 例 TNBC 是[新辅助化疗队列](https://doi.org/10.1038/s41586-026-10469-9)。现有结果不足以确定 ICI 耐药机制或选择用药。

[克隆与治疗变化](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) · [空间邻域](runs/20261227_rerun_trackB_xenium_cn_v1.md) · [临床投影](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) · [逐队列剔除](assets/publication/atlas31_abc/influence.png) · [复算代码](scripts/audit_atlas31_abc.py)

## 前期工作

[干扰素专题稿](IFN_20261227.md) · [早期进展及图表](docs/homepage/PROGRESS_20261227.md) · [数据目录](docs/homepage/DATA_AND_FIGURES_20261227.md) · [运行记录](STATUS.md)

### 旧稿存档

[12 月 14 日双尺度论文](PREPRINT_20261214.zh-CN.md) 单独保留血管距离与恶性细胞缺氧研究。旧图谱的 4,720,931 个细胞与 ICI 图谱的 4,757,021 个细胞分别报告，不能加总。

<a name="abstract"></a>

[abstract](PREPRINT_20261214.zh-CN.md#abstract) · <a name="fig1"></a>[fig1](PREPRINT_20261214.zh-CN.md#fig1) · <a name="fig2"></a>[fig2](PREPRINT_20261214.zh-CN.md#fig2) · <a name="fig3"></a>[fig3](PREPRINT_20261214.zh-CN.md#fig3) · <a name="fig4"></a>[fig4](PREPRINT_20261214.zh-CN.md#fig4) · <a name="fig5"></a>[fig5](PREPRINT_20261214.zh-CN.md#fig5) · <a name="fig6"></a>[fig6](PREPRINT_20261214.zh-CN.md#fig6) · <a name="discussion"></a>[discussion](PREPRINT_20261214.zh-CN.md#discussion) · <a name="conclusion"></a>[conclusion](PREPRINT_20261214.zh-CN.md#conclusion) · <a name="methods"></a>[methods](PREPRINT_20261214.zh-CN.md#methods) · <a name="extended"></a>[extended](PREPRINT_20261214.zh-CN.md#extended) · <a name="references"></a>[references](PREPRINT_20261214.zh-CN.md#references) · <a name="supplement"></a>[supplement](PREPRINT_20261214.zh-CN.md#supplement) · <a name="data"></a>[data](PREPRINT_20261214.zh-CN.md#data)
