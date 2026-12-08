# 2026-12-08 integration_v2 纳入恶性细胞的 CoVarNet 与血管生态位检验

[运行记录](../../../runs/20261207_integration_v2_tumor_covarnet_v1.md) · [结果表与图](../../../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/) · [脚本](../../../scripts/integration_v2_tumor_covarnet_v1/) · [空间检验计划](../../../methods/vascular-niche-spatial-test-plan-v1-20261208.md)

本日志覆盖 2026-12-07 至 12-08 的同一任务。时间为服务器时钟（UTC+8）；未独立核对与 UTC 的偏差，UTC 记为 unknown。

## 用户要求（按先后）

1. 以 `integration_v2.zarr` 和 `tme_v1` 为主数据，查是否做过 CoVarNet 发现和下游分析、结果如何。
2. 在 `integration_v2` 上纳入肿瘤细胞做 CoVarNet。
3. 换已发表的基因表重跑（用户选定 Gavish 2023，并同意从作者仓库下载）。
4. 血管模块是否只是固有血管组织而非免疫模块。
5. 假设该生态位抑制免疫浸润并做检验，同时检验带免疫特征的模块。
6. 做内皮表达检验。
7. 检验内皮 MHC-II 扣除 T 细胞丰度后是否仍在。
8. 把分析和图表传到 GitHub，并基于现有空间转录组数据设计进一步实验。

## 开始前的状态

- R4/K15（2026-11-15）只用非恶性细胞：1,196 单元 × 44 节点，15 个模块。
- 没有纳入恶性细胞状态的 CoVarNet 运行。
- 12 月 8 日另一任务已完成空间数据目录和 9 组对象的组装。

## 执行过的步骤

1. 只读查看 R4/K15、CM 验证、下游工作计划等既有产物。
2. 第一版：手写 9 个恶性程序 → 状态频率 → CoVarNet（K=16）。后被第 3 步取代。
3. 第二版：下载 Gavish 2023 `MP_list.RDS.gz`，转成长表，取 24 个非谱系特异 MP；打分、建频率表、K=2–20 选秩、导出、汇总。
4. 稳健性：留一来源、留一癌种、恶性细胞下限 100 / 200 / 500；3 组种子重拟合。
5. 血管模块：读模块权重、节点相关、按癌种的模块活性。
6. 浸润检验：`niche_infiltration.py`（来源内置换 5,000 次；480 个对照三元组）。
7. 内皮伪 bulk：`endo_pseudobulk.py`（119,770 个内皮细胞，全部匹配上 `tme_v1`）。
8. 基因集检验：`endo_expression_test.py`（置换 5,000 次；匹配基因集 2,000 组）。
9. MHC-II 偏相关：`endo_mhc2_partial.py`。
10. 作图：`make_figures.py`（7 张，只读汇总表）。
11. 读取 26 个空间对象的基因名，核对关键基因是否在各面板内；写空间检验计划。

## 关键发现

见运行记录。一句话：恶性状态自成增殖模块；血管模块是血管新生状态模块，与淋巴细胞少并存；内皮黏附分子下降是组成效应；内皮 MHC-II 在亚群内部下调且不被 T 丰度和干扰素应答解释。

面板核对的事实：Xenium 5K（肾癌、黑色素瘤）有 ESM1、RGS5、FOLR2、SELE、SELP，没有 ACKR1、VWF 和除 CIITA 外的 MHC-II 基因；肺癌 MERFISH 479 基因同时有三个生态位标记、ACKR1、HLA-DRA / DRB1 / CD74；三套 CosMx 都没有 ESM1 和 FOLR2；结直肠 Visium HD 没有 HLA-DRA / DRB1。

## 失败尝试与修正

- `summarize.py` 读单元表时索引名丢失报 KeyError，改为按第一列作索引。
- Gavish 文件：站点直链 404，GitHub API 限流；改为从仓库页面找到路径后取原始文件。RDS 里恶性程序的元素名是 `Cancer`。
- 浸润检验第一次结果里，不过滤父类细胞数时“T /（T + 内皮 + 基质）”偏强（−0.35）。原因是内皮或基质缺失的单元评分被记为 0 而该比值接近 1。主结果改用三个父类都 ≥ 20 个细胞的单元（−0.22，p=0.035），两套都保留在结果表里（`unit_filter` 列）。
- 作图脚本第一版成对相关图没有先按 BH<0.05 过滤，留一来源范围的列名也没对上；已改。
- 从服务器取图时把目录列表混进了压缩流，重取一次。

## 验证

- 内皮细胞标签与 `tme_v1` 的细胞键 119,770 / 119,770 匹配。
- 阳性对照：血管新生基因集（不含 ESM1）与评分的相关在全部血管内皮为 0.71，除静脉内皮外各亚群内为正。
- 第一版（手写程序）靠前的成对相关在第二版重现：缺氧 / 增殖–ESM1 内皮、IFN/MHC-II–Tfh 与 Tex、缺氧–炎性 CAF。
- 全部 1,196 个 R4 单元上重复浸润检验，方向一致、略弱。
- 图由本会话逐张看过 4 张（图 2、3、5、6）；图 1、4、7 只确认生成，未逐张目检。

## 未验证

- 没有空间验证、外部队列、遮蔽重拟合、节点置换。
- 三阴乳腺癌 Xenium Prime 5K 的面板没有核对。
- 蛋白层数据集（IMC / CODEX）是否含黏附分子抗体没有核对。
- 打分方法不是 Gavish 原文方法；24 个 MP 的取舍是本次运行自己定的，没有做其他取舍的敏感性分析。

## 修改的文件

- `runs/20261207_integration_v2_tumor_covarnet_v1.md`
- `logs/codex/2026/2026-12-08_integration-v2-tumor-covarnet.md`（本日志）
- `methods/vascular-niche-spatial-test-plan-v1-20261208.md`
- `inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/`：`README.md`、`tables/`、`figures/`
- `scripts/integration_v2_tumor_covarnet_v1/`：14 个脚本（路径由命令行参数传入）

没有改动 `STATUS.md`、`ROADMAP.md`、`TODO.md`：这次是探索性运行，是否进入路线图由用户决定。

## 建议的下一步

按空间检验计划执行第 1–2 步：肾癌 Xenium 上的分型关口和 H1、H2。

## 建议的 commit message

`records: tumour-inclusive CoVarNet on integration_v2 (Gavish MPs), vascular-niche tests, figures and spatial test plan (2026-12-08)`
