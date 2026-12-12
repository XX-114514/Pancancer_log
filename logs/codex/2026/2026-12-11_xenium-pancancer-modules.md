# 2026-12-11 泛癌 Xenium 空间模块

- 执行者：Claude Code，WEHI。
- 用户要求：找到之前的泛癌空间模块计划并处理现有 Xenium 数据；随后要求把图、绘图代码和结果上传 GitHub，并继续推进。
- 开始前：T3 层 B 只有三阴乳腺癌试点；WEHI 上 Xenium 5K 已有 16 个来源。
- 做法与结果：见[运行记录](../../../runs/20261211_xenium_pancancer_modules_v1.md)。方案先于新队列的预测标签和邻域结果写定。
- 失败与修正：见[偏离](../../../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/DEVIATIONS.md)。05_checks.py 首次运行因取值顺序错误中断，修正后重跑。
- 未验证：HCC、膀胱、黑色素瘤、SCLC 的单位是否对应不同患者；肺癌中性粒区域是否伪影。
- 下一步：恶性程序与淋巴、血管模块的邻近关系。

## 追加：恶性程序 × 空间模块

- 做法与结果：见[运行记录](../../../runs/20261211_xenium_malignant_programs_x_modules_v1.md)。方案先于程序的空间结果写定。
- 失败：评分首次在登录节点运行被终止，经 Slurm 重跑。见[偏离](../../../inventories/analysis/2026-12-11/xenium_malignant_programs_x_modules_v1/DEVIATIONS.md)。
- 仓库脚本只替换了绝对路径，并省去一个仅打印结果的脚本；Gavish 2023 程序基因表未随附。
- 下一步：在独立队列检验淋巴–缺氧关系；为干扰素/MHC-II 另设能处理外溢的检验。

## 追加：方案核对与 v2

- 用户要求：说明预期、依据和合理性，核对并更正计划，写明参数来源，重视临床价值。
- 做法：PubMed 核对文献；核对 GEO 记录；检查组织块是否跨患者；按组织块重算；写[方案 v2](../../../methods/xenium-malignant-programs-x-modules-plan-v2-20261211.md)。
- 没有计算任何程序与疗效的关系，只数了可评患者数。
- 未做：v2 的任何分析；NeoTRIP 完整数据未下载，治疗臂编码未核对。

## 追加（2026-12-12）：冻结 v2、下载数据

- 用户要求：同意 v2，下载完整数据。
- NeoTRIP 完整数据（Zenodo 7990870）为受限访问，需用户本人申请，未下载。
- 下载 QUICHE 公开记录（Zenodo 14290163，CC BY 4.0）中的 Spain、Stanford 两个 h5ad，MD5 校验通过；本地 NeoTRIP 对象与该记录一致。
- 补充第七节后冻结方案 v2；只查看了新数据的字段名，没有看任何指标或结局分布。
- 失败：第一次查字段时脚本放在数据目录里，且名字与 Python 标准库模块重名，导入出错；改名并移到运行目录后重跑。
