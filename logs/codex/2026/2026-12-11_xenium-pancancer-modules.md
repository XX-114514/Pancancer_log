# 2026-12-11 泛癌 Xenium 空间模块

- 执行者：Claude Code，WEHI。
- 用户要求：找到之前的泛癌空间模块计划并处理现有 Xenium 数据；随后要求把图、绘图代码和结果上传 GitHub，并继续推进。
- 开始前：T3 层 B 只有三阴乳腺癌试点；WEHI 上 Xenium 5K 已有 16 个来源。
- 做法与结果：见[运行记录](../../../runs/20261211_xenium_pancancer_modules_v1.md)。方案先于新队列的预测标签和邻域结果写定。
- 失败与修正：见[偏离](../../../inventories/analysis/2026-12-11/xenium_pancancer_modules_v1/DEVIATIONS.md)。05_checks.py 首次运行因取值顺序错误中断，修正后重跑。
- 未验证：HCC、膀胱、黑色素瘤、SCLC 的单位是否对应不同患者；肺癌中性粒区域是否伪影。
- 下一步：恶性程序与淋巴、血管模块的邻近关系。
