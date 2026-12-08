# 2026-12-08 血管新生内皮的通讯检验：第 1 步

用户要求：推进通讯分析，按预设假说（A 缺少招募、B 主动抑制、C 上游信号）检验；先做单细胞层面的 A 对 B。

## 做了什么

- 核对三组基因的覆盖：两个 Xenium 面板缺 CCL21、ITGB1，肾癌和乳腺 5,001 版缺 FLT1；单细胞伪批量全有。
- 写冻结计划 `methods/vascular-niche-communication-test-plan-v1-20261208.md` 并先行提交（`870f58b`），之后才运行。
- 新脚本 `comm_endo_test.py`：亚型间配对对比（T1）和亚型内相关（T2），置换 p 加匹配基因集 p。

## 对计划的偏离

- CCL19、FASLG 因检出率低于 20% 没有进入集合。这条过滤规则沿用旧脚本，计划里没有明写；在看结果前由脚本自动执行。
- 计划之外多算了一个对比（静脉减毛细血管），只作描述。

## 失败与修正

- 第一次运行因 pandas 的 `any(1)` 写法报错，改为 `any(axis=1)` 后重跑；报错发生在任何统计量算出之前。

## 结果

见运行记录。A_all tip 减静脉 −0.53，两种 p 都过，全部来自黏附分子；B_all 0.00；阳性对照通过。

## 未验证

- 没有做 T 细胞侧受体，也没有做配体 × 受体乘积。
- 没有在全部 R4 单元（非肿瘤单元）上重复。
- 空间部分未开始。

## 建议的 commit message

records: communication step 1 - angiogenic endothelium lacks venous adhesion molecules, no evidence for endothelial inhibitory ligands (2026-12-08)
