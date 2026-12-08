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

## 补充：第 2 步空间检验（同日）

用户要求：做空间检验。

- 计划另存 v2 并先行提交（`76e41ef`，13:43），13:47 开始运行。判定读数按第 1 步结果定为内皮黏附分子和 T 细胞耗竭集合。
- 新脚本 `sp_comm.py`：对每张切片重读表达矩阵，按已有分型取内皮和 T 细胞；置换沿用方块 × 深度半分；另加面板内表达匹配的随机基因集。
- 对计划的偏离：乳腺的 ACKR1 因不在两版面板的共有基因里没有算（计划写的是“另报”）；NKG7 不在面板。脚本里随机基因集的基因池要求该基因在纳入切片里合计 ≥ 200 个转录本，计划未写明。
- 结果：EC_adhesion 肾癌 0.67（0 / 9，两种 p 都过），乳腺 0.81（5 / 14，两种 p 都过）；T_exhaustion 肾癌 0.98、乳腺 1.00，都不显著。
- 未验证：没有逐切片检查转录本串扰；没有用作者注释的乳腺细胞类型重跑；S2 只用了 50 µm 一个半径。

建议的 commit message：records: communication step 2 - ESM1+ endothelium carries fewer adhesion transcripts in RCC and TNBC Xenium, nearby T cells are not more exhausted (2026-12-08)

## 补充：第 3 步静脉距离检验，肺癌 MERFISH（同日）

- 做了什么：先核对 SCP2510 的面板、作者标签和内皮内若干基因的检出率（只看边缘分布），写计划 `methods/vascular-niche-venous-distance-test-plan-v1-20261208.md` 并提交（`0c8f663`），之后运行 `vein_dist.py`。
- 结果：前提不成立，ESM1⁺ 内皮旁 T 细胞倍数 1.00（3 人，2 高 1 低，置换 p=0.90），所以“扣除静脉距离后是否消失”没有可检验的对象。黏附集合在全部内皮内 0.81，限定到非静脉内皮后 0.97。详见运行记录第 3 步。
- 失败与偏离：1 名患者 ESM1⁺ 内皮只有 25 个，未纳入；T3 用了预设的 400 µm 备选方块；队列汇总按置换方案分组，使一个敏感性对比被拆行。
- 未验证：没有逐切片看图核对作者标签；没有处理转录本串扰；ACKR1 检出率 0.7% 下的静脉定义没有外部验证。
