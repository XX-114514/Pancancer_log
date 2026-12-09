# 2026-12-09 F9 的空间共定位检验（三阴乳腺癌 Xenium 5K）

- 执行者：Claude Code（与 `2026-12-08_integration-v2-mofacell-malignant-view.md` 同一会话）。
- 运行目录：`${PANCANCER_ROOT}/Project_v5/runs/20261209_F9_spatial_TNBC_v1/`。

## 用户要求

在 F9 的高置信恶性细胞复查进行的同时，在空间数据里检验 F9 各成分是否位于同一区域，以区分真实缺氧与离体缺血。

## 开始前观察到的事实

- 服务器上的空间对象位于 `${PANCANCER_ROOT}/Project_v5/data_expansion_20260909/processed/`。
- 另一会话的 T3 层 B 试点已用泛癌参考注释三阴乳腺癌 Xenium 5K（GSE348499，44 名患者），含 Malignant 类。本次只读复用它的逐细胞标签，不改动该目录。
- 肾癌和黑色素瘤 Xenium 5K 尚无同样的注释，留作重复。
- F9 签名基因在 5K 面板上的覆盖（每个谱系前 50 个正极 / 负极基因中在面板上的数目）：恶性 29/12，基质 27/18，髓系 34/18，T/NK 27/12，内皮 24/22。

## 方案

在读取任何空间表达之前写定并记录哈希（`logs/plan_frozen_sha256.txt`，2026-12-09T12:34:22Z）。副本：[PLAN.md](../../../scripts/F9_spatial_TNBC_v1/PLAN.md)。

- SP1：同一切片内 100 µm 方格级的恶性与各谱系 F9 得分共变，用基因零分布和患者间符号翻转检验。
- SP2：恶性缺氧得分随离最近内皮细胞的距离变化。
- SP3：变异分解，只作描述。
