# 2026-12-08 血管线：用更多数据补“静脉型血管旁 T 细胞更多”

执行者：Claude Code 会话。用户要求：用更多数据加强已有结论，先做检验。

## 做了什么

1. 清点可用数据（只读）。事实：
   - 空间对象的面板：TNBC Xenium 5,101 基因面板含 ACKR1（37 名患者）；肾癌和黑色素瘤 Xenium 5K 没有 ACKR1，有 SELP、SELE；10x 小面板 Xenium（乳腺、肺、结肠、卵巢）、GSE320142 和三套 CosMx 都没有 ESM1；结直肠 Visium HD（GSE280315）和各 Visium 数据是全转录组。
   - 单细胞图谱（`tme_v1`、`integration_v2`）的取样部位只有原发灶、转移灶、未注明和瘤栓，没有正常组织单元；不能用它做肿瘤对正常。
   - `vascular_niche_spatial_v1` 的分型文件已保存 ACKR1、SELP、SELE、ESM1、CD8A 的逐细胞计数，可直接复用。
2. 为定纳入标准，看了每个样本的内皮、T 细胞和各类阳性内皮的细胞数；没有看邻域。
3. 写冻结计划 `methods/vascular-niche-vein-side-test-plan-v1-20261208.md`，提交 `ac571905` 并推送。
4. 写脚本 `scripts/vascular_niche_vein_side_v1/vein_side.py`（置换和距离校正的函数取自另一会话的 `vein_dist.py`，复制使用，未改其目录），在服务器新运行目录用 10 个进程运行，约 4 分钟，一次成功。

## 结果

见[运行记录](../../../runs/20261208_vascular_niche_vein_side_v1.md)。两个主检验成立；ESM1 的差别独立于静脉距离；黑色素瘤没有重现。

## 偏离与未验证

- 对计划没有偏离。
- 没有合成数据检验，没有独立复算；置换函数沿用肺癌静脉距离检验里用过的实现。
- 上一条回复里我建议的“按缺氧分层”没有单独做；计划里用 100 µm 方块内置换代替，并已说明理由。

## 追加（同日）：结直肠癌 Visium HD

- 用户决定做。分型脚本 `scripts/vascular_niche_crc_hd_v1/hd_prep.py`（标记规则先于看数据写定），检验脚本 `hd_vein.py`；计划 `methods/vascular-niche-crc-visiumhd-test-plan-v1-20261208.md` 提交 `3bd2b477` 早于邻域计算。
- 定 ESM1 阈值时看到了肿瘤与癌旁的 ESM1 阳性方格数，计划里已声明，该比较只作描述。
- 结果见[运行记录](../../../runs/20261208_vascular_niche_crc_hd_v1.md)：静脉对比没有重复；ESM1 对比同向但未达标准；肿瘤对癌旁 ESM1 差别大且不是内皮基因普遍如此。
- 对计划的偏离：没有。未验证：没有独立复算，没有合成数据检验。
