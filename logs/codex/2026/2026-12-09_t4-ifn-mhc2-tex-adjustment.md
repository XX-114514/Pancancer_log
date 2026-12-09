# 2026-12-09 T4 跟进：IFN/MHC-II–Tex 在控制 T 细胞总量和肿瘤 IFN-γ 应答后是否仍在

运行记录：[20261209_T4_ifn_mhc2_tex_adjustment_v1](../../../runs/20261209_T4_ifn_mhc2_tex_adjustment_v1.md) · 预登记：[methods/t4-ifn-mhc2-tex-adjustment-prereg-20261209.md](../../../methods/t4-ifn-mhc2-tex-adjustment-prereg-20261209.md)

时间为服务器时钟（UTC+8）。

- **20:00 前后**：核对来源。
  - R4 `cell_labels_r4.tsv.gz` 有逐细胞 `class8`：CD8T 649,637 个，CD4T 590,322 个。
  - `unit_audit.tsv` 有各大类计数。
  - 第一版 `endo_mhc2_partial.py` 的 IFN 基因集与 MP17 重叠（STAT1、GBP1、GBP2、PSMB9、TAP1、PARP14），所以另选 12 个不在 MP17、MP18 中的 IFN-γ 应答基因。
- **20:09**：预登记写入记录仓库 `methods/`，执行 `git add`。
  - 同一工作副本里另一会话（T5）在 20:10:58 提交了 `b0a77cd`，把这份已暂存的文件一并提交并推送。所以本会话随后的提交为空，没有单独的 T4 预登记提交。
  - 文件内容与服务器运行目录里的 `scripts/PREREGISTRATION.md` 相同（3,550 字节），推送时间早于检验脚本上传（20:12）。
  - 后续：两个会话共用一个记录工作副本时，`git add` 后到提交之间可能被对方的提交带走；提交前用 `git status` 核对。
- **20:09–20:10**：伪 bulk。
  - 1,214,740 个恶性细胞，1,046 个单元，79,247 个基因；用时 63 秒。
  - 16 个进程，BLAS 线程限 1；启动后用户线程总数 510，远低于 4,096。
- **20:13–20:16**：主检验。
  - 修了两处读取错误：单元元数据的索引列名；T 细胞 IFNG 表的列名。
  - 然后给特异性表加置换 p，重跑。用时约 3 分钟，BLAS 线程 4。
- **20:19–20:20**：敏感性检验。
  - IFN-γ 应答基因去掉 IDO1、CXCL9、CXCL11 后重跑。
  - 结论不变。中途 scp 断开一次，重试后成功。
- **结果**：按预登记规则，Tex 和 Tfh 都不能在调整后保留。
  - Tex 主要被肿瘤 IFN-γ 应答吸收：r 0.18 → 0.04，p 0.34；连续分数 p_gene 0.96。
  - Tfh 只有状态比例和 MHC-II 部分有小残余：r 约 0.09，p 0.016–0.024，MHC-II 部分 p_gene 0.038。
  - 详见运行记录。
- **TODO 与 STATUS**：TODO 中“控制 T 细胞总量和 IFN-γ 应答”一项勾掉；STATUS 的 T4 行更新。
