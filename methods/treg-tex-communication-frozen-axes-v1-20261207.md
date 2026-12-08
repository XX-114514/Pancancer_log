# Treg–Tex 通讯分析：轴清单与检验规则冻结（v1）

冻结时间：2026-12-07，在读取任何效应值之前写定。此前只读取了目录结构、表头、细胞身份名称和既有运行的结论文字。

## 问题

预印本 v3 的 Treg/CD4 与 Tex/CD8 患者层面耦联，是来自两者之间的直接通讯，还是来自共同的上游环境（以 DC/髓系为中心）？

## 轴清单（13 条）

表达量一律取该细胞群内 log1p(CP10K) 的样本均值。响应程序不含本轴的配体、受体基因。

| 编号 | 类别 | 发送方：配体 | 接收方：受体 | 预期方向 | 接收方响应程序 |
|---|---|---|---|---|---|
| A1 | 直接 | Treg：IL2RA（竞争性消耗 IL-2） | CD8/Tex | Treg IL2RA 越高，Tex 的 STAT5 靶基因越低 | CISH, SOCS2, SOCS1, PIM1, BCL2, MYC, LTA, CCND2, NFIL3, BCL2L1 |
| A2 | 直接 | Treg：TGFB1 | Tex：TGFBR1, TGFBR2 | 正 | SMAD7, SKIL, SKI, PMEPA1, LDLRAD4, TGIF1, KLF10, JUNB, ITGAE, SERPINE1, BHLHE40 |
| A3 | 直接 | Treg：IL10 | Tex：IL10RA, IL10RB | 正 | SOCS3, BCL3, STAT3, CEBPD, PRDM1, MAF, BATF, PIM2 |
| A4 | 直接 | Treg：EBI3, IL12A（两者取最小值） | Tex：IL12RB2, IL6ST | 正 | 无专属程序，只做配体×受体描述 |
| A5 | 直接 | Treg：ENTPD1, NT5E（取均值） | Tex：ADORA2A | 正 | NR4A1, NR4A2, NR4A3, CREM, PDE4B, PDE4D, FOSB, RGS2, DUSP1 |
| A6 | 直接 | Treg：LGALS9 | Tex：HAVCR2 | 正 | 无专属程序，只做配体×受体描述 |
| B1 | 经 DC | Treg：CTLA4；髓系：CD80, CD86 | Tex：CD28 | Treg CTLA4 越高，髓系 CD80/CD86 越低 | 读出为髓系 CD80+CD86。转胞吞作用在蛋白层面，mRNA 可能测不到，阴性不作否定 |
| B2 | 经 DC | 髓系：CXCL9, CXCL10（取均值） | Treg 与 Tex：CXCR3 | 髓系 CXCL9/10 同时与 Treg/CD4、Tex/CD8 正相关 | 读出为两个比例 |
| B3 | 经 DC | 髓系：CCL17, CCL22（取均值） | Treg：CCR4 | 与 Treg/CD4 正相关 | 读出为 Treg/CD4 |
| B4 | 经 DC | 髓系：CCL1, CCL18（取均值） | Treg：CCR8 | 与 Treg/CD4 正相关 | 读出为 Treg/CD4 |
| B5 | 经 DC | mregDC 丰度：髓系细胞中 LAMP3 与 CCR7 原始计数均 >0 的比例 | — | 同时与两个比例正相关 | 读出为两个比例 |
| C1 | 反向 | Tex：IFNG | Treg：IFNGR1, IFNGR2 | 正 | STAT1, IRF1, GBP1, GBP2, GBP4, GBP5, PSMB9, TAP1, APOL6, PARP14 |
| C2 | 反向 | Tex：TNF | Treg：TNFRSF1B | 正 | NFKBIA, TNFAIP3, NFKB1, NFKB2, RELB, BIRC3, TRAF1, NFKBIE, ICAM1, TNIP1 |
| C3 | 反向 | Tex：CXCL13 | CXCR5（B/Tfh） | 只做描述 | 无 |

## 数据与单位

- 细胞：预印本 v3 的六来源 T 细胞审校参考（2026-12-04 在服务器按原规则重建的版本，276,787 个 T 细胞）。髓系细胞取自同一批样本在免疫图谱 v1 权威 Zarr 中 major 为髓系的细胞。
- 统计单位：v3 所用的患者或样本单位。入选条件沿用 v3：审校后 CD4 细胞 ≥50 且 CD8 细胞 ≥50。
- 每个细胞群的伪 bulk 至少 20 个细胞，否则该单位在该检验中记为不可估计，不补值。
- 所有模型含来源固定效应（变量在来源内中心化）。每个来源至少 5 个合格单位才进入。

## 检验

1. **E1 接收响应**（A1–A3、A5、C1、C2）：接收方响应程序得分 ~ 发送方配体表达。
2. **E2 髓系轴与组成**（B1–B5）：按上表读出。
3. **E3 耦联衰减（主检验）**：基线为来源内 Treg/CD4 与 Tex/CD8 的偏相关 r0。把某条轴的活性作为协变量加入后得 r1，统计量为 r0 − r1。直接轴的活性取接收方响应程序得分，经 DC 轴取髓系配体表达或 mregDC 丰度。
4. A4、A6、C3 只报告配体与受体的检出比例和表达，不做推断。

## 推断规则

- 只解读两种 p 值：来源内置换 p（10,000 次，在来源内打乱轴活性）和基因零分布 p（1,000 组表达量匹配的随机基因集或随机配体基因，替换本轴基因后重算统计量）。模型的标准误和 Wald z 不解读。
- 一条轴算"有支持"，需要置换 p 与基因零分布 p 都 <0.05，且方向与预期一致。E1/E2 与 E3 分开计。
- 多重校正：E1、E2、E3 各自作为一个家族做 BH，报告原始 p 和 q。
- 留出检验：发现集为四个参与模块发现的来源，留出集为 GSE169246 与 GSE176021。在发现集有支持的轴，才在留出集做确认检验；留出集的结果不回头改变轴清单。髓系细胞不足的来源在经 DC 轴中记为不可估计。
- 不换模型、不换亚组、不按结果增删轴。阴性结果原样保留。

## 解读（事先写定）

- E1/E2 有支持且 E3 显示衰减：写成"候选通讯轴"，不称已验证机制。
- 经 DC 轴有支持而直接轴没有：写成共同环境或共同上游。
- 都没有：写明耦联是组成层面的，没有直接通讯的证据。
