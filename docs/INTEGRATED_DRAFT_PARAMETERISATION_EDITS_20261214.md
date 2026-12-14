# 改稿已对齐到 14 December 整合稿（2026-12-14）

## 先更正一件事

前一份文档 `PREPRINT_V2_REVISED_SECTIONS_20261214.md` 把改动写进了 **11-27 的旧稿**
（6 幅主图那版）。那不是当前最新稿。最新稿是 14 December 的整合工作稿
"Cellular modules in a pan-cancer atlas reveal T-cell partnerships and vascular gradients of
malignant hypoxia"（11 幅主图、18 幅补图，PDF 已入库于
`assets/publication/preprint-20261214/`，提交 503697c8）。

旧稿上的那一版改动已撤回，原文恢复；改过的副本留在稿件目录下以 `.v2edits_superseded.md`
结尾，不再使用。本文件记录的是**对最新整合稿的改动**。

## 为什么最新稿只需要改两处，不需要重写

最新稿已经不再把"两个 CD4 伙伴互不共变"当卖点：第 6 节的主张换成了
**两个伙伴与恶性 MHC-II 的关联不同**（偏相关差 0.579，95% 区间 0.206–0.929），
这与单一图谱重跑的结论方向一致——Tex–Tph 这一侧更硬。所以先前那份"重写故事"的草案
用不上大半。实际需要动的是两件事：

1. 第 5 节仍写着 "little evidence of a direct Tph–Treg edge"，而该边是参数化产物；
2. 全稿没有单一图谱内部的重新发现，模块的"复现"仍依赖把 curated T 细胞集合与两个
   留出队列拼在一起。

## 改了哪些段落

稿件源文件 242 → 248 行（33,543 → 39,870 字节），原文备份为同目录
`manuscript.md.bak_20261214_pre_parameterisation`。

| 位置 | 改动 |
|---|---|
| Abstract 第 2 段 | 加入单一图谱的无监督重新发现（579 单位 / 50 来源 / 22 癌种），并写明 Tex–Tph 过了全部对照、Tex–Treg 在去掉共用分母后掉到背景水平 |
| 第 5 节标题 | 改为 "…recurs in held-out patients **and within the reference atlas**" |
| 第 5 节原末段 | "little evidence of a direct Tph–Treg edge" 后补 "under these compartment-internal fractions" |
| 第 5 节新增 **Recovery within the reference atlas alone.** | 单位与门槛、CLR + 来源内中心化、三到五簇都把三者聚在一起且对照单位在外、自助共簇 0.978–1.000；并照实写 whole_tissue（268 单位）或门槛加倍（364 单位）时 Tex 脱离并转投 GZMK⁺ Tem；附图谱标签与 curated 标签的 ρ 0.86 / 0.75 / 0.91，注明图谱 Tex 更宽 |
| 第 5 节新增 **Parameterisation.** | 四个数两两对照（室内比例 0.403 / 0.353 / 0.047；CLR 0.236 / 0.136 / 0.369）；共用 CD4 分母的机制；Tex–Treg 0.136 与背景 Tex–Tem_GZMK 0.148 不可区分；Treg–Tph 给定 Tex 的偏相关 0.350（0.234–0.459）；并声明不主张哪种参数化更真 |
| Fig. 5 图注 | 注明 a、c、d 为室内比例；新增 f、g 两条规格，标 `[NEW PANELS REQUIRED]` |
| 第 6 节首段 | **明写与结直肠结果的冲突**：那里 Tex 吸收了几乎全部 Tph–Treg 相关（偏相关 −0.021），图谱里是 0.350；列出三个无法分离的解释（癌种范围、细状态代理 vs 参考身份、参数化），并说明因此把比较落在各自与 MHC-II 的关联上 |
| Discussion 免疫支 | 两条配对不等牢：Tex–Tph 各设计都在，Tex–Treg 只在室内比例下成立；并明写"Treg–Tph 边的缺失是分母的性质，不是数据的既定特征" |
| Discussion Generalisability | 加一句：图谱内部重跑**不提供新病人**，它解除的是拼接依赖，不是模块复现的独立证据 |
| Conclusion | 补"helper-like 一侧比 regulatory 一侧更硬，且硬到什么程度取决于成分如何表达" |
| Methods 跨样本节 | 新增 **Atlas-only T-cell analysis and parameterisation.**（入选规则、两种参数化、聚类与自助、置换与两个预设背景边、偏相关自助区间、预登记与种子、只解释置换 p 与自助区间、两个敏感性设计、参数化比较系事后诊断） |
| 同目录 README 证据表 | 加一行指向本库两个 12-14 运行记录，并声明 5f/5g 未渲染、中文稿与已发布 PDF 尚未跟进 |

## 一处必须留在稿里的张力

结直肠 72 例给出 Tph–Treg 给定 Tex 的偏相关 **−0.021**，泛癌图谱给出 **0.350**。
这两个数不能互相覆盖，也不能只报一个。现稿的处理是把两者并列、列出三个无法分离的
解释，并把结论落在两个伙伴与 MHC-II 的关联差上——那个量在同一批病人里估计，
两种条件化方式下都成立。

## 仍待处理

1. **Fig. 5f、5g 未画**，稿里只有规格。
2. **中文稿 `PanCancer-CN.tex` 与 Story-CN 未跟进**，已发布的 14 December 双语 PDF 也早于本次改动。
3. **参数化主次顺序**仍按去闭合为主；若反过来，"撤回独立性"不成立。
4. 旧稿那套 16 条替换文本留在 `PREPRINT_V2_REVISED_SECTIONS_20261214.md`，仅作记录，不要再往旧稿上套。

## 中文稿已同步（2026-12-14 晚）

中文正文 `manuscript.zh-CN.md` 已按英文同一处序改完，七处改动一一对应：第 5 节标题、
图 5 图注、第 5 节原末段加参数化限定、新增"仅凭参考图谱内部的重新发现"与"成分参数化"
两段、第 6 节首段的冲突说明、讨论免疫支、可推广性、结论、方法新增"仅基于图谱的 T 细胞
分析与参数化"。

**本稿的双语是逐行对齐的**，这是 `check_cn.py` 强制的契约，改中文稿时必须守住：

- 两份文件去掉空行后**行数必须相等**（现为 133 行对 133 行），图片行必须逐字相同；
- 每一行上出现的全部小数、`GSE` 编号与 doi，在对应中文行上必须作为同一多重集出现。

改完已跑过该检查的这两部分，`manuscript` 与 `supplement` 两对均通过，问题数 0。

**顺带改掉一处排版隐患：** 原先写的 `P < 1 × 10⁻⁴` 里的 `⁻` 与 `⁴` 不在 `typeset.py`
的 `esc()` 替换表内（该表只处理 `⁺ ′ − ≥`），且全稿此前从未用过上标负号写法。
英文与中文都改成"置换概率低于 0.0001"，既避开缺字风险，也满足上面的数字对齐契约。

**仍是构建产物、尚未重建：** `PanCancer-CN.tex`、两份 PDF、两份 DOCX 与 `zh-CN.sha256`
都早于本次改动。`zh-CN.sha256` 有意**未**手工刷新——只改其中 md 两行会让它内部自相矛盾
（tex 的哈希仍对应旧 md）。重建命令：`python3 cn_pdf.py`、`python3 wordcn.py`，随后整体重算校验和。
