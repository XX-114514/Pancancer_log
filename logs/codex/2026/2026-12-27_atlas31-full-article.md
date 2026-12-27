# 全文与恶性细胞计数

- 用户要求首页呈现标准论文全文，图谱计入恶性细胞。起点 4b2e9bdd，工作区干净。计划核对分区、补全论文和图表、检查后发布。
- 核对 GUARDRAILS、annotation、modules、stats、gene-space、publishing、L4 发布表、Tissue 对照、CNV 重判、confound_extract、Track C 和 ICI 汇总、原稿与上次图版记录。
- 中英文首页、英文稿、图源索引、绘图代码与注释卡片同步。采用 Annotation 1，合计 3,230,655。仅合并计数。未重跑联合嵌入、模块拟合或患者模型。
- 执行 git fetch、git status、python scripts/plot_atlas31_article.py、图形目检、汇总表断言、相对链接及 git diff --cached --check 检查。全库历史问题见上次日志。
