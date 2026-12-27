# Atlas31 图版改排

- 用户请求：参照文献和代码，从 UMAP 开始重组图版，减少图内文字。
- 起点 56e2c8ae。阅读 GUARDRAILS 及 annotation、modules、stats、publishing 卡片。对照 Yan、Qi、Yang 的原文图版与 Yan 团队公开 ecotype 脚本。只采用排图思路，未引用外部图片或移植外部代码。
- 计划与执行：以发布版 UMAP 为首图；脚本使用 Matplotlib 与 SciPy 生成五幅 PNG 和可编辑 SVG，更新 README 双语版、MANUSCRIPT 和图版索引。图 2 的层次聚类仅排序。图 4 展示全部 28 个空间邻域，图 5–6 展示既有临床比较。没有推断新生态或重跑患者数据。
- 复核：git fetch、git status、python scripts/plot_atlas31_article.py、拼图检查、链接与 SVG 校验、git diff --check、bash scripts/validate_repository.sh。主文图 1 无坐标源数据，保留原始像素。患者切片未公开，未模拟组织图。
