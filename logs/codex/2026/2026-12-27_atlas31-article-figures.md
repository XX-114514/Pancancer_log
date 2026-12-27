# 论文图表与首页

- 用户请求：以现有结论组织论文级图表和 GitHub 首页。
- 起点：95d393bb，沿用三线汇总复核和已核文献。读取主清单、annotation、modules、stats、publishing 及论文叙事原则。仅重新呈现，未新增假设检验。
- 计划与执行：按参考图谱、恶性程序、预后、空间、克隆和队列影响组织证据。核对原始注释计数、104 项关联、TCGA 终点及癌种方向、空间余弦、21 项 TCR 检验和 130 行敏感性表。保留门控失败、TNBC 化疗背景和置换限制。
- 文件：README 双语版、MANUSCRIPT、scripts/plot_atlas31_article.py 及 assets/publication/atlas31_article 六图和索引。图内用英文，中文页提供中文图注。
- 验证：git fetch、git status、python scripts/plot_atlas31_article.py、图像拼版检查、相对链接与锚点校验、git diff --check、bash scripts/validate_repository.sh。未重新分析患者记录。旧稿和原图继续保留。
- 本次改动的 164 个链接与锚点检查通过，六张图在三个页面均有入口，宽度均为 2,400 像素。全仓仍有既有的 12 个错误和 1 个警告。
