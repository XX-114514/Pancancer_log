# Atlas31 空间组织学主图与正文

- 用户要求把 H&E 和空间图加入主图，并以论文结构扩展图解。起点 6a7ee65a。已核对 GUARDRAILS 及 annotation、modules、stats、publishing 卡片。
- 核对 Yan 等 Nature 2026 原文、图注及 CC BY 4.0。图 4A 经 scripts/extract_atlas31_histology.sh 从出版方原图裁切重排。中英文首页、MANUSCRIPT 和图源索引均注明来源。原图 P59 与图注 P56 不一致，以视野定位。没有加入个体结局或推算 CN 坐标。
- 图 4B 沿用项目汇总结果。核对 TNBC 的 cn_centroids_k10.tsv，补充区室占比、病例与细胞分母的区别。未重新拟合患者模型。
- 核验包含 git fetch、git status、脚本重新下载与复现、图版目检、相对链接检查和 git diff --check。bash scripts/validate_repository.sh 基线有 12 项错误和 1 项警告，涉及历史大文件、TSV、链接和路径。
