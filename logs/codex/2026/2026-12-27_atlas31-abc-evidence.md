# Atlas31 论文证据复核

- 请求：核查三线探索结果，对照已发表工作，更新英文稿与双语首页。
- 起点：156d0d7b 已合入 A/B/C。阅读主清单及 annotation、modules、stats、publishing 卡片、论文叙事原则、原始 cluster13 门控与探索方案。先提交 2da6d7b0 复算方案，后合入并发的 bcb3db8b 癌旁预登记。未执行癌旁分析。
- 操作：git fetch、git status、git diff，核对三线脚本和聚合 TSV，Europe PMC 文献与 GEO 设计核实，python scripts/audit_atlas31_abc.py，链接、隐私、git diff --check 和 bash scripts/validate_repository.sh 检查。只使用公开汇总数据。
- 结果：重算 BH、全部 26 个原始合并估计、逐队列剔除及仅 OS 敏感性。CM03 对炎症 CN 的匹配有限，TNBC 为化疗队列，ICI 结果对大队列敏感。保留五项早期稳定性失败。TCGA 置换次数与方案不符，无法从公开表核实成功次数。
- 改动：README 双语入口、MANUSCRIPT、VALIDATION.zh-CN、IFN 旧稿独立存档、复算方案与代码、两图和两份汇总表。研究稿保留未决伦理、来源和临床验证事项。未发布患者数据。
