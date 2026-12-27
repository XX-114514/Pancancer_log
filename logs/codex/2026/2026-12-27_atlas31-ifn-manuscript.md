# Atlas31 论文重组

- 请求：拆分旧稿，围绕现行注释、空间验证、ICI 和文献更新首页与论文。
- 起点：远端 2733e685，旧首页混合两种注释。先核对来源暴露和相近论文，再对照汇总表写稿及验证路线。
- 阅读：GUARDRAILS 主清单及 annotation、stats、modules、publishing 卡片，论文叙事原则、发布说明、泛癌配对与复核、空间预登记和汇总、ICI 发现与外部检验、组织来源审计。
- 操作：git fetch、git worktree、git status、git diff，Europe PMC 定向查询，Python csv 核对空间判定与各组分母，bash scripts/validate_repository.sh，git diff --check，普通提交与同步。
- 结果：双语 README 改为 Atlas31 入口，PREPRINT_20261214 双语保留旧文，双语进展更正缺氧分母，MANUSCRIPT 整合四图，VALIDATION.zh-CN 列出后续研究。未重跑患者数据或冻结新方案。作者与伦理声明待核。
- 复核：291 个本地链接和锚点可解析。旧稿摘要至文末逐字一致。空间汇总 16/18 通过，9 组差值均正，7 组分母不等，差值只作描述。
