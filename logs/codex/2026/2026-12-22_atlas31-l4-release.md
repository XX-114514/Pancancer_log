# Atlas31 L4 v1.4 发布记录

2026-12-21 23:14–23:19 UTC / 12-22 07:14–07:19 UTC+8，操作与取证同期。用户要求上传 GitHub，并在服务器项目指引向其他 AI 发布。初始工作区无改动，git fetch 后从 main eadce5e0 独立 worktree 发布。先比对 v13 和审核材料，再校验汇总、发布并回读。查首页、AGENTS、STATUS、TODO、ROADMAP、云开发及运行同步、ADR-0008、当日 P1 日志、L4 计划、CoVarNet 方法、dc87a11a 审计及相关汇总。

新增[发布包](../../../releases/atlas31_L4_v1.4/README.md)、ADR-0009，更新项目指引、状态、任务、发布与决策索引及 daily。正式表 SHA256 前缀 0f4fb43e30b651c3，159簇，136准入。服务器暂存包通过 sha256sum、python3 verify.py 及旧 v13 联表159/159簇键、名称和数量验证。默认 ASCII 读表首次失败，显式 UTF-8 后通过。只含簇级结果，未改旧表，未运行新模型或单细胞 DC 分型。

git diff、工作簿内容检查、validate_releases.sh 和运行快照验证通过。validate_repository.sh 新增 TSV 列数与凭据扫描通过，仓库历史超限文件、10份旧 names 表、旧手稿断链和路径警告仍在。初检时 daily 指向本日志的链接待创建，提交前补齐并核验。cloud_check.sh 默认 Python 缺分析包，改用项目环境仍有6项既有测试环境错误（线程、只读缓存、参考配置和依赖），9项跳过。未改变历史输入。普通推送后核对 main 和服务器项目指引。后续在新矩阵上独立拟合，验证 DC 深度及状态边界。

建议提交 Publish Atlas31 L4 v1.4 cluster annotations and agent guidance。

23:19 UTC / 07:19 UTC+8 发布验收。普通推送 f6970435 后首次远端查询出现 HTTP 503，重试 git ls-remote 和 git fetch 均确认 main 为 f6970435。服务器同名发布目录再次通过 SHA256SUMS 与 verify.py。项目根新增 AGENTS.md、CLAUDE.md、GEMINI.md，三份入口 cmp 一致，SHA256 前缀 66ea946d7d51。未改全局配置，未确认在运行的助手是否重新读入。
