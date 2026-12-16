# 2026-12-16 从云端会话尝试连接研究服务器

事件/取证时间：2026-12-16T05:38Z（UTC+8 13:38）。

## 用户要求

在当前云端会话中尝试连接研究服务器。

## 开始前状态

- 分支 `claude/vigilant-darwin-i1mf70`，工作区干净（`git status --short` 无输出）。
- 已读：AGENTS.md（2026-10-28 Tailscale跳板优先条款）、[跳板优先级记录](../../incidents/2026-10-28_Tailscale-jump-route-precedence.md)、[Cloud开发指南](../../../docs/CODEX_CLOUD_DEVELOPMENT.md)、[WEHI工作流](../../../docs/WEHI_SERVER_WORKFLOW.md)。
- 这些文档已写明：主机名、账户、密钥与跳板配置只保存在用户本机或服务器的本地配置中；Cloud 不能假定能访问数据服务器。

## 检查与结果（已观察事实）

| 检查 | 结果 |
|---|---|
| 容器内 `ssh` 客户端 | 不存在（`which ssh` 无输出） |
| `tailscale` 客户端 | 不存在 |
| `~/.ssh` | 空目录：无私钥、无 config、无 known_hosts |
| 出站网络 | 只有 HTTPS 代理；对公共主机 22 端口做 TCP 探测被拒（`Connection refused`），说明容器不能直连任意 SSH 端口 |
| 用户本机远程控制（Remote Control） | 列出了 `Xins-MacBook-Air` 上的 3 个文件夹，状态均为 `not_available`：这台电脑没有把它们开放给云端会话，因此无法借用本机已有的 Tailscale/SSH 配置 |

## 结论

- **解释**：本会话无法连接研究服务器，原因有三个：没有凭据和主机配置；网络层只放行 HTTPS，不放行 SSH；也无法挂载本机作为中转。就算在环境里放行更多域名也没用，放行规则只作用于 HTTPS 代理。
- 没有猜测服务器地址，也没有尝试任何登录。没有改动环境配置，没有在仓库中写入凭据。
- 未执行任何服务器命令；涉及服务器状态的内容一律**未验证**。

## 失败尝试

只有上述只读探测，没有其他尝试。

## 建议的下一步

1. 首选：在本机 Claude 桌面应用的 Remote Control 设置中允许云端会话使用项目文件夹（若该文件夹位于 `~` 下的隐藏目录或 `~/Library` 中，需要换一个位置；应用也可能需要更新），然后在新会话中挂载。之后按 AGENTS 规定的顺序执行：跳板登录 → 跳板到目标的 banner → 有界只读命令。
2. 或者直接在本机或服务器上运行 Claude Code。
3. 不建议把 SSH 私钥或 Tailscale 授权密钥放进云环境：环境变量和配置脚本都以明文保存。

## 修改的文件

- 新建本日志。

## 验证

- `bash scripts/validate_repository.sh`：2 个错误、1 个警告。不含本日志时重跑结果完全相同（2/1），均为既有问题（`docs/manuscript_upgrade_v1/` 里的失效链接，以及一处路径警告），与本次改动无关，未修复。

## 建议 commit message

`Log cloud-session server connection probe (blocked: no SSH egress/credentials)`
