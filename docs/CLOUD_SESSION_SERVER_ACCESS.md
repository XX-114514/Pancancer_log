# 云端会话如何连接研究服务器

2026-12-18 实测可行的路径。公开记录只写 SSH 别名和角色，不写地址、账户和密钥；完整配置只保存在用户本机的 `~/.ssh/config` 中。

## 路径

```text
云端会话（Claude Code on the web）
  └─ 挂载用户 Mac 上的项目文件夹（Remote Control）
       └─ 在 Mac 上运行 ssh（使用本机 ~/.ssh/config 和密钥）
            └─ Tailscale 跳板（别名 sg-jump）
                 └─ 研究服务器（目标别名，ProxyJump 经 sg-jump）
```

云端容器本身连不上服务器：没有 ssh 客户端，也没有密钥；出站只有 HTTPS 代理，22 端口被拒。在环境设置里放行域名也没用，因为放行规则只对 HTTPS 生效。不要为此把 SSH 私钥或 Tailscale 授权密钥放进云环境：环境变量和配置脚本都是明文保存的。

## 每个新会话的步骤

1. **Mac 在线**：Claude 桌面应用在运行，并开启了 Remote Control。项目文件夹（例如桌面上的 `Pan-cancer`）在 Remote Control 列表中，且不在 `~` 下的隐藏目录或 `~/Library` 里。
2. **确认信任**：会话第一次请求使用电脑时，会弹出"信任本会话挂载的仓库"的卡片，用户在可信设备上确认。确认后，该会话永久限定在用户的可信设备上使用，不能撤销。会话再挂载新的仓库或文件时，需要重新确认。
3. **挂载文件夹**：会话请求挂载文件夹，用户在卡片上批准。之后，这个会话可以在 Mac 上运行命令。
4. **按 AGENTS 的跳板优先顺序连接**，每一步都用 `BatchMode=yes` 和 `ConnectTimeout`，只执行有界的只读命令：
   1. 登录跳板：`ssh -o BatchMode=yes -o ConnectTimeout=15 sg-jump 'hostname; uptime'`
   2. 在跳板上读取目标 SSH 端口的 banner（例如用 `nc -w 8 <目标主机> <端口> </dev/null | head -c 64`）
   3. 登录目标并执行只读命令：`ssh -o BatchMode=yes -o ConnectTimeout=20 <目标别名> 'hostname; uptime; whoami'`

## 已知限制（实测）

- **Mac 的沙箱会拦截出站连接**：在 Mac 上 Claude Code 的沙箱里运行 ssh，会返回 `Operation not permitted`（exit 255），请求根本没离开本机。必须在沙箱外运行，每条命令都要经过权限判断，有时需要用户批准。如果想减少弹窗，用户可以在 Mac 上 Claude Code 的沙箱网络设置里放行跳板和目标主机。这是用户本机的持久设置，由用户自己改。
- **云端会话不能读取 Mac 上 `~/.ssh` 里的文件**。ssh 程序本身仍会读取配置和密钥，所以使用别名即可，不需要查看配置内容。
- **auto mode 对远程写操作更严**：只读查询（`ls`、`cat`、`squeue`、`scontrol show job`）通常放行；新建目录、`sbatch` 提交作业等写操作可能被拦截，需要用户在对话里明确批准。被拦截时不要换工具或拆成小步绕过。
- **向服务器传代码**：先在本仓库提交，再在 Mac 上通过 ssh 以 base64 tar 包写入服务器上新建的隔离目录，部署后逐个核对 SHA-256，与仓库版本一致才能运行。不要覆盖服务器上已有的结果目录。
- **Mac 上的项目副本与云端检出不同步**：用户本机可能有未提交的工作（例如其他 Codex/GPT 任务的产出），云端会话看不到，读取也可能被拦截。需要共享的内容请在本机提交并推送。
- **记录**：连接与运行结果按 AGENTS 规定写进任务日志并推送。服务器上逐细胞或逐样本的表格只留在服务器，只取回汇总。

## 参考

- [Tailscale 跳板优先级故障记录](../logs/incidents/2026-10-28_Tailscale-jump-route-precedence.md)
- [首次连接与重试日志](../logs/codex/2026/2026-12-16_cloud-server-connection-probe.md)
