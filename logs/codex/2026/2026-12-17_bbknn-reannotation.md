# BBKNN 重新注释：服务器连接与决定登记

- 时间：2026-12-17 23:50–00:05 UTC（2026-12-18 07:50–08:05 UTC+8）
- 用户要求：按上传的 cloud-ssh 配置连接服务器，检查 12-17 重做的上游脚本，依据同日 GPT 任务确定 BBKNN 为重新注释整合方法并继续推进。
- 起点：claude/exciting-allen-qicq1x，与 origin/main e8b8bb2 同步，工作树干净。

## 检查

README、STATUS、TODO、ROADMAP；12-17 两份 annotation1 日志及运行记录；存储清理记录（定位 `preannotation_v3_20261217_b`、`preannotation_v31_1217`）；BBKNN 相关 methods。全部远程分支均无这两个 preannotation 的脚本登记，也无 GPT 任务原文。

## 连接尝试（失败，已观察）

上传包为 Codex Cloud 专用：经 `proxy:8088` CONNECT 到跳板，再 ProxyJump 到分析服务器，密钥来自 Vault 注入的环境变量。本 Claude Code 云容器：无 ssh 客户端；密钥变量不存在；`proxy` 无法解析。未尝试绕行，未在仓库记录主机地址或密钥。复制到 scratchpad 的配置包不入库。

## 修改

- 新增 decisions/ADR-0005-bbknn-for-2026-12-reannotation.md：登记用户决定、仓库内既有证据（含 11 月 BBKNN 过度混合的冲突记录）及运行须记参数和对照。
- decisions/README.md 加索引。

## 未验证 / 待办

- 上游脚本内容、产物、作业状态均未检查。
- BBKNN 参数、batch 键未定，未运行任何整合。
- 下一步：在能访问服务器的环境（Codex Cloud 或用户本机 Tailscale 跳板）列出两个 preannotation 目录的脚本、日志、产物及作业状态，再按 ADR-0005 写 BBKNN 运行脚本。

建议提交信息：Record BBKNN as the 2026-12 reannotation integration method
