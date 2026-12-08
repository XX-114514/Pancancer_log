# 2026-12-07 Treg–Tex 通讯补充分析

用户要求按计划为预印本 v3 的 Treg–Tex 耦联补通讯分析，之后要求把发现同步到本仓库。两个会话协作：另一会话在旧服务器完成阶段 0、轴清单冻结、合成检验和重建标签的阶段 1；本会话（WEHI）提供原稿标签、完成换标签重跑并写本记录。结果见[运行记录](../../../runs/20261207_treg_tex_communication_v1.md)。

## 开始前的状态

- 另一会话的阶段 1 结论为 0/24，并注明重建标签的 Tex 有来源偏倚；换原稿标签的重跑脚本已备好，等待 `cells_phaseB_states.tsv.gz`，该文件只在 WEHI。
- 本地克隆落后 origin/main 124 个提交并有无关的未提交修改，所以在独立 worktree 上从 origin/main 开始，未触碰原工作区。

## 本会话执行

1. 在 WEHI 找到原稿标签表（276,787 行，含 `state` 列），记录 sha256 `6f079f81…54e48d65`。
2. 传输到旧服务器。SSH 上行失败：scp 传到 32 KB 超时；rsync 传到 262 KB 后卡住；32 KB 分块仍超时；限速续传循环 27 次全部超时。经用户同意改走 R2 桶，旧服务器用 rclone 拉取，两端 sha256 一致。用户确认后已删除桶中的副本。
3. 启动 `03_rerun_manuscript_labels.sh`。第一次在表头检查处退出，无输出；原因是 `pipefail` 加 `head -1`。把该行换成 awk 检查后重启，细胞键 276,787/276,787 重合，发现集与留出集都跑完。
4. 读两套结果表并写对比说明到服务器运行目录。
5. 按用户要求把 WEHI 上的原稿 T 细胞状态目录从 scratch 搬到持久存储，4,656 个文件逐个校验 sha256 后删除原件，原路径留符号链接。
6. 取回脚本、冻结文件和汇总级结果表入库。

## 关键发现

- 原稿标签下发现集基线耦联为 0.46（重建标签 0.19），留出集两套都是 0.57。
- 原稿标签下 2/24 得到支持；留出集确认 1 项（髓系 CXCL9/10 对 Tex/CD8，r=0.85，n=18）。
- 该信号不解释耦联，方向未定。解释和边界见运行记录。

## 验证

- 两套 `results_discovery.tsv` 的支持数由本会话从文件重新计数：0/24 和 2/24。
- 基线耦联数值取自两套 `baseline_coupling_*.tsv`。
- 阶段 0 的数字取自另一会话的说明，本会话没有从阶段 0 表格重新计算。
- 入库前检查：新增文件不含主机路径、账户名或凭据；未入库逐单位表和矩阵。

## 失败尝试

- 我写的分块传输脚本第一版因 SSH 连接复用套接字路径过长而失败，与链路无关；去掉后仍因上行超时失败。
- 一次进程清理命令匹配到了自身所在的 shell，重跑后正常。

## 未验证与未解决

- 原稿标签的结果是事后换标签，不是独立预登记检验。
- CXCL9/10 与 Tex 的方向、是否有空间共定位，未检验。
- 服务器上另一会话写的 `README.md` 仍是换标签前的结论，未改动；换标签的结果在同目录的 `RESULTS_manuscript_labels.md`。

## 修改的文件

- `runs/20261207_treg_tex_communication_v1.md`、`runs/README.md`
- `methods/treg-tex-communication-frozen-axes-v1-20261207.md`、`…-v2-20261207.md`（冻结文件原样）
- `scripts/treg_tex_communication_v1/`（服务器脚本；`03` 脚本的解释器路径改为环境变量）
- `inventories/analysis/2026-12-07/treg_tex_communication_v1/`
- `logs/daily/2026/2026-12-07.md`、本日志

## 下一步

阶段 2 空间检验，候选为髓系 CXCL9/10 与 Tex 的共定位，队列 GSE348499。v3 正文是否提及这一结果由用户决定。

建议的提交信息：`Record Treg–Tex communication supplement: 0/24 with rebuilt labels, 2/24 with manuscript labels, CXCL9/10–Tex confirmed in hold-out`

## 发布收据

- 内容提交 `d883f909ee4575fffeabfb430443f7b7ac9aa2eb`，普通 push 到 origin main（此前远端为 `8c1385bb`，无需合并），推送时间 2026-12-07T11:19:27Z。
- 核验：推送后 `git ls-remote origin refs/heads/main` 返回同一 SHA。
- 推送前检查：`git diff --check` 通过；`validate_repository.sh` 0 错误；`validate_releases.sh` 0 错误（其中依赖 `rg` 的一步因本机没有该命令未执行）；单元测试 656 项中 4 项报错，原因是本机线程数上限、缺少 `ATLAS_SYMPHONY_WHEEL` 和缺少一个配置文件，均为注释相关的既有测试，与本次新增文件无关。
