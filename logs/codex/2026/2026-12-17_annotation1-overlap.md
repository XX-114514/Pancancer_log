# Annotation 1 | 2026-12-17

用户要求连接服务器推进四项 QC，优先 B/Plasma 逐细胞交集。起点 work 81d89eff 干净，git ls-remote origin HEAD 同版，未含上轮 qc_four_v1。查项目状态、路线图、开发与同步文档、近期 daily、B/Plasma 日志与运行记录、v2 lineage 方法和 r1_action_summary、rescued_uncertain_by_label_evidence。

计划先复核分母，再按来源及样本分层。通过 cloud-bio 检查迁移树，初始根目录不含直接挂载，改用 from_WEHI_20261107。以 scanpy 环境运行 scripts/qc_four_v1/overlap.py，sbatch --mem=12G -t 00:15:00，26721。python -m py_compile 通过。输出仅存服务器。未验证原始矩阵重跑、分类真值或模块稳定性。

建议提交信息：Audit Annotation 1 B/Plasma depth and discordance by sample

scontrol 确认完成。三个基线吻合，交集 10963。awk 解析样本表失败，改用 pandas.read_table 复核 1101 层，最小 n=1，排除最大来源后 OR 1.599。详见 runs/20261217_annotation1_overlap.md 及后续建议。R4 标签和 K15 文件已定位，未重拟合。
