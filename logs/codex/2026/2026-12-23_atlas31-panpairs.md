# Atlas31 v1.4 跨癌种复核

2026-12-23 10:18 UTC / 18:18 UTC+8 开始。用户要求在图谱新发现上继续分析，重点泛癌、空间及临床衔接。work 初始干净，git fetch 后快进 5f15bed1。查 origin/main 的 GUARDRAILS、annotation、gene-space、stats、modules、server、ADR-0009、发布说明、项目首页、STATUS、ROADMAP、TODO、当日 daily/task、下游与 cluster13 记录和 matrices.py。通过 SSH、squeue、ls 核实已有正式拟合、通讯、空间与并行 ICI 任务，未发现同项跨癌种复核。只读输入 SHA256 前缀 state 3752397fc8cd、cluster 364605e9c173。按[方案](../../../docs/ATLAS31_V14_PANPAIRS_20261223.md)先提交规则，后运行，独立目录仅回传汇总。建议提交 Freeze v1.4 patient-level cross-cancer checks。

10:22 UTC / 18:22 UTC+8。8f70a635 已推送并核实。独立目录 atlas31_v14_panpairs_20261223_1019，sbatch 30183 COMPLETED，原表 SHA256 前缀 1bf53144d5fa、8468821fa8e7、3adc60b00158，回传一致。HYPO 12/12 正向，追加条件检出与分母诊断，先写规则。单测最初手填的 Holm 最后一个期望误为 1，按逐步调整应为 .99，改测试后 5/5 通过，分析程序未动。
