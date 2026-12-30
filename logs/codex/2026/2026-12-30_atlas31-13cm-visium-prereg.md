# Atlas31 13 CM Visium 预登记草案

事件及取证：2026-12-30 08:58 UTC / 16:58 UTC+8；远端基础 4a519da3bc127b23c665f604976ef562c9a95b8f。用户要求只写规则、八张试点、提交并通知，不构建参考、不拟合或看本版空间结果。

开工前 fetch 并读取 origin/main GUARDRAILS、modules、annotation、gene-space、server、stats、publishing、仓库 AGENTS、Atlas31 发布说明及 ADR-0009、V4 方法和脚本清单、V4 汇总、P0a/P0b、预登记技能及模板；读取私有规则仅用于定位，不公开其内容。status 显示工作树落后远端一提交，使用 origin/main 隔离工作树。查服务器近期 runs 和留言板：有 P0a/P0b 与指定 NNLS feasibility，无已认领本试点的留言；没有声称穷尽所有并行会话。只读模拟脚本和汇总，确认采用来源分半与 NNLS，未含恶性细胞。初次 fetch 和 ssh 在沙箱内被拒，使用获批权限后成功。GEO 核对编号。未读取本版 13 CM Visium 结果，没有启动分析。

计划：固定样本、定义参考/关口/控制及 13 项报告，冻结后才可运行。发现恶性桥未验收；现有 NNLS 模拟不能为 cell2location 技术阈值或真实组织零分布提供依据，关口阈值及统计推断仍缺必要定义。按 G-49 和技能规则保留草案，不冒称可开跑。写 docs/ATLAS31_13CM_VISIUM_PILOT_PREREG_20261230.md；原因是保留具体可审阅方案和冻结前阻塞项。已知暴露与结论边界写入正文。

验证：运行仓库验证脚本并检查 diff、隐私；全仓库检查发现既有六个超过 5 MiB 的出版文件，最终退出码 1，共 12 个错误、1 个警告，包含既有断链及超大出版文件；本次新增文件均为小型 Markdown，隐私扫描未命中本次文件。未验证：样本可用性和患者重叠、原始标签桥、背景、G-49 阈值、模拟零与正式推断，未运行参考/切片。下一步在不查看本次效果的前提下解决正文第 7 节，提交冻结版，再做 G-54 查重认领。建议提交信息：`Draft Atlas31 13 CM Visium pilot preregistration`。
