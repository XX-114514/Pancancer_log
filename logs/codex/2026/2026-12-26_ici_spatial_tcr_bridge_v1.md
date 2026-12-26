# 20261226 空间与 TCR 推进
2026-12-26 12:07–12:11 UTC / 20:07–20:11 UTC+8，事件与取证同窗。用户要求按计划执行。git fetch、merge --ff-only 到 bf5813a0，干净 work。读 AGENTS、GUARDRAILS、stats、annotation、server、modules、gene-space、状态文件和近期日志、同流程结果、TCR 验收与原预登记/A1、空间快照。按 G-02 查盘，原验收只读。独立目录同 run 名。运行 prepare.py、coverage.py、audit.py，发现非肿瘤混入、占位 ID 和胃癌缺髓系；先冻结桥接统计，下一步先检查 A2。建议 Freeze TCR bridge after tissue audit。

12:15 UTC / 20:15 UTC+8 取证。556030f3 已推送。实际 TCR 技术门、病理、桥接及探索分支均运行，影像 D，病理 C，髓系结果来源敏感。补充分析分类字段相加及可空整数数组报错，显式转换后退出 0。GEO 公开副本允许云端盲审 CRC，新增 CRC A1 于读取效应之前。主服务器未执行空间分析。

12:17–12:20 UTC / 20:17–20:20 UTC+8。CRC 352 个对象解析完成，坐标缺失导致整数转换失败，按 A2 冻结 f44f8ff1 再运行。crc_test.py、states.py、check_plot.py 退出 0，核对样本数、置换、Holm、图件。G-52 写入 stats。命令和依赖见 README。全库 validate_repository.sh 12 错 1 警告（历史大文件、10 张旧表、断链；路径检查也匹配 coverage.py 的相对通配符）。远端私有明细未发布。下一步需空间服务器入口。建议 Report tissue-corrected TCR and CRC CosMx replication。
