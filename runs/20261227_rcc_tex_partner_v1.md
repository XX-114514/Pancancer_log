# RCC 30 µm 邻近尚不能区分 CXCL9 与 LAMP3 伙伴

[预登记 f1715484](../docs/RCC_TEX_PARTNER_PREREG_20261227.md) · [配对汇总](snapshots/20261227_rcc_tex_partner_v1/summary.tsv) · [匹配基因对](snapshots/20261227_rcc_tex_partner_v1/pairs.tsv) · [代码](../scripts/rcc_tex_partner_v1/partner.py)

**未通过伙伴偏好门槛。** 同批 9 名未治疗患者、34 张共同切片，6 人差值为正。患者等权平均配对差 +0.1120 log₂，逐一留患者范围 +0.0322 至 +0.1426。单侧配对置换 p = 60/512 = 0.1172。99 个匹配对的第 95 百分位为 +0.1569，其中 11 对达到或超过目标，matched gene-null p = 12/100 = 0.12。正方向不能确证偏好，也不能证明相等。

原始 38 张可测切片中 36 张通过[深度 131 的 E2 门槛](20261227_rcc_tex_cxcl9_depth_v1.md)，再要求 LAMP3 可测后为 34 张。CXCL9 期望检出率 4.448%（对照 4.235%–4.661%），LAMP3 为 0.914%（对照 0.869%–0.958%）。同一切片内先相减，再取患者中位并跨患者求均值。分别汇总为 +0.216 和 +0.130，两个中位数之差不等于配对差的中位数。这里使用共同切片、半个事件校正和患者均值，与深度主终点 +0.288 的定义不同。

既有 E2 阳性后的探索性核对，配对置换依赖患者差值在零假设下对称。LAMP3 与 CXCL9 可共表达。可保留 RCC 局部邻近为待验证假设，不能由此指定排他伙伴或推断直接接触、信号传递与疗效。

## 复现

2026-12-26 21:27 UTC / 次日 05:27 UTC+8 在隔离 Cloud 核对。沿用[深度工作流](../scripts/rcc_tex_cxcl9_depth_v1/README.md)的环境，在新建私有目录只读链接其 genes.npy、section*.npz、my*.npz，S 指向深度脚本目录。199 次格内共同置换仅估计每个标志的局部背景。最终置换 p 来自患者内交换。聚合检查独立复算基因 p，核对配对顺序和枚举分母，未发布逐患者输入。

```bash
g++ -O3 -march=native -fPIC -shared "$S/neighbors.cpp" -o neighbors.so
python "$S/test_depth.py"
python "$S/../rcc_tex_partner_v1/partner.py"
python "$S/../rcc_tex_partner_v1/check_snapshot.py"
```
