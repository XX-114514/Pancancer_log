# RCC E2 深度匹配 v1

仅在获授权的隔离 Cloud 工作目录执行。见[冻结规则](../../docs/RCC_TEX_CXCL9_DEPTH_PREREG_20261227.md)。所有中间文件、文件夹清单、切片、坐标、逐次留一和注释均保密。禁止把工作目录放进版本库。主服务器无分析任务。

Python 3.12，numpy 2.3.5、scipy 1.17、pandas 2.2.3、pyarrow 27、h5py 3.16、zstandard 0.25、g++ 14.2、curl。保持断言启用。S 指向本脚本目录，A 指向可信的 RCC_Xenium5K 冻结 cells_layered_PRIVATE.pkl。下列为已取得只读注释访问时的等价命令。实际分块直接流入 Cloud。仅加载可信 pickle。

```bash
set -eu
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
g++ -O3 -march=native -fPIC -shared "$S/neighbors.cpp" -o neighbors.so
python "$S/test_depth.py"
for j in {0..21}; do python "$S/export_columns.py" "$A" "$j" > "part$j.xz"; done
for j in {0..41}; do python "$S/public.py" "$j"; done
python "$S/compute.py"
python "$S/analyze.py"
python "$S/check.py"
```

public.py 根据 BioStudies S-BIAD4387 目录顺序下载，只缓存通过校验的计数和元数据。断点续传以整张切片为单位。check.py 输出的两个 SHA256 分别取自按序拼接的 42 个 done 文件（H5 与 parquet 的 SHA256，中间一个空格）和 22 个压缩注释块。compute.py 逐行对齐，固定父群，在独立工作目录从头构造合格切片。131、80、200 为每细胞检出转录本数。0 表示原深度，−131 表示仅筛选不抽样。

analyze.py 以臂序号从 0 开始，随机种子为 20261227 + 100 × 臂序号 + 切片目录序号。每次对髓系细胞整行标志概率一起打乱。999 次目标置换的前 199 次也用于对照基因。按切片内坐标向下取整划分 200 µm 方格，邻接可跨格。环带含两端，仍在方格内置换。逐一留患者复用主臂固定的对照和置换。无效对照在 gene_p 中保守计为超过目标，判读对照表须同时看 valid。check.py 从对照表独立复算 gene_p 并核对各臂样本量。仅发布 results.tsv、loo_range.tsv、各臂 controls 表与汇总日志。
