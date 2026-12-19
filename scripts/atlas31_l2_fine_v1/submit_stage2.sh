source ${PANCANCER_DATA4}/atlas31_l2_fine_20261219/common.sh
id(){ cat $W/logs/$1.id; }
allg=""
for c in Myeloid TNK BPlasma Stroma; do
 submit L2b_bench_$c "$(id L2x_hm_$c):$(id L2x_vi_$c):$(id L2x_mnn_$c)" 6 96G deep $W/bench.py $c
 for e in PCA Harmony scVI reducedMNN; do
  t=$(case $e in PCA) echo gPCA;; Harmony) echo gHM;; scVI) echo gVI;; reducedMNN) echo gMNN;; esac)
  submit L2s_${e}_$c "$(id L2x_${t}_$c)" 4 48G graph $W/stability.py $c $e
  allg="$allg:$(id L2x_${t}_$c)"
 done
done
submit L2p_pseudobulk "${allg#:}" 13 200G graph $W/pseudobulk.py
for c in Myeloid TNK BPlasma Stroma; do
 for e in PCA Harmony scVI reducedMNN; do
  submit L2m_${e}_$c "$(id L2p_pseudobulk)" 2 64G graph $W/markers.py $c $e
 done
done
