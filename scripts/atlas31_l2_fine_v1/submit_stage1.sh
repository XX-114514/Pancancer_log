source ${PANCANCER_DATA4}/atlas31_l2_fine_20261219/common.sh
submit L2x_extract none 13 250G graph $W/extract.py
ex=$(cat $W/logs/L2x_extract.id)
for c in Myeloid TNK BPlasma Stroma; do
 submit L2x_pca_$c $ex 8 160G graph $W/pca.py $c
 p=$(cat $W/logs/L2x_pca_$c.id)
 submit L2x_hm_$c $p 12 160G graph $W/embed.py $c Harmony
 submit L2x_vi_$c $p 10 200G deep_gpu $W/embed.py $c scVI
 submit L2x_mnn_$c $p 4 200G R $W/mnn.R $W/$c
 submit L2x_gPCA_$c $p 6 200G graph $W/cluster.py $c PCA
 submit L2x_gHM_$c $(cat $W/logs/L2x_hm_$c.id) 6 200G graph $W/cluster.py $c Harmony
 submit L2x_gVI_$c $(cat $W/logs/L2x_vi_$c.id) 6 200G graph $W/cluster.py $c scVI
 submit L2x_gMNN_$c $(cat $W/logs/L2x_mnn_$c.id) 6 200G graph $W/cluster.py $c reducedMNN
done
