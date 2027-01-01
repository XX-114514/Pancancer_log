#!/bin/bash
# usage: O=RUN R=ROOT score.sh SECTION_DIR SCORE_DIR
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; d=$1; n=$(basename $d); M=$R/atlas31_v14_downstream_20261222/cluster/assemble/CM_members_after_author_network_filter.tsv; RS=$R/miniconda3/envs/scrna_r/bin/Rscript; l=$O/logs/score_$(basename $2)_$n.log
{ { [ -f $d/weights60_PRIVATE.tsv.gz ] || $RS $O/scripts/weights.R $d; } && $RS $O/scripts/author_score.R $O/scripts/CoVarNet_e59b3149.R $M $O/scripts/mid_partition.tsv $d $2/${n}_author.tsv && $R/miniconda3/envs/scanpy/bin/python $O/scripts/check_score.py $M $O/scripts/mid_partition.tsv $d $2/${n}_author.tsv $2/${n}_edges.tsv; } > $l 2>&1; r=$?; echo "$(date -Is) SCORE $(basename $2) $n rc=$r" >> $O/logs/queue.log
