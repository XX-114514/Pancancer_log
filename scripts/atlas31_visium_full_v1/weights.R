# author neighbour weights: 60 NN, inverse square distance, row standardised. usage: weights.R OUTDIR...
suppressPackageStartupMessages({library(spdep);library(sp)})
for(o in commandArgs(TRUE)){c<-as.matrix(read.delim(gzfile(file.path(o,'coordinates_PRIVATE.tsv.gz')),row.names=1));if(grepl('/sim/',o))c<-c[1:1000,];stopifnot(nrow(c)>60,!anyDuplicated(data.frame(c)))
nb<-knn2nb(knearneigh(c,k=60));w<-nb2listwdist(nb,SpatialPoints(c),type='idw',style='W',alpha=2);p<-do.call(rbind,lapply(seq_along(w$neighbours),function(i)data.frame(i=i,j=w$neighbours[[i]],weight=w$weights[[i]])));write.table(p,gzfile(file.path(o,'weights60_PRIVATE.tsv.gz')),sep='\t',quote=FALSE,row.names=FALSE)}
