# Literal CoVarNet colocalization() and bvMoranI(); only function definitions are loaded, not the package-setup calls. usage: author_score.R AUTHOR_R MEMBERS NODES_TSV SECTION_DIR OUT
a<-commandArgs(TRUE);suppressPackageStartupMessages(library(dplyr));for(e in parse(a[1]))if(is.call(e)&&length(e)==3&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function')))eval(e);stopifnot(exists('colocalization'),exists('bvMoranI'));m<-read.delim(a[2]);nodes<-read.delim(a[3])[[1]]
x<-read.delim(gzfile(file.path(a[4],'means_abundance_PRIVATE.tsv.gz')),row.names=1,check.names=FALSE);xy<-as.matrix(read.delim(gzfile(file.path(a[4],'coordinates_PRIVATE.tsv.gz')),row.names=1))
stopifnot(identical(rownames(x),rownames(xy)),length(nodes)==133,all(nodes%in%colnames(x)),all(m$subCluster%in%nodes));x<-x[,sort(nodes)];ref<-list(filter=m[,c('cm','subCluster')])
c1<-colocalization(x,ref);set.seed(1);b1<-bvMoranI(xy,x,ref);r<-merge(setNames(c1,c('cm','colocalization')),setNames(b1,c('cm','aggregation')));stopifnot(nrow(r)==13,all(is.finite(as.matrix(r[,2:3]))))
write.table(data.frame(section=basename(a[4]),r),a[5],sep='\t',quote=FALSE,row.names=FALSE)
