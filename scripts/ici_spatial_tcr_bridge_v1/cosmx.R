# Run with the directory of the original GEO per-FOV RDS files.
files=list.files(commandArgs(TRUE)[1],pattern="[.]rds$",full.names=TRUE)
genes=c("CXCL13","CXCL9","LAMP3","FOXP3","LAG3","PDCD1","HAVCR2","TIGIT","ENTPD1","TOX","IFIT1","IFIT2","IFIT3","MX1","RSAD2","OAS1")
for(i in seq_along(files)){
 a=readRDS(files[i])
 b=attr(a,"assays")[[1]]
 m=attr(b,"layers")[["counts"]]
 g=attr(attr(b,"features"),"dimnames")[[1]]
 d=attr(a,"meta.data")
 stopifnot(identical(attr(attr(b,"cells"),"dimnames")[[1]],rownames(d)),
           identical(attr(m,"Dim"),c(length(g),nrow(d))),!anyDuplicated(g))
 ix=attr(m,"i")+1L
 j=rep(seq_len(nrow(d)),diff(attr(m,"p")))
 x=attr(m,"x")
 stopifnot(all(x>=0),all(x==round(x)),all(as.numeric(rowsum(x,factor(j),reorder=FALSE))==d$nCount_Nanostring[unique(j)]))
 y=matrix(0L,nrow(d),length(genes),dimnames=list(NULL,genes))
 y[,!genes%in%g]=NA
 k=match(g[ix],genes)
 take=!is.na(k)&x>0
 y[cbind(j[take],k[take])]=1L
 write.table(data.frame(Barcode=d$Barcode,y),file="markers.tsv",sep="\t",append=i>1,col.names=i==1,row.names=FALSE,quote=FALSE)
}
print(length(files))
