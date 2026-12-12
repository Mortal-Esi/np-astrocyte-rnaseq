suppressPackageStartupMessages(library(DESeq2))
root=Sys.getenv("PROJECT",normalizePath("../.."))
d=readRDS(file.path(root,"results/deseq2/dds.rds"));X=assay(vst(d,blind=T));g=factor(d$group)
Z=t(qr.resid(qr(model.matrix(~g)),t(X)))
a=as.integer(d$replicate);s=d$batch=="b50"
cent=function(use)sapply(1:4,function(i)rowMeans(Z[,use & a==i,drop=F]))
K=cor(cent(s),cent(!s));grid=as.matrix(expand.grid(rep(list(1:4),4)))
grid=grid[apply(grid,1,function(x)length(unique(x))==4),]
v=apply(grid,1,function(i)mean(K[cbind(1:4,i)]))
write.table(data.frame(alignment=apply(grid,1,paste,collapse="-"),mean_correlation=v),"cross_series_alignments.tsv",sep="\t",quote=F,row.names=F)
