suppressPackageStartupMessages(library(DESeq2))
root=Sys.getenv("PROJECT",normalizePath("../.."))
full=readRDS(file.path(root,"results/deseq2/dds.rds"))
tx=readRDS(file.path(root,"results/tximport/txi.rds"))
s=as.data.frame(colData(full)); ids=rownames(full)
stopifnot(identical(colnames(full),colnames(tx$counts)))
cc=list(c("group_50D_vs_50A","group_500A_vs_50A"),"group_500D_vs_50A")
models=c("blocked","group_only",levels(s$replicate))
rows=list()
for(m in models){
 use=if(m %in% levels(s$replicate)) s$replicate!=m else rep(TRUE,nrow(s))
 ff=if(m=="group_only") ~group else ~replicate+group
 d=full
 if(m!="blocked"){
 x=tx
 for(k in c("counts","length","abundance")) x[[k]]=tx[[k]][ids,use,drop=FALSE]
 d=DESeq(DESeqDataSetFromTximport(x,droplevels(s[use,]),ff),quiet=TRUE)
 }
 a=results(d,contrast=cc,alpha=.05); if(m=="blocked") base=a
 rank=qr(model.matrix(ff,droplevels(s[use,])))$rank
 rows[[m]]=data.frame(model=m,n=sum(use),rank,df=sum(use)-rank,median_dispersion=median(dispersions(d),na.rm=T),median_SE=median(a$lfcSE,na.rm=T),median_abs_effect=median(abs(a$log2FoldChange),na.rm=T),effect_cor_blocked=cor(a$log2FoldChange,base$log2FoldChange,use="complete.obs"),discoveries=sum(a$padj<.05,na.rm=T))
 write.table(do.call(rbind,rows),"model_comparison.tsv",sep="\t",quote=F,row.names=F)
}
