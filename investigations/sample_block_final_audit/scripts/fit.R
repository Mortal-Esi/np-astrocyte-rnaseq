suppressPackageStartupMessages({library(DESeq2);library(tximport);library(clusterProfiler)})
source("scripts/common.R")
s <- read.csv(file.path(root,"samples.csv")); rownames(s) <- s$run
s$group <- factor(s$group,levels=c(paste0(50,LETTERS[1:4]),paste0(500,LETTERS[1:4])))
s$replicate <- factor(s$replicate); y <- as.integer(s$replicate)
m <- rd("results/block_validation/biosample_map.tsv"); v <- read.csv(file.path(root,"SraRunTable.csv"))
soft_file <- file.path(root,"investigations/sample_block_origin/sources/GSE256038_family.soft.gz")
if (!file.exists(soft_file)) soft_file <- file.path(root,"provenance/metadata/GSE256038.subset.soft.gz")
soft <- readLines(gzfile(soft_file))
titles <- setNames(sub("^!Sample_title = ","",grep("^!Sample_title =",soft,value=T)),sub("^.SAMPLE = ","",grep("^\\^SAMPLE =",soft,value=T)))
idcols <- list(s$gsm,s$run,m$SRR,m$GSM,m$BioSample,v$Run,v$BioSample,names(titles))
stopifnot(all(vapply(idcols,function(x)length(x)==32 && !anyNA(x) && !anyDuplicated(x),logical(1))),
 setequal(s$run,v$Run),setequal(s$run,m$SRR),setequal(names(titles),s$gsm))
m <- m[match(s$run,m$SRR),]; v <- v[match(s$run,v$Run),]
stopifnot(all(table(s$group,y)==1),all(s$gsm==m$GSM & s$gsm==v$Library.Name & m$BioSample==v$BioSample),
 all(titles[s$gsm]==m$submitted_title & titles[s$gsm]==sprintf("As-%s-%02d",s$group,y)),
 all(s$batch==paste0("b",sub("[A-D]$","",s$group))),all(s$dose_ugml==c(A=0,B=1,C=10,D=100)[sub("^[0-9]+","",s$group)]),
 all(s$size_nm==ifelse(s$dose_ugml==0,0,as.numeric(sub("^b","",s$batch)))))
expected <- ifelse(s$dose_ugml==0,"Control",sprintf("%d µg/ml %dnm polystyrene microspheres",s$dose_ugml,s$size_nm))
stopifnot(identical(v$treatment,expected))
put(data.frame(s,BioSample=m$BioSample,GEO_title=unname(titles[s$gsm]),SRA_treatment=v$treatment),"sample_order.tsv")
files <- setNames(file.path(root,"results/salmon",s$run,"quant.sf"),s$run)
map <- read.delim(file.path(cache,"tx2gene.tsv"))
tx <- tximport(files,type="salmon",tx2gene=map,ignoreTxVersion=TRUE,dropInfReps=TRUE)
saved <- readRDS(file.path(root,"results/tximport/txi.rds"))
for(k in c("counts","length","abundance")) {
 stopifnot(identical(dimnames(tx[[k]]),dimnames(saved[[k]])),identical(colnames(tx[[k]]),s$run))
 check(paste("tximport",k),tx[[k]],saved[[k]])
}
saved <- readRDS(file.path(root,"results/deseq2/dds.rds"))
for(k in names(s)) stopifnot(all(s[[k]]==as.character(colData(saved)[[k]])))
stopifnot(identical(colnames(saved),s$run))
for(series in c("b50","b500")) for(i in 2:4) s[[paste0(series,"s",i)]] <- as.integer(s$batch==series & y==i)
forms <- list(A=~group,B=~replicate+group,C=reformulate(c("group",tail(names(s),6))))
base <- DESeqDataSetFromTximport(tx,s,~group)
base <- base[rowSums(counts(base)>=10)>=4,]
ids <- rownames(base); stopifnot(identical(ids,rownames(saved)),length(ids)==16726)
ann <- rd("results/tximport/gene_annotation.tsv"); sym <- ann$gene_name[match(ids,ann$gene)]
sets <- rd("results/interaction/set_members.tsv")
historical <- rd("results/interaction/interaction_genes.tsv.gz")
stopifnot(identical(ids,historical$gene_id))
targeted <- rd("results/interaction/targeted_sets.tsv")
targets <- rd("results/amplitude/complement_genes.tsv")$gene_id
stopifnot(length(targets)==18,!anyDuplicated(targets),all(targets %in% ids))
contrast <- list(c("group_50D_vs_50A","group_500A_vs_50A"),"group_500D_vs_50A")
out <- enrich <- summary <- list()
for(k in names(forms)){
 message("Fitting ",k)
 d <- base; design(d) <- forms[[k]]; d <- DESeq(d,quiet=TRUE)
 X <- model.matrix(forms[[k]],s); rank <- qr(X)$rank
 stopifnot(rank==ncol(X),rank==c(A=8,B=11,C=14)[k])
 check(paste(k,"normalization vs archived B"),counts(d,normalized=T),counts(saved,normalized=T))
 r <- as.data.frame(results(d,contrast=contrast,alpha=.05)); 
 response <- results(d,contrast=c("group","500D","500A"))
 out[[k]] <- data.frame(model=k,gene_id=ids,symbol=sym,r,dispersion=dispersions(d),response500=response$log2FoldChange)
 sig <- !is.na(r$padj)&r$padj<.05
 statsum <- function(z,prefix) setNames(as.list(unname(quantile(z,c(0,.1,.25,.5,.75,.9,1),na.rm=T))),paste0(prefix,c("_min","_q10","_q25","_median","_q75","_q90","_max")))
 summary[[k]] <- data.frame(model=k,formula=deparse(forms[[k]]),coefficients=paste(resultsNames(d),collapse=" | "),rank,df=nrow(s)-rank,estimable=TRUE,genes=nrow(r),valid_p=sum(is.finite(r$pvalue)),BH_tested=sum(!is.na(r$padj)),significant=sum(sig),positive=sum(sig&r$log2FoldChange>0),statsum(dispersions(d),"disp"),statsum(r$lfcSE,"SE"))
 if(k=="B"){
  N <- counts(d,normalized=T); Z0 <- assay(vst(d,blind=TRUE))
  saveRDS(N,file.path(cache,"normalized.rds")); saveRDS(Z0,file.path(cache,"vst.rds"))
  stopifnot(setequal(targets,ids[sym %in% sets$values[sets$ind=="complement_activation"]]))
  check("normalized counts",N,counts(saved,normalized=T))
  check("blind VST",Z0,assay(vst(saved,blind=TRUE)))
  saveRDS(list(s=s,V=Z0,ab=tx$abundance,raw=tx$counts),file.path(cache,"structure.rds"))
 }
 ok <- which(is.finite(r$stat)&!is.na(sym)&nzchar(sym))
 ok <- ok[order(-abs(r$stat[ok]),ids[ok])];ok <- ok[!duplicated(sym[ok])]
 ranked <- sort(setNames(r$stat[ok],sym[ok]),decreasing=T)
 set.seed(20261113)
 g <- as.data.frame(GSEA(ranked,TERM2GENE=data.frame(term=sets$ind,gene=sets$values),minGSSize=4,maxGSSize=500,pvalueCutoff=1,eps=0,seed=TRUE,verbose=F))
 enrich[[k]] <- data.frame(model=k,g[,c("ID","setSize","NES","pvalue","p.adjust","core_enrichment")])
 if(k!="C"){
  lbl <- c(A="unblocked",B="full")[k]
  for(a in c("log2","padj")) check(paste(k,a),r[[c(log2="log2FoldChange",padj="padj")[a]]],historical[[paste0(lbl,"_",a)]])
  orig <- targeted[targeted$fit==lbl,];orig <- orig[match(g$ID,orig$pathway),]
  for(a in c("NES","pvalue","p.adjust")) check(paste(k,"GSEA",a),g[[a]],orig[[c(NES="NES",pvalue="pval",p.adjust="padj")[a]]])
 }
}
outs <- do.call(rbind,out); con <- gzfile("gene_models.tsv.gz","wt");put(outs,con);close(con)
put(outs[outs$gene_id %in% targets,],"complement_gene_comparison.tsv")
put(do.call(rbind,summary),"model_comparison.tsv");put(do.call(rbind,enrich),"complement_enrichment_comparison.tsv")
pairs <- lapply(combn(names(forms),2,simplify=F),function(p){
 a <- out[[p[1]]];b <- out[[p[2]]];u <- !is.na(a$padj)&a$padj<.05;v <- !is.na(b$padj)&b$padj<.05
 data.frame(first=p[1],second=p[2],pearson=cor(a$log2FoldChange,b$log2FoldChange,use="complete.obs"),spearman=cor(a$log2FoldChange,b$log2FoldChange,use="complete.obs",method="spearman"),overlap=sum(u&v),union=sum(u|v),shared_same_direction=sum(sign(a$log2FoldChange[u&v])==sign(b$log2FoldChange[u&v])),union_same_direction=sum(sign(a$log2FoldChange[u|v])==sign(b$log2FoldChange[u|v]),na.rm=T))
})
put(do.call(rbind,pairs),"pairwise_models.tsv")
put(do.call(rbind,checks),file.path(cache,"fit.tsv"))
saveRDS(list(s=s,N=N,out=out,forms=forms,targets=targets),file.path(cache,"score.rds"))
capture.output(sessionInfo(),file="R_session.txt")
