suppressPackageStartupMessages({library(DESeq2);library(org.Rn.eg.db);library(limma);library(edgeR);library(fgsea);library(ggplot2)})
tab <- function(x,p) write.table(x,p,sep="\t",row.names=FALSE,quote=FALSE)
s <- read.delim("metadata_audit.tsv"); s$group <- factor(s$group,levels=c("IR-813","PSNPs")); rownames(s) <- s$column
x <- as.matrix(read.delim("inputs/counts.gz",row.names=1,check.names=FALSE))
stopifnot(identical(colnames(x),rownames(s)),all(is.finite(x)),all(x>=0 & x==floor(x)),!anyDuplicated(rownames(x)),!anyDuplicated(t(x),MARGIN=1),all(colSums(x)>0),all(table(s$group)==3))
m <- read.delim("inputs/original_complement.tsv")
# Matrix is symbol keyed. Resolve the two historical symbols with bidirectional annotation lookup.
m$matrix_symbol <- m$gene_symbol
m$matrix_symbol[m$gene_symbol=="Cd59b"] <- "Cd59"
m$matrix_symbol[m$gene_symbol=="Phb1"] <- "Phb"
alias <- AnnotationDbi::select(org.Rn.eg.db,keys=c("Cd59","Phb"),keytype="ALIAS",columns=c("ENSEMBL","SYMBOL","ENTREZID"))
stopifnot(nrow(alias)==2,all(alias$ENSEMBL==m$gene_id[match(alias$ALIAS,m$matrix_symbol)]),all(alias$SYMBOL==m$gene_symbol[match(alias$ALIAS,m$matrix_symbol)]))
m$method <- ifelse(m$gene_symbol==m$matrix_symbol,"exact rat symbol","unique historical alias checked against Ensembl ID")
stopifnot(all(m$matrix_symbol %in% rownames(x)),!anyDuplicated(m$matrix_symbol))
keep <- rowSums(x>=10)>=3
m$libraries_ge10 <- rowSums(x[m$matrix_symbol,]>=10);m$eligible <- m$libraries_ge10>=3
tab(m[,c("gene_id","gene_symbol","matrix_symbol","method","libraries_ge10","eligible")],"gene_mapping.tsv")
genes <- m$matrix_symbol[m$eligible]
d <- DESeqDataSetFromMatrix(x[keep,],s,~group)
d <- DESeq(d,sfType=if(any(rowSums(counts(d)>0)==6)) "ratio" else "poscounts",quiet=TRUE)
res <- as.data.frame(results(d,contrast=c("group","PSNPs","IR-813"),alpha=.05));res$matrix_symbol <- rownames(res)
tab(res,"genome_wide_DESeq2.tsv")
res2 <- cbind(m,res[match(m$matrix_symbol,res$matrix_symbol),1:6])
tab(res2,"gene_level_results.tsv")
L <- log2(counts(d,normalized=TRUE)+.5)
score <- colMeans(L[genes,,drop=FALSE]);treat <- s$group=="PSNPs"
delta <- function(y)mean(y[treat])-mean(y[!treat])
wt <- t.test(score[treat],score[!treat]); obs <- delta(score)
null <- combn(6,3,function(i)mean(score[i])-mean(score[-i]))
tab(data.frame(assigned_PSNPs=combn(s$column,3,paste,collapse=","),delta=null),"permutations.tsv")
tab(data.frame(s,raw_total=colSums(x),size_factor=sizeFactors(d),score),"sample_scores.tsv")
ranks <- res$stat; names(ranks) <- rownames(res); ranks <- ranks[is.finite(ranks)]
# Alphabetic deposited identifier breaks ties reproducibly in input order.
ranks <- ranks[order(-ranks,names(ranks),method="radix")]
set.seed(243612)
g <- as.data.frame(fgseaMultilevel(list(complement=genes),ranks,minSize=1,eps=0,nproc=1));g$leadingEdge <- paste(g$leadingEdge[[1]],collapse=",")
design <- model.matrix(~group,s)
v <- voom(calcNormFactors(DGEList(x[keep,])),design,plot=FALSE)
cam <- camera(v,list(complement=genes),design,contrast=2,inter.gene.cor=NA)
tab(data.frame(method=c("Welch score","Exact allocations, conditional","Preranked GSEA, NES","CAMERA, direction"),
estimate=c(obs,obs,g$NES,NA),direction=c(rep(if(obs>0)"Up" else "Down",2),if(g$NES>0)"Up" else "Down",cam$Direction),
lower=c(wt$conf.int[1],NA,NA,NA),upper=c(wt$conf.int[2],NA,NA,NA),p=c(wt$p.value,mean(abs(null)>=abs(obs)-1e-12),g$pval,cam$PValue),
detail=c(paste("Welch df",signif(wt$parameter,5)),"20 allocations",g$leadingEdge,paste("estimated correlation",signif(cam$Correlation,5)))),"gene_set_results.tsv")
loo <- data.frame(omitted=genes,delta=sapply(genes,function(i) delta(colMeans(L[setdiff(genes,i),,drop=FALSE]))))
tab(loo,"leave_one_gene_out.tsv")
p <- ggplot(data.frame(s,score),aes(group,score,color=group))+geom_point(position=position_jitter(width=.075,height=0,seed=5),size=3)+stat_summary(fun=mean,geom="crossbar",width=.46,color="black")+theme_classic(base_size=12)+guides(color="none")+labs(x=NULL,y="Mean log2(normalized count + 0.5)",title="Complement expression in rat microglia",subtitle=sprintf("%d eligible genes  |  24-hour exposure  |  3 libraries per group",length(genes)))
ggsave("figures/library_scores.pdf",p,width=5.5,height=4)
a <- subset(res2,eligible)
p <- ggplot(a,aes(reorder(gene_symbol,log2FoldChange),log2FoldChange))+geom_hline(yintercept=0,color="gray60")+geom_linerange(aes(ymin=log2FoldChange-1.96*lfcSE,ymax=log2FoldChange+1.96*lfcSE),color="#416678")+geom_point(color="#12546A")+coord_flip()+theme_classic(base_size=11)+labs(x=NULL,y="PSNPs vs IR-813, log2 fold change",title="Microglial response by complement gene",subtitle="DESeq2 estimates and nominal 95% Wald intervals")
ggsave("figures/gene_effects.pdf",p,width=6,height=5)
capture.output(sessionInfo(),file="sessionInfo.txt")
print(list(dim=dim(x),eligible=sum(keep),mapped=length(genes),same=sum(sign(a$log2FoldChange)==sign(a$log2FC_50nm)),loo=range(loo$delta),g=g,cam=cam))
