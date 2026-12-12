source("scripts/common.R")
x <- readRDS(file.path(cache,"structure.rds")); s <- x$s
y <- as.integer(s$replicate); folds <- split(seq_along(y),s$group)
center <- function(X,indices){
 D <- X
 for(i in indices) D[,i] <- X[,i,drop=FALSE]-rowMeans(X[,i,drop=FALSE])
 D
}
Z <- center(x$V,folds)
saveRDS(Z,file.path(cache,"residual.rds"))
K <- crossprod(Z); R <- cor(Z); E <- as.matrix(dist(t(Z)))
ij <- which(upper.tri(R)&outer(s$group,s$group,"!="),arr.ind=T)
set.seed(256038)
Y <- replicate(10000,{v <- y; for(i in folds) v[i] <- sample(y[i]); v})
Y <- cbind(y,Y)
same <- (Y[ij[,1],]==Y[ij[,2],])*1
gap <- function(M) drop(M[ij]%*%same)/colSums(same)-drop(M[ij]%*%(1-same))/colSums(1-same)
frac <- (sum(diag(K))+2*drop(K[ij]%*%same))/(8*sum(diag(K)))
# Direct projection and pairwise quantities for the observed labels.
direct <- sum(vapply(1:4,function(i)8*sum(rowMeans(Z[,y==i])^2),numeric(1)))/sum(Z^2)
check("observed suffix projection vs Gram statistic",direct,frac[1])
r <- gap(R); distance <- -gap(E)
pred <- matrix(0L,length(y),1001)
T <- log2(x$ab+.5); selectors <- list()
for(test in folds){
 train <- setdiff(seq_along(y),test)
 D <- center(T[,train],split(seq_along(train),droplevels(s$group[train])))
 eligible <- which(rowSums(x$raw[,train]>=10)>=4)
 variance <- rowSums(D[eligible,,drop=F]^2) # centered residuals have zero row mean
 keep <- eligible[head(order(variance,decreasing=T),500)]
 selectors[[length(selectors)+1]] <- data.frame(held_out=s$group[test[1]],gene=rownames(T)[keep],rank=seq_along(keep))
 A <- D[keep,,drop=F]; B <- T[keep,test]-rowMeans(T[keep,test])
 U <- crossprod(A); W <- crossprod(A,B)
 for(j in seq_len(ncol(pred))){
 H <- outer(Y[train,j],1:4,"==")/7
 squared <- colSums(H*(U%*%H))-2*crossprod(H,W)
 pred[test,j] <- apply(squared,2,which.min)
 }
}
acc <- colMeans(pred==Y[,seq_len(ncol(pred))]); prediction <- data.frame(run=s$run,group=s$group,truth=y,prediction=pred[,1])
put(prediction,"prediction.tsv"); put(do.call(rbind,selectors),"prediction_features.tsv")
distributions <- list(frac=frac,r=r,distance=distance,accuracy=acc)
null <- data.frame(draw=1:10000,all_frac=frac[-1],all_r=r[-1],all_distance=distance[-1],accuracy=c(acc[-1],rep(NA_real_,9000)))
con <- gzfile("restricted_nulls.tsv.gz","wt");put(null,con);close(con)
prior <- old("statistical_results"); prevnull <- old("permutation_nulls")
stats <- lapply(names(distributions),function(k){
 v <- distributions[[k]]; ref <- subset(prior,statistic==k & subset %in% c("all","LOGO"))
 p <- (1+sum(v[-1]>=v[1]-1e-12))/length(v)
 check(paste(k,"observed"),v[1],ref$observed);check(paste(k,"empirical P"),p,ref$p)
 col <- if(k=="accuracy") k else paste0("all_",k)
 check(paste(k,"null draw by draw"),v[-1],head(prevnull[[col]],length(v)-1))
 data.frame(statistic=k,observed=v[1],draws=length(v)-1,exceed=sum(v[-1]>=v[1]-1e-12),p=p,nullmean=mean(v[-1]),null025=quantile(v[-1],.025),null975=quantile(v[-1],.975))
})
put(do.call(rbind,stats),"structure_statistics.tsv")
a <- old("held_out_predictions"); stopifnot(identical(a$run,s$run));check("all held-out predictions",prediction$prediction,a$prediction)
ar <- old("residual_correlations"); stopifnot(identical(ar$run,s$run),identical(names(ar)[-1],s$run))
check("residual correlations",R,as.matrix(ar[,-1]))
put(data.frame(run=s$run,R,check.names=F),"residual_correlations.tsv")
cent <- function(series) sapply(1:4,function(j)rowMeans(Z[,y==j & s$batch==series,drop=FALSE]))
sim <- cor(cent("b50"),cent("b500"))
perms <- expand.grid(rep(list(1:4),4)); perms <- perms[apply(perms,1,anyDuplicated)==0,]
align <- data.frame(alignment=apply(perms,1,paste,collapse="-"),mean_correlation=apply(perms,1,function(j)mean(sim[cbind(1:4,j)])))
align <- align[order(-align$mean_correlation),];align$rank <- seq_len(nrow(align));align$identity <- align$alignment=="1-2-3-4"
exact <- mean(align$mean_correlation>=align$mean_correlation[align$identity]-1e-12)
prioralign <- old("cross_series_alignments")
check("all 24 alignments",align$mean_correlation,prioralign$mean_correlation[match(align$alignment,prioralign$alignment)])
put(align,"alignments.tsv");put(data.frame(identity_correlation=align$mean_correlation[align$identity],p_exact=exact),"alignment_test.tsv")
pal <- c("#0072B2","#D55E00","#009E73","#A7467C"); pcs <- prcomp(t(Z))
xy <- data.frame(pcs$x[,1:2],exposure=s$group,suffix=s$replicate,run=s$run)
put(xy,"residual_pca.tsv")
library(ggplot2)
plot1 <- ggplot(xy,aes(PC1,PC2,color=suffix,label=exposure))+geom_point(size=3)+ggrepel::geom_text_repel(seed=226,max.overlaps=Inf,size=3)+scale_color_manual(values=pal)+theme_bw()+labs(title="Expression after removing exposure-group means",x=sprintf("PC1 (%.1f%%)",100*summary(pcs)$importance[2,1]),y=sprintf("PC2 (%.1f%%)",100*summary(pcs)$importance[2,2]))
ggsave("figures/residual_pca.pdf",plot1,width=8,height=6)
labels <- paste0(s$group,"-",sprintf("%02d",y)); pdf("figures/residual_correlations.pdf",9,9)
heatmap(R,Rowv=NA,Colv=NA,scale="none",labRow=labels,labCol=labels,margins=c(7,7),breaks=seq(-1,1,length.out=102),col=colorRampPalette(c("#2F638F","white","#963E41"))(101),main="Residual Pearson correlation (blue -1, white 0, red +1)")
dev.off()
pdf("figures/prediction_null.pdf",7,4.5);hist(acc[-1]*32,breaks=seq(-.5,32.5),xlim=c(0,32),main="Held-out suffix prediction",xlab="Correct assignments across 32 libraries",ylab="Permutation count",col="#9CBCC9",border="white");abline(v=acc[1]*32,col=pal[2],lwd=2);legend("topright","Observed",col=pal[2],lwd=2,bty="n");dev.off()
pdf("figures/alignments.pdf",8,5);par(mar=c(6,4,3,1));barplot(align$mean_correlation,names.arg=align$alignment,las=2,col=ifelse(align$identity,pal[2],"#9CBCC9"),border=NA,ylab="Mean centroid correlation",main="All 24 relative suffix assignments");abline(h=0);dev.off()
put(do.call(rbind,checks),file.path(cache,"structure.tsv"))
