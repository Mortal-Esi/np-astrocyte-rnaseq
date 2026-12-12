source("scripts/common.R")
x <- readRDS(file.path(cache,"score.rds")); s <- x$s; members <- x$targets
L <- log2(x$N+.5); orig <- subset(rd("results/sample_complement/match_membership.tsv"),fold=="full")
matched <- function(tab){
 tab <- subset(tab,is.finite(log2FoldChange)&is.finite(response500)&!is.na(symbol)&nzchar(symbol))
 ids <- tab$gene_id[order(tab$response500,tab$gene_id,method="radix")]
 stopifnot(all(members %in% ids))
 do.call(rbind,lapply(members,function(g){
  i <- match(g,ids)
  pool <- setdiff(ids[max(1,i-50):min(length(ids),i+50)],members)
  data.frame(target=g,neighbour=pool,weight=1/(length(members)*length(pool)))
 }))
}
maps <- lapply(x$out,matched)
archives <- rd("results/sample_complement/library_scores.tsv")
stopifnot(identical(archives$run,s$run),identical(maps$B$neighbour,orig$neighbour),identical(maps$B$target,orig$target))
check("rebuilt B neighbour weights",maps$B$weight,orig$weight)
maps <- c(list(original=orig[,c("target","neighbour","weight")]),maps)
w <- lapply(maps,function(m) {
 stopifnot(!any(m$neighbour %in% members),max(abs(tapply(m$weight,m$target,sum)-1/18))<1e-12)
 a <- numeric(nrow(L));names(a) <- rownames(L)
 tmp <- tapply(m$weight,m$neighbour,sum);a[names(tmp)] <- tmp;a
})
put(do.call(rbind,lapply(names(maps),function(k)data.frame(background=k,maps[[k]]))),"matching_weights_by_model.tsv")
wp <- lapply(combn(names(w),2,simplify=F),function(p){
 a <- w[[p[1]]];b <- w[[p[2]]];u <- a>0;v <- b>0
 data.frame(first=p[1],second=p[2],common=sum(u&v),union=sum(u|v),jaccard=sum(u&v)/sum(u|v),L1=sum(abs(a-b)),cosine=sum(a*b)/sqrt(sum(a*a)*sum(b*b)),effective_first=1/sum(a^2),effective_second=1/sum(b^2))
})
put(do.call(rbind,wp),"weight_similarity.tsv")
scores <- contrasts <- suff <- list()
for(k in names(x$forms)) for(mode in c("fixed","rebuilt")){
 nm <- if(mode=="fixed") "original" else k;weight <- w[[nm]]
 df <- data.frame(s[,1:7],model=k,matching=mode,complement=colMeans(L[members,]),background=drop(crossprod(weight,L)))
 df$excess <- df$complement-df$background
 scores[[length(scores)+1]] <- df
 if(k=="B" && mode=="rebuilt") for(j in c("complement","background","excess")) check(paste("32 libraries",j),df[[j]],archives[[j]])
 cells <- c("50D","50A","500D","500A")
 keep <- which(s$group %in% cells)
 dat <- droplevels(s[keep,]);X <- model.matrix(x$forms[[k]],dat)
 cell <- t(sapply(cells,function(g)colMeans(X[dat$group==g,,drop=F])))
 H <- rbind(change50=cell[1,]-cell[2,],change500=cell[3,]-cell[4,])
 H <- rbind(H,difference=H[1,]-H[2,]);q <- nrow(X)-ncol(X)
 stopifnot(q==c(A=12,B=9,C=6)[k],qr(X)$rank==ncol(X))
 for(response in c("complement","background","excess")){
  v <- df[[response]];fit <- lm.fit(X,v[keep]);sigma2 <- sum(fit$residuals^2)/q
  est <- drop(H%*%fit$coef);se <- sqrt(diag(H%*%solve(crossprod(X),t(H)))*sigma2)
  contrasts[[length(contrasts)+1]] <- data.frame(model=k,matching=mode,response,comparison=rownames(H),estimate=est,SE=se,df=q,lower=est-qt(.975,q)*se,upper=est+qt(.975,q)*se,nominal_p=2*pt(-abs(est/se),q),effective_background=1/sum(weight^2),distinct_background=sum(weight>0))
  for(j in levels(s$replicate)){
   ordered <- v[match(paste(cells,j),paste(s$group,s$replicate))]
   suff[[length(suff)+1]] <- data.frame(model=k,matching=mode,response,suffix=j,change50=ordered[1]-ordered[2],change500=ordered[3]-ordered[4],difference=ordered[1]-ordered[2]-ordered[3]+ordered[4])
  }
 }
}
sc <- do.call(rbind,scores);res <- do.call(rbind,contrasts);sl <- do.call(rbind,suff)
put(sc,"library_scores_by_model.tsv");put(res,"complement_score_comparison.tsv");put(sl,"suffix_contrasts.tsv")
arch <- rd("results/sample_complement/model_estimates.tsv");bl <- rd("results/sample_complement/block_estimates.tsv")
for(k in c("A","B")) for(j in c("complement","background","excess")){
 u <- subset(res,model==k & matching=="fixed"&response==j&comparison=="difference")
 a <- subset(arch,model==c(A="group_only",B="blocked")[k]&response==j)
 for(nm in c("estimate","SE","lower","upper")) check(paste(k,"score",j,nm),u[[nm]],a[[if(nm=="SE") "se" else nm]])
}
for(j in c("complement","background","excess")){
 u <- subset(sl,model=="B" & matching=="rebuilt" & response==j)
 check(paste("suffix contrasts",j),u$difference,bl[[j]][match(u$suffix,bl$replicate)])
}
put(do.call(rbind,checks),file.path(cache,"scores.tsv"))
library(ggplot2)
panel <- subset(res,comparison=="difference" & matching=="rebuilt")
p <- ggplot(panel,aes(model,estimate,ymin=lower,ymax=upper,color=response))+geom_hline(yintercept=0,linetype=2)+geom_pointrange()+facet_wrap(~response)+theme_bw()+guides(color="none")+labs(title="High-dose response difference by score",subtitle="Model-specific matching, conditional 95% t intervals",x="Design",y="50 nm change minus 500 nm change (log2-score units)")
ggsave("figures/complement_effects.pdf",p,width=8,height=4.5)
z <- subset(res,response=="excess"&comparison=="difference")
p <- ggplot(z,aes(model,estimate,ymin=lower,ymax=upper,color=matching,shape=matching))+geom_hline(yintercept=0,linetype=2)+geom_pointrange(position=position_dodge(width=.35))+scale_color_manual(values=c("#11627B","#A34219"))+theme_bw()+labs(title="Sensitivity to background reconstruction",subtitle="Conditional 95% t intervals",x="Design",y="Between-series excess (log2-score units)")
ggsave("figures/fixed_vs_rebuilt.pdf",p,width=7,height=4.5)
