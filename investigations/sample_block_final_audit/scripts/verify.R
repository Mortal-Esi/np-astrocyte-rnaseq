source("scripts/common.R")
m <- read.delim("model_comparison.tsv"); archived <- old("model_comparison")
for(k in c("A","B")){
 a <- archived[archived$model==c(A="group_only",B="blocked")[k],]
 b <- m[m$model==k,]
 for(j in c("rank","df","disp_median","SE_median","significant")) check(paste(k,j),b[[j]],a[[c(rank="rank",df="df",disp_median="median_dispersion",SE_median="median_SE",significant="discoveries")[j]]])
}
tests <- do.call(rbind,c(lapply(c("fit","scores","structure","order"),function(n)read.delim(file.path(cache,paste0(n,".tsv")))),checks))
put(tests,"reproduction_check.tsv")
stopifnot(setequal(tests$metric[!tests$pass],c("A log2","A padj")),all(tests$max_abs_delta[!tests$pass]<2e-6))
score <- read.delim("complement_score_comparison.tsv")
stopifnot(nrow(score)==54,nrow(read.delim("library_scores_by_model.tsv"))==192,
 nrow(read.delim("complement_gene_comparison.tsv"))==54,
 all(vapply(split(subset(score,matching=="fixed"&comparison=="difference")$estimate,subset(score,matching=="fixed"&comparison=="difference")$response),function(v)diff(range(v))<1e-12,logical(1))),
 all(file.info(list.files("figures",full.names=T))$size>1000))
