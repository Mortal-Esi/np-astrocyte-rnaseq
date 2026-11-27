# Run from the project root after step 22: Rscript --vanilla scripts/24_sample_complement.R
suppressPackageStartupMessages(library(DESeq2))
out <- "results/sample_complement"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
save_table <- function(x, name) write.table(x, file.path(out, paste0(name,".tsv")),
                                            sep="\t", quote=FALSE, row.names=FALSE)
dds <- readRDS("results/deseq2/dds.rds")
s <- read.csv("samples.csv")
s <- s[match(colnames(dds), s$run), ]
stopifnot(identical(s$run, colnames(dds)), all(s$group == dds$group),
          all(s$replicate == dds$replicate), all(table(s$group,s$replicate)==1))
ann <- read.delim("results/tximport/gene_annotation.tsv")
members <- read.delim("results/amplitude/complement_genes.tsv")$gene_id
res <- results(dds, contrast=c("group","500D","500A"))
interaction <- results(dds, contrast=list(c("group_50D_vs_50A","group_500A_vs_50A"),
                                          "group_500D_vs_50A"))
symbol <- ann$gene_name[match(rownames(dds), ann$gene)]
ok <- is.finite(res$log2FoldChange) & is.finite(interaction$log2FoldChange) &
      !is.na(symbol) & nzchar(symbol)
L <- log2(counts(dds, normalized=TRUE)[ok,,drop=FALSE]+0.5)
stopifnot(length(members)==18, !anyDuplicated(members), all(members %in% rownames(L)))
neighbours <- function(effect, fold) {
  ids <- rownames(L)[order(effect, rownames(L), method="radix")]
  do.call(rbind, lapply(members, function(id) {
    j <- match(id,ids)
    pool <- setdiff(ids[seq(max(1,j-50), min(length(ids),j+50))],members)
    stopifnot(length(pool)>0)
    data.frame(fold=fold, target=id, neighbour=pool, weight=1/(length(members)*length(pool)))
  }))
}
score <- function(map) {
  w <- tapply(map$weight, map$neighbour, sum)
  stopifnot(abs(sum(w)-1)<1e-12)
  bg <- drop(crossprod(as.numeric(w),L[names(w),,drop=FALSE]))
  comp <- colMeans(L[members,,drop=FALSE])
  data.frame(s, complement=comp, background=bg, excess=comp-bg)
}
maps <- list(full=neighbours(res$log2FoldChange[ok],"full"))
scores <- score(maps$full)
save_table(scores, "library_scores")
groups <- c("50D","50A","500D","500A")
signs <- c(1,-1,-1,1)
high <- subset(scores, group %in% groups)
high$group <- factor(high$group, levels=groups)
block_effect <- function(dat, column) sum(signs * dat[[column]][match(groups,dat$group)])
models <- list()
byblock <- list()
for (response in c("excess","complement","background")) {
  y <- high[[response]]
  for (model in c("group_only","blocked")) {
    fit <- if (model=="blocked") lm(y ~ 0+group+replicate, data=high) else lm(y ~ 0+group,data=high)
    k <- setNames(numeric(length(coef(fit))), names(coef(fit)))
    k[paste0("group",groups)] <- signs
    est <- sum(k*coef(fit))
    se <- sqrt(drop(t(k)%*%vcov(fit)%*%k))
    df <- df.residual(fit)
    models[[length(models)+1]] <- data.frame(response,model,estimate=est,se,df,
                       lower=est-qt(.975,df)*se,upper=est+qt(.975,df)*se)
  }
  b <- vapply(split(high,high$replicate),block_effect,numeric(1),column=response)
  byblock[[response]] <- b
  se <- sd(b)/sqrt(length(b)); df <- length(b)-1
  models[[length(models)+1]] <- data.frame(response,model="block_contrasts",estimate=mean(b),se,df,
                              lower=mean(b)-qt(.975,df)*se,upper=mean(b)+qt(.975,df)*se)
}
block <- data.frame(replicate=names(byblock$excess),as.data.frame(byblock))
for (i in seq_len(nrow(block))) {
  hold <- block$replicate[i]
  train <- s$replicate != hold
  rank_effect <- rowMeans(L[,train & s$group=="500D",drop=FALSE]) -
                 rowMeans(L[,train & s$group=="500A",drop=FALSE])
  maps[[hold]] <- neighbours(rank_effect,hold)
  sc <- score(maps[[hold]])
  block$heldout_excess[i] <- block_effect(sc[sc$replicate==hold,],"excess")
}
estimates <- do.call(rbind,models)
stopifnot(all(is.finite(as.matrix(estimates[,3:7]))),
          max(abs(estimates$estimate[estimates$response=="excess"]-mean(block$excess)))<1e-10)
save_table(estimates,"model_estimates")
save_table(block,"block_estimates")
save_table(do.call(rbind,maps),"match_membership")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
print(estimates); print(block)
