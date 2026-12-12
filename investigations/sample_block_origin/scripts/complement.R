root=Sys.getenv("PROJECT",normalizePath("../.."))
s=read.delim(file.path(root,"results/sample_complement/library_scores.tsv"))
s=subset(s,dose_ugml %in% c(0,100))
s$series=as.numeric(s$batch=="b50");s$high=as.numeric(s$dose_ugml==100)
out=list()
for(k in c("group_only","blocked",unique(s$replicate))){
 use=s[s$replicate!=k,,drop=F];f=if(k=="group_only")excess~series*high else excess~series*high+factor(replicate)
 m=lm(f,use);j="series:high";ci=confint(m)[j,]
 out[[k]]=data.frame(fit=k,estimate=coef(m)[j],se=summary(m)$coef[j,2],lower=ci[1],upper=ci[2],df=df.residual(m))
}
write.table(do.call(rbind,out),"library_contrast.tsv",row.names=F,quote=F,sep="\t")
