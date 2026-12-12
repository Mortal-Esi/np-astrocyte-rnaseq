suppressPackageStartupMessages(library(DESeq2))
root=Sys.getenv("PROJECT",normalizePath("../.."))
q=read.delim("qc_metrics.tsv");s=read.csv(file.path(root,"samples.csv"));stopifnot(identical(s$run,q$run))
g=factor(q$group);b=factor(q$suffix);series=factor(s$batch);dose=factor(s$dose_ugml)
tab=function(x,f)write.table(x,f,sep="\t",quote=F,row.names=F)
metrics=q[,4:ncol(q)];metrics=metrics[,sapply(metrics,sd)>0]
fit=function(x,name){
 y=as.numeric(x); formulas=list(suffix=c("g","g+b"),group=c("b","b+g"),series=c("b+dose","b+dose+series"),dose=c("b+series","b+series+dose"))
 do.call(rbind,lapply(names(formulas),function(term){
  fs=formulas[[term]];a=lm(as.formula(paste("y~",fs[1])));z=lm(as.formula(paste("y~",fs[2])));p=anova(a,z)[2,"Pr(>F)"]
  ci=confint(z);pick=match("brep4",rownames(ci)); has=term=="suffix"
  data.frame(metric=name,test=term,partial_R2=1-deviance(z)/deviance(a),p=p,rep4_minus_rep1=if(has)coef(z)[pick] else NA,low=if(has)ci[pick,1] else NA,high=if(has)ci[pick,2] else NA)
 }))}
summ=function(m,file){a=do.call(rbind,lapply(names(m),function(k)fit(m[[k]],k)));a$BH=p.adjust(a$p,"BH");tab(a,file)}
summ(metrics,"qc_tests.tsv")
figure=function(n,f,w,h){for(ext in c("png","pdf")){file=paste0("figures/",n,".",ext)
 if(ext=="pdf")pdf(file,w,h) else png(file,w,h,units="in",res=250);f();dev.off()}}
labels=paste(g,as.integer(b),sep="-");cols=c("#0072B2","#D55E00","#009E73","#CC79A7")
figure("qc_heatmap",function()heatmap(t(scale(metrics)),labCol=labels,scale="none",margins=c(7,10),main="Standardized library QC"),10,7)
figure("qc_pca",function(){p=prcomp(metrics,scale.=TRUE);plot(p$x[,1:2],col=cols[b],pch=19);text(p$x[,1:2],labels,pos=3,cex=.65);legend("bottomright",legend=levels(b),col=cols,pch=19)},8,6)
figure("qc_distributions",function(){par(mfrow=c(3,4),mar=c(3,3,2,1));for(k in names(metrics)){boxplot(metrics[[k]]~b,main=k,col=cols,cex.main=.8);stripchart(metrics[[k]]~b,vertical=T,add=T,pch=16,cex=.5)}},12,8)
d=readRDS(file.path(root,"results/deseq2/dds.rds"));X=log2(counts(d,normalized=T)+.5);stopifnot(identical(colnames(X),q$run))
ann=read.delim(file.path(root,"results/tximport/gene_annotation.tsv"));genes=ann$gene_name[match(rownames(X),ann$gene)]
ss=read.delim(file.path(root,"data/marker_sources/sets_source.tsv"));sets=split(ss$symbol[ss$origin=="external"],ss$set[ss$origin=="external"])
sets=c(sets,list(cycle=c("Mki67","Top2a","Pcna","Mcm2","Cdk1"),progenitor=c("Nes","Sox2","Pax6"),stress=c("Atf3","Ddit3","Hspa1a","Hmox1"),Xist="Xist",Y=c("Ddx3y","Eif2s3y","Kdm5d","Uty"),ribosomal=grep("^Rp[ls][0-9]+[alx]?$",genes,value=T),mitochondrial=grep("^mt-",genes,ignore.case=T,value=T)))
scores=list();members=list()
for(k in names(sets)){i=which(toupper(genes) %in% toupper(sets[[k]]) & rowSds(X)>0);members[[k]]=data.frame(set=k,genes=paste(genes[i],collapse=","),n=length(i));if(length(i))scores[[k]]=colMeans(t(scale(t(X[i,,drop=F]))))}
tab(do.call(rbind,members),"signature_members.tsv");tab(data.frame(run=q$run,scores),"signature_scores.tsv");summ(scores,"signature_tests.tsv")
