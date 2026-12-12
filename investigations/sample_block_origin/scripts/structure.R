suppressPackageStartupMessages(library(DESeq2))
root=Sys.getenv("PROJECT",normalizePath("../.."))
tab=function(x,file)write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
plotboth=function(name,fun,w=8,h=6){for(ext in c("pdf","png")){
 file=file.path("figures",paste0(name,".",ext))
 if(ext=="pdf")pdf(file,w,h) else png(file,w,h,units="in",res=250)
 fun();dev.off()}}
d=readRDS(file.path(root,"results/deseq2/dds.rds"))
s=as.data.frame(colData(d)); grp=factor(s$group); y=as.integer(factor(s$replicate)); n=length(y)
stopifnot(all(table(grp,y)==1))
center=function(x,g)t(qr.resid(qr(model.matrix(~0+g)),t(x)))
X=assay(vst(d,blind=TRUE)); Z=center(X,grp)
colors=c("#0072B2","#D55E00","#009E73","#CC79A7")
v=order(rowVars(Z),decreasing=TRUE)
sets=list(all=seq_len(nrow(Z)),top500=v[1:500],top1000=v[1:1000],abundant=which(rowMeans(counts(d,normalized=T))>=quantile(rowMeans(counts(d,normalized=T)),.75)))
set.seed(256038);B=10000
Y=replicate(B,{z=y;for(i in split(seq_len(n),grp))z[i]=sample(y[i]);z})
Y=cbind(y,Y);ij=which(upper.tri(matrix(0,n,n)) & outer(grp,grp,"!="),arr.ind=T)
same=Y[ij[,1],]==Y[ij[,2],]
S=matrix(0,nrow(ij),ncol(Y));S[same]=1
nulls=list(); ans=list();influence=list()
for(k in names(sets)){
 z=Z[sets[[k]],,drop=F];K=crossprod(z);vK=sum(diag(K))
 # Each suffix occurs eight times. Within-group cross terms never share a suffix.
 frac=(vK+2*drop(K[ij]%*%S))/(8*vK)
 gap=function(D){w=D[ij];drop(w%*%(1-S))/colSums(1-S)-drop(w%*%S)/colSums(S)}
 distance=gap(as.matrix(dist(t(z))));r=gap(-cor(z))
 for(nm in c("frac","distance","r")){
 a=get(nm);nulls[[paste(k,nm,sep="_")]]=a[-1]
 ans[[length(ans)+1]]=data.frame(subset=k,genes=nrow(z),statistic=nm,observed=a[1],null_mean=mean(a[-1]),null025=quantile(a[-1],.025),null975=quantile(a[-1],.975),p=(1+sum(a[-1]>=a[1]-1e-12))/(B+1))
 }
 for(i in seq_len(n)){g=droplevels(grp[-i]); zz=X[sets[[k]],-i,drop=F]
  influence[[length(influence)+1]]=data.frame(subset=k,omitted=colnames(X)[i],partial_R2=1-sum(qr.resid(qr(model.matrix(~g+factor(y[-i]))),t(zz))^2)/sum(center(zz,g)^2))}
 if(k=="all"){
 pc=prcomp(t(z));lab=paste(s$group,y,sep="-");tab(data.frame(run=colnames(z),label=lab,pc$x[,1:5]),"residual_pc.tsv")
 plotboth("residual_structure",function(){par(mfrow=c(1,2));plot(pc$x[,1:2],col=colors[y],pch=19,xlab="Residual PC1",ylab="Residual PC2");legend("topright",legend=paste("Suffix",1:4),col=colors,pch=19,cex=.8);plot(hclust(dist(t(z)),method="average"),labels=lab,cex=.55,main="Average linkage",xlab="",sub="")},11,5)
 tab(data.frame(run=colnames(z),cor(z),check.names=F),"residual_correlations.tsv")
 }}
tab(do.call(rbind,influence),"sample_influence.tsv")
# Fixed library-local transform. Training-only expression filter and top variance.
tx=readRDS(file.path(root,"results/tximport/txi.rds"));T=log2(tx$abundance+.5)
stopifnot(identical(colnames(T),colnames(X)))
pred=matrix(0,n,1001); NN=Y[,1:1001]
for(test in split(seq_len(n),grp)){
 tr=setdiff(seq_len(n),test);A=center(T[,tr],droplevels(grp[tr])); eligible=rowSums(tx$counts[,tr]>=10)>=4
 sel=head(order(replace(rowVars(A),!eligible,-Inf),decreasing=TRUE),500)
 train=A[sel,]; testx=T[sel,test]-rowMeans(T[sel,test])
 K=crossprod(train);KT=crossprod(testx,train)
 for(b in seq_len(ncol(NN))){
 H=model.matrix(~0+factor(NN[tr,b]))/7
 score=sweep(2*KT%*%H,2,colSums(H*(K%*%H)),"-")
 pred[test,b]=max.col(score,ties.method="first")
 }}
acc=colMeans(pred==NN);nulls$accuracy=c(acc[-1],rep(NA,B-1000))
ans[[length(ans)+1]]=data.frame(subset="LOGO",genes=500,statistic="accuracy",observed=acc[1],null_mean=mean(acc[-1]),null025=quantile(acc[-1],.025),null975=quantile(acc[-1],.975),p=(1+sum(acc[-1]>=acc[1]))/1001)
tab(data.frame(run=colnames(X),held_out=grp,truth=y,prediction=pred[,1]),"held_out_predictions.tsv")
tab(as.data.frame(table(truth=y,pred=pred[,1])),"confusion.tsv")
tab(aggregate(list(accuracy=y==pred[,1]),list(held_out=grp),mean),"fold_accuracy.tsv")
tab(as.data.frame(nulls),"permutation_nulls.tsv");tab(do.call(rbind,ans),"statistical_results.tsv")
capture.output(sessionInfo(),file="R_environment.txt")
