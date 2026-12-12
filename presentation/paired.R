args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
g <- read.delim(args[[1]])
g <- g[g$eligible, ]
g <- g[order(g$log2FC_50nm), ]
pdf(args[[2]], width=6.9, height=5.65, useDingbats=FALSE)
par(mar=c(4.3,4.2,2.4,.8), family="Helvetica", las=1)
i <- seq_len(nrow(g))
plot(NA, xlim=c(-1.9,4.6), ylim=c(.5,16.5), xlab="Change from study-specific control (log2 fold change)", ylab="", axes=FALSE)
abline(h=i,col="#ebeeee")
abline(v=0,col="#52616b",lty=3)
segments(g$log2FC_50nm,i,g$log2FoldChange,i,col="#9faeaf",lwd=1.5)
points(g$log2FC_50nm,i,pch=16,col="#155678",cex=1.02)
points(g$log2FoldChange,i,pch=17,col="#ae5430",cex=1.05)
axis(1,at=-1:4);axis(2,at=i,labels=g$gene_symbol,tick=FALSE,cex.axis=.88)
legend("top",inset=c(0,-.105), xpd=NA, horiz=TRUE, bty="n",cex=.91,
       legend=c("Astrocytes, 50 nm","Microglia, 30-50 nm"),pch=c(16,17),col=c("#155678","#ae5430"))
invisible(dev.off())
