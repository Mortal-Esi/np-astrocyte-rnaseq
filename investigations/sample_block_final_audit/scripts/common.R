root <- normalizePath(Sys.getenv("PROJECT",normalizePath("../..")))
cache <- Sys.getenv("AUDIT_CACHE")
stopifnot(dir.exists(cache))
rd <- function(p,...) read.delim(file.path(root,p),check.names=FALSE,...)
old <- function(p) rd(file.path("investigations/sample_block_origin",paste0(p,".tsv")))
put <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
checks <- list()
check <- function(metric,new,archive,tol=1e-8) {
 stopifnot(length(new)==length(archive),identical(is.na(as.numeric(new)),is.na(as.numeric(archive))))
 a <- as.numeric(archive); b <- as.numeric(new); i <- which(is.finite(a)&is.finite(b))
 stopifnot(length(i)>0)
 j <- i[which.max(abs(b[i]-a[i]))]; nz <- i[a[i]!=0]
 checks[[length(checks)+1]] <<- data.frame(metric,n_compared=length(i),reference_at_max=a[j],audit_at_max=b[j],
 max_abs_delta=abs(b[j]-a[j]),max_relative_delta=if(length(nz)) max(abs((b[nz]-a[nz])/a[nz])) else NA,
 abs_tolerance=tol,pass=all(abs(b[i]-a[i])<=tol))
}
