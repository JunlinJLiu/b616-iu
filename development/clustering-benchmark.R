# Compare installed b616 releases. Use an isolated 0.4.1 library on R_LIBS
# and set B616_LIB040 to the directory containing installed 0.4.0.
# Start each timing pass in a new R process, with argument A or B.
# Load the archived 0.4.0 namespace first. Retain the two original closures
# and their helper environment, then load the new installed package normally.
oldlib <- Sys.getenv("B616_LIB040")
stopifnot(dir.exists(oldlib),!isNamespaceLoaded("b616"))
old <- loadNamespace("b616",lib.loc=oldlib)
stopifnot(as.character(getNamespaceVersion(old))=="0.4.0")
old_k <- get("kmeans_fit",old)
old_a <- get("agglomerate",old)
# Resolve the original validation helpers before unloading that version.
invisible(old_k(matrix(1),matrix(1)))
invisible(old_a(matrix(c(0,1,1,0),2)))
unloadNamespace("b616")
library(b616)
stopifnot(packageVersion("b616")=="0.4.1", !identical(old,asNamespace("b616")))

pass <- commandArgs(trailingOnly=TRUE)[1L]
stopifnot(pass %in% c("A","B"),capabilities("profmem"),requireNamespace("microbenchmark"))
set.seed(907)
X <- matrix(runif(900*5,-1,1),900,5,dimnames=list(NULL,paste0("x",1:5)))[1:600,]
set.seed(904)
larger <- matrix(runif(3000*8,-1,1),3000,8)
profile <- function(fn) {
  f <- tempfile()
  on.exit(unlink(f))
  Rprofmem(f,threshold=0)
  tryCatch(invisible(fn()),finally=Rprofmem(NULL))
  x <- grep("^[0-9]+ ",readLines(f,warn=FALSE),value=TRUE)
  sum(as.numeric(sub(" .*","",x)))
}
timed <- function(id,fn,times) {
  set.seed(1616L+match(pass,c("A","B"))+sum(utf8ToInt(id)))
  lapply(fn,function(f) {invisible(f());invisible(f());NULL})
  invisible(gc())
  jobs <- lapply(seq_along(fn),function(i)bquote(fn[[.(i)]]()))
  names(jobs) <- names(fn)
  run <- microbenchmark::microbenchmark(list=jobs,times=times,control=list(order="random",warmup=10L))
  raw <- data.frame(pass=pass,id=id,arm=as.character(run$expr),ms=run$time/1e6)
  mem <- do.call(rbind,lapply(names(fn),function(k) data.frame(pass=pass,id=id,arm=k,
      bytes=replicate(3,profile(fn[[k]])))))
  print(aggregate(ms~id+arm,raw,median))
  list(raw=raw,mem=mem)
}
lloyd <- function(id,x,k,n,include_ref=TRUE) {
  ctr <- x[seq_len(k),,drop=FALSE]
  ref <- function() stats::kmeans(x,ctr,iter.max=100L,algorithm="Lloyd")
  a <- function() old_k(x,ctr)
  b <- function() b616::kmeans_fit(x,ctr)
  z <- b()
  stopifnot(identical(a(),z),z$status=="converged")
  message(id," iterations ",z$n_eval)
  if (include_ref) {
    v <- ref()
    stopifnot(all(z$estimate==v$cluster),abs(z$diagnostics$withinss-v$tot.withinss)<1e-8)
  }
  timed(id,c(list(old=a,new=b),if(include_ref)list(stats=ref)),n)
}
average <- function(id,D,n,include_ref=TRUE) {
  dis <- as.dist(D)
  ref <- function() stats::hclust(dis,method="average")
  a <- function() old_a(D)
  b <- function() b616::agglomerate(D)
  z <- b()
  stopifnot(identical(a(),z))
  if (include_ref) stopifnot(max(abs(z$height-ref()$height))<1e-10)
  timed(id,c(list(old=a,new=b),if(include_ref)list(stats=ref)),n)
}
# All inputs and dissimilarities are evaluated before measurement.
data <- list(lloyd("K600",X,4L,51L),average("A120",as.matrix(dist(X[1:120,])),51L),
             lloyd("K3000",larger,6L,11L),average("A400",as.matrix(dist(X[1:400,])),9L),
             lloyd("shift",X+1e12,4L,31L,FALSE),average("ties",1-diag(120),31L,FALSE))
for (k in c("raw","mem")) {
  z <- do.call(rbind,lapply(data,function(r)r[[k]]))
  write.csv(z,paste0("clustering-",pass,"-",k,".csv"),row.names=FALSE)
}
capture.output(sessionInfo(),file=paste0("session-",pass,".txt"))
