library(b616)
version <- as.character(packageVersion("b616"))
stopifnot(startsWith(normalizePath(find.package("b616")),normalizePath(Sys.getenv("R_LIBS_USER"))))
set.seed(616)
A <- matrix(rnorm(120^2),120)
P <- crossprod(A)+diag(120)
X <- matrix(rnorm(800*32),800)
Y <- matrix(rnorm(800*4),800)
F <- factor_qr(X)
x <- seq(-2,2,length.out=120)
labels <- rep(c(-1,1),each=60)
chain <- rnorm(5000)
jobs <- list(LU=function() factor_lu(A), Cholesky=function() factor_cholesky(P),
 QR=function() factor_qr(X), multi_rhs=function() solve_qr(F,Y),
 MC=function() mc_expect(rnorm, function(x)x*x, n=100000,batch_size=1024),
 MH_with_summary=function() mh_sample(function(x)-x^2/2,0,n=5000,burn=500),
 summary=function() chain_summary(chain),
 SVM_origin=function() svm_linear(matrix(x),labels))
out <- lapply(names(jobs),function(id){
 job <- jobs[[id]]
 run <- function(){set.seed(616);job()}
 ans <- run()
 old <- paste0(id,".rds")
 if (version=="0.4.1") saveRDS(ans,old) else stopifnot(identical(ans,readRDS(old)))
 loops <- if(id %in% c("summary","multi_rhs","SVM_origin","Cholesky")) 200L else 8L
 times <- replicate(11,{gc();t <- proc.time()[3];for(i in seq_len(loops))run();(proc.time()[3]-t)*1000/loops})
 mem <- tempfile()
 Rprofmem(mem);z <- run();Rprofmem(NULL)
 lines <- readLines(mem)
 bytes <- suppressWarnings(as.numeric(sub(" .*","",lines)))
 cat(id,"\n",file=paste0(version,"-profile.txt"),append=TRUE)
 capture.output(print(head(sort(tapply(bytes,sub("^[^:]*:","",lines),sum,na.rm=TRUE),decreasing=TRUE),4)),file=paste0(version,"-profile.txt"),append=TRUE)
 err <- switch(id,LU=max(abs(A[ans$pivot,]-ans$L%*%ans$U)),Cholesky=max(abs(P-tcrossprod(ans))),
 QR=max(abs(solve_qr(ans,Y)-qr.solve(X,Y))),multi_rhs=max(abs(ans-qr.solve(X,Y))),
 MC={set.seed(616);abs(ans$estimate-mean(rnorm(100000)^2))},
 MH_with_summary=abs(mean(ans$estimate)-ans$diagnostics$summary$mean),
 summary=abs(ans$mean-mean(chain)),SVM_origin=ans$diagnostics$gap)
 data.frame(version=version,job=id,q25_ms=unname(quantile(times,.25)),median_ms=median(times),q75_ms=unname(quantile(times,.75)),allocated_B=sum(bytes,na.rm=TRUE),result_B=as.numeric(object.size(ans)),n_eval=if(!is.list(ans)||is.null(ans$n_eval))NA else ans$n_eval,error_or_gap=err)
})
write.csv(do.call(rbind,out),paste0(version,"-bench.csv"),row.names=FALSE)


