library(b616)

# The four lecture points admit different local optima. Keep the supplied
# start, first-center tie handling, the result schema and the iteration cap.
x <- rbind(c(0,0),c(0,1),c(10,0),c(10,1))
fit <- kmeans_fit(x,x[1:2,])
stopifnot(identical(fit$estimate,c(1L,2L,1L,2L)),
          identical(fit$diagnostics$withinss,100),
          identical(fit$status,"converged"),fit$n_eval == 2L)
one <- kmeans_fit(x,x[1:2,],1L)
stopifnot(one$status == "max_iter",one$n_eval == 1L,
          identical(one$diagnostics,fit$diagnostics))
u <- matrix(0:4,ncol=1)
z <- kmeans_fit(u,u[c(1,5),,drop=FALSE],1L)
stopifnot(z$estimate[3L] == 1L)
dup <- kmeans_fit(u,u[c(1,1,1),,drop=FALSE])
stopifnot(all(tabulate(dup$estimate,3L)>0L))
stopifnot(inherits(try(kmeans_fit(matrix(1,5),matrix(1,2)),silent=TRUE),"try-error"))
# Exact translations should leave the partition and objective unchanged.
z <- x+1e12
shift <- kmeans_fit(z,z[1:2,])
stopifnot(identical(shift$estimate,fit$estimate),
          identical(shift$diagnostics$withinss,fit$diagnostics$withinss))
set.seed(907)
X <- matrix(runif(900*5,-1,1),900,5)[1:600,]
for (offset in c(0,1e12)) {
  z <- X+offset
  init <- z[1:4,]
  a <- kmeans_fit(z,init)
  stopifnot(a$status=="converged",a$n_eval==22L)
  # Re-evaluate with direct distances at the returned centers.
  d <- vapply(seq_len(4L),function(j)
    rowSums(sweep(z,2,a$diagnostics$centers[j,],"-")^2),numeric(nrow(z)))
  stopifnot(identical(a$estimate,max.col(-d,ties.method="first")))
}
set.seed(36)
a <- kmeans_fit(X,4)
set.seed(36)
init <- X[sample.int(nrow(X),4),,drop=FALSE]
stopifnot(identical(a,kmeans_fit(X,init)))
# For ties, the surviving cluster always occupies the larger original slot.
d <- 1-diag(120)
ref_merge <- cbind(-(2:120),c(-1L,1:118))
for (s in c("average","single","complete")) {
  a <- agglomerate(d,s)
  stopifnot(identical(a$merge,ref_merge),all(a$height==1),
            identical(a$linkage,s),identical(d,1-diag(120)))
}
# Verify weighted averages against the actual pairwise dissimilarities.
# Rebuild each active pair from member IDs, independently of any cached values.
literal_tree <- function(d,method) {
  n <- nrow(d)
  f <- switch(method,average=mean,single=min,complete=max)
  members <- as.list(seq_len(n))
  code <- -seq_len(n)
  merge <- matrix(0L,n-1,2)
  height <- numeric(n-1)
  for (i in seq_len(n-1L)) {
    h <- length(code)
    mat <- matrix(Inf,h,h)
    for (b in seq_len(h-1L))
      for (a in (b+1L):h)
        mat[a,b] <- f(d[members[[a]],members[[b]],drop=FALSE])
    ij <- arrayInd(which.min(mat),dim(mat))
    a <- ij[1L]
    b <- ij[2L]
    merge[i,] <- code[c(a,b)]
    height[i] <- mat[a,b]
    code[a] <- i
    code <- code[-b]
    members[[a]] <- c(members[[a]],members[[b]])
    members <- members[-b]
  }
  list(merge=merge,height=height)
}
for (D in list(as.matrix(dist(c(1,2,5,9,10))),as.matrix(dist(X[1:15,])),
               matrix(0,8,8),matrix(c(0,7,7,0),2))) {
  for (s in c("average","single","complete")) {
    got <- agglomerate(D,s)
    truth <- literal_tree(D,s)
    stopifnot(identical(got$merge,truth$merge),max(abs(got$height-truth$height))<1e-12)
  }
}
# Products of a size and a distance can overflow even when the average fits.
d <- (1-diag(5))*1e308
stopifnot(all(agglomerate(d)$height == 1e308))
near <- matrix(c(0,1+1e-15,1,0),2)
stopifnot(identical(agglomerate(near)$merge,matrix(c(-1L,-2L),1L)))
stopifnot(inherits(try(agglomerate(matrix(c(0,1,2,0),2)),silent=TRUE),"try-error"))
