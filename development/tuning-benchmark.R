# Compare complete searches, including the winning fit and its diagnostics.
library(b616)
compare <- function(n, p, grid, repeats=5L) {
  x <- seq(0, 1, length.out=n)
  y <- sin(2*pi*x) + .15*cos(31*x)
  knots <- seq(0, 1, length.out=p-2)[-c(1,p-2)]
  X <- bspline_basis(x, knots, c(0,1))
  D <- diff(diag(ncol(X)), differences=2)
  full <- function() {
    fits <- lapply(grid, function(lam) qr_fit(X,y,D,lam))
    scores <- t(vapply(fits, function(a) c(a$diagnostics$edf,a$diagnostics$gcv),numeric(2)))
    list(scores=scores,fit=fits[[which.min(scores[,2])]])
  }
  reduced <- function() tune_penalty(X,y,D,grid)
  a <- full()
  b <- reduced()
  delta <- apply(abs(a$scores - as.matrix(b$diagnostics$scores[,-1])), 2, max)
  stopifnot(identical(a$fit,b$diagnostics$fit),delta[1] < 1e-9,delta[2] < 1e-11)
  calls <- if (n < 100) 50L else 1L
  timing <- function(fun) median(replicate(repeats,
    as.numeric(system.time(for (i in seq_len(calls)) fun())["elapsed"])*1000/calls))
  c(n=n,p=p,lambda=b$estimate,delta,full_ms=timing(full),reduced_ms=timing(reduced))
}
print(rbind(compare(41,7,c(0,.01,.1,1,10)), compare(2000,24,c(0,10^seq(-4,3,length.out=20)))))
