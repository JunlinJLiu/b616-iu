library(b616)
near <- function(a,b) isTRUE(all.equal(unname(a),unname(b),tolerance=1e-9))
fails <- function(e) inherits(try(e,silent=TRUE),"try-error")
A <- rbind(c(1,.5),c(.667,.333))
k <- matrix_condition(A)
stopifnot(near(k$condition, vapply(c("1","2","I"), function(t)
    norm(A,t)*norm(solve(A),t), numeric(1))),
    near(solve_qr(factor_qr(A), c(1.5,.999)),c(0,3)),
    near(solve_qr(factor_qr(A), c(1.5,1)),c(1,1)))
A[2,2] <- .334
stopifnot(near(solve_qr(factor_qr(A), c(1.5,1)),c(2,-1)))
set.seed(1)
for (n in 1:7) {
  B <- matrix(rnorm(n*n),n)
  lu <- factor_lu(B)
  L <- factor_cholesky(crossprod(B))
  stopifnot(near(lu$L %*% lu$U, B[lu$pivot,,drop=FALSE]),
            near(tcrossprod(L), crossprod(B)))
  X <- cbind(B,B[,1])
  P <- pseudo_inverse(X)
  stopifnot(near(X %*% P %*% X,X),near(P %*% X %*% P,P))
}
Z <- matrix(0,3,3)
stopifnot(all(is.infinite(matrix_condition(Z)$condition)),all(pseudo_inverse(Z)==0),
          fails(factor_lu(Z)),fails(factor_cholesky(-diag(3))),fails(pseudo_inverse(Z,-1)))
for (p in c(0,1,.25,.999,.01)) for (lt in c(TRUE,FALSE)) for (lp in c(TRUE,FALSE)) {
  q <- c(-Inf,-1,0,5,10,50.1,74,99,100,Inf)
  stopifnot(near(binomial_tail(q,100,p,lt,lp),pbinom(q,100,p,lt,lp)))
}
stopifnot(near(binomial_tail(970,1000,.01,FALSE,TRUE),
               pbinom(970,1000,.01,FALSE,TRUE)),fails(binomial_tail(1,5,-1)))
