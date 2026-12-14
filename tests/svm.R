library(b616)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
X <- matrix(1:4)
y <- c(-1,-1,1,1)
for (mode in c("soft","hard")) {
  fit <- svm_linear(X,y,10,margin=mode)
  d <- fit$diagnostics
  stopifnot(fit$status=="converged",abs(fit$estimate-2)<1e-10,
            abs(d$b-5)<1e-10, max(d$slack)<1e-10, abs(d$objective-2)<1e-10,
            abs(sum(d$alpha*y))<1e-10, abs(d$gap)<1e-9,
            all(d$alpha>=0),max(abs(d$scores-c(-3,-1,1,3)))<1e-10)
  shifted <- svm_linear(X+1e8,y,10,margin=mode)
  stopifnot(identical(d$scores,shifted$diagnostics$scores))
}
# Overlapping classes at x=1. The repeated point costs exactly 2*C.
x <- matrix(c(0,1,1,2))
s <- svm_linear(x,y,2,margin="soft")
d <- s$diagnostics
stopifnot(s$status=="converged",abs(s$estimate-1)<1e-9,
          abs(d$b-1)<1e-9,abs(d$objective-4.5)<1e-9,
          max(abs(d$slack-c(0,1,1,0)))<1e-9,all(d$alpha<=2),
          bad(svm_linear(x,y,margin="hard")),
          bad(svm_linear(x,y,margin="invalid")))
# At low lambda the active upper bounds give w = 2*lambda.
z <- svm_linear(matrix(c(1,3)),c(-1,1),.1,margin="soft")
stopifnot(abs(z$estimate-.2)<1e-12,abs(z$diagnostics$objective-.18)<1e-12)
xor <- svm_linear(as.matrix(expand.grid(0:1,0:1)),c(1,-1,-1,1),margin="hard",max_iter=2)
stopifnot(xor$status=="max_iter",is.infinite(xor$diagnostics$objective))
set.seed(616)
X <- matrix(rnorm(120),40)
y <- sign(X[,1]+.5*X[,2]-.2)
s <- svm_linear(X,y,.7,margin="soft")
d <- s$diagnostics
stopifnot(s$status=="converged",abs(sum(d$alpha*y))<1e-9,
          max(abs(crossprod(X,d$alpha*y)-s$estimate))<1e-9,
          abs(d$gap)<1e-6*d$objective,
          max(abs(drop(X%*%s$estimate)-d$b-d$scores))<1e-10,
          svm_linear(X,y,.7,1e-12,1,"soft")$status=="max_iter")
