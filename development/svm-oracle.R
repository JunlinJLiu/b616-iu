# Independent one-feature oracle. For fixed w, minimizing summed hinge
# losses in b gives an interval between the two central ordered knots
# indexed by the negative class count. Hinge loss is linear between
# crossings as a function of w. Use base R optimize on a bounded interval.
library(b616)
stopifnot(packageVersion("b616")=="0.5.0")
set.seed(616)
errors <- numeric(100)
for (i in seq_along(errors)) {
  n <- sample(4:25,1)
  x <- sample(-12:12,n,replace=TRUE)/3
  y <- c(-1,1,sample(c(-1,1),n-2,replace=TRUE))
  cost <- 10^runif(1,-2,1)
  fit <- svm_linear(matrix(x),y,cost=cost,tol=1e-8,margin="soft")
  loss <- function(w) {
    b <- sort(w*x-y)[sum(y<0)]
    w*w/2+cost*sum(pmax(0,1-y*(x*w-b)))
  }
  bound <- sqrt(2*cost*n)
  ref <- optimize(loss,c(-bound,bound),tol=1e-12)
  errors[i] <- abs(ref$objective-fit$diagnostics$objective)/max(1,ref$objective)
  stopifnot(fit$status=="converged",errors[i]<1e-6)
}
print(max(errors))
for (i in 1:100) {
  x <- sort(runif(10,-5,5))
  y <- rep(c(-1,1),each=5)
  fit <- svm_linear(matrix(x),y,margin="hard")
  w <- 2/(x[6]-x[5])
  b <- w*mean(x[5:6])
  stopifnot(fit$status=="converged",
            abs(fit$estimate/w-1)<1e-9,
            abs(fit$diagnostics$b-b)<1e-9*max(1,abs(b)))
}
