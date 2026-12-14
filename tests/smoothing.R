library(b616)
x <- seq(-1,1,length.out=21)
y <- sin(5*x)
r <- local_fit(x,2+4*x,.2)
stopifnot(max(abs(r$estimate-2-4*x))<1e-12,
          local_fit(x,y,.01,.05,kernel="epanechnikov")$status=="partial")
for (degree in 0:1) {
  a <- local_fit(x,y,.3,degree=degree)
  loo <- vapply(seq_along(x),function(i)
    local_fit(x[-i],y[-i],.3,x[i],degree)$estimate,numeric(1))
  stopifnot(abs(a$diagnostics$loocv-mean((loo-y)^2))<1e-12)
}
stopifnot(abs(kernel_density(x,.3,0)$estimate-mean(dnorm(x,sd=.3)))<1e-12,
          ncol(truncated_basis(x,0))==5,
          inherits(try(local_fit(x,y,-1),silent=TRUE),"try-error"))
k <- c(-.3,.4)
a <- qr_fit(natural_basis(x,k),y)
b <- lm(y~splines::ns(x,knots=k))
stopifnot(max(abs(a$diagnostics$fitted-fitted(b)))<1e-10)
X <- cbind(x,cos(2*x))
a <- regression_tree(X,y)
loss <- unlist(lapply(1:2,function(j) {
  v <- sort(unique(X[,j]))
  vapply(v[-length(v)],function(t) {
    u <- X[,j]<=t
    sum((y-ave(y,u))^2)
  },numeric(1))
}))
stopifnot(abs(sum((y-a$estimate)^2)-min(loss))<1e-10,
          all(regression_tree(X,y,penalty=100)$estimate==mean(y)))
set.seed(616)
r <- tree_ensemble(X,y,trees=35,mtry=1)
stopifnot(all(r$diagnostics$oob_count>0),
          abs(r$diagnostics$oob_mse-mean((r$diagnostics$oob-y)^2))<1e-12,
          mean((tree_ensemble(X,y,method="boosting",trees=20)$estimate-y)^2)<.05,
          inherits(try(regression_tree(X,y,mtry=3),silent=TRUE),"try-error"))
