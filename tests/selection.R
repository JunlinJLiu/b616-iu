library(b616)
x <- seq(0,1,length.out=30)
y <- sin(5*x)+.15*cos(31*x)
X <- cbind(1,x)
Z <- cbind(x^2,x^3)
grid <- 10^(-4:2)
r <- reml_grid(X,Z,y,grid)
ref <- vapply(grid,function(lam) {
  V <- diag(30)+tcrossprod(Z)/lam
  W <- solve(V)
  H <- crossprod(X,W%*%X)
  P <- W-W%*%X%*%solve(H)%*%t(X)%*%W
  28*log(drop(crossprod(y,P%*%y))/28)+
    as.numeric(determinant(V)$modulus+determinant(H)$modulus)
},numeric(1))
stopifnot(max(abs(diff(ref)-diff(r$diagnostics$scores$deviance)))<1e-7,
          r$estimate == grid[which.min(ref)],
          inherits(try(reml_grid(X,Z,y,0),silent=TRUE),"try-error"))
label <- c(-1,-1,1,1,-1,-1)
a <- adaboost(matrix(1:6),label)
stopifnot(all(a$estimate==label),all(a$diagnostics$errors<.5),
          adaboost(matrix(1:6),sign(1:6-3.5))$status=="perfect",
          adaboost(matrix(1,4,1),rep(c(-1,1),2))$status=="no_edge")
set.seed(616)
a <- anneal(function(x) (x-1)^2,5,function(x) x+rnorm(1))
b <- stochastic_approx(function(x) x-2+rnorm(1), 0,steps=5000)
stopifnot(a$diagnostics$value<1e-3,abs(b$diagnostics$average-2)<.08,
          inherits(try(stochastic_approx(identity,0,power=.5),silent=TRUE),"try-error"))
