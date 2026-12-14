library(b616)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
A <- rbind(c(4,1),c(1,3))
B <- cbind(c(1,2),c(3,1))
for (m in c("lu","cholesky","refine","gauss_seidel","sor")) {
  fit <- linear_system(A,B,m,omega=1.2)
  stopifnot(max(abs(fit$estimate-solve(A,B)))<1e-8,fit$status!="max_iter")
}
stopifnot(max(abs(linear_system(A[2:1,],B[2:1,])$estimate-solve(A,B)))<1e-10,
          linear_system(A,1:2,"sor",max_iter=1)$status=="max_iter",
          bad(linear_system(A,1:2,"sor",omega=2)),bad(linear_system(A,1:3)),
          sample_variance(1e9+(-2:2))$estimate==2.5 || abs(sample_variance(1e9+(-2:2))$estimate-2.5)<1e-14,
          abs(qr_fit(matrix(c(1,1)),rep(1e308,2))$estimate/1e308-1)<1e-14,
          bad(qr_fit(matrix(c(.1,.1)),rep(1e308,2))))
# The product of two second derivatives is quadratic on each interval.
# Use independent spline derivatives and Simpson weights.
kn <- c(0,.1,.35,.9,1)
D <- curvature_factor(kn[2:4])
points <- c(kn,(kn[-1]+kn[-5])/2)
S <- splines::splineDesign(c(0,0,0,kn,1,1,1),points,derivs=rep(2,length(points)))
h <- diff(kn)
weights <- c(c(h,0)+c(0,h),4*h)/6
stopifnot(max(abs(crossprod(D)-crossprod(S,S*weights)))<1e-9,
          bad(curvature_factor(c(.2,.2))))
X <- bspline_basis(kn,kn[2:4])
fit <- qr_fit(X,1+3*kn,D,.1)
stopifnot(max(abs(fit$diagnostics$fitted-1-3*kn))<1e-10)
for (k in c("uniform","biweight","triangular")) {
  u <- seq(-1,1,length.out=501)
  est <- kernel_density(0,1,u,k)$estimate
  stopifnot(abs(sum(est)/250-1)<.003,
            abs(local_fit(u,2+u,1,0,kernel=k)$estimate-2)<1e-12)
}
set.seed(616)
for (m in c("balanced","antithetic"))
  stopifnot(abs(bootstrap(1:8,B=40,sampling=m)$diagnostics$bias)<1e-12)
stopifnot(bad(bootstrap(1:5,B=5,sampling="antithetic")),
          bad(bootstrap(1:5,sampling="balanced",simulate=identity)),
          bad(bootstrap(1:5,interval="student",se=function(x) 0)))
set.seed(2)
t <- bootstrap(1:10,B=100,interval="student",se=function(x) 2)
set.seed(2)
b <- bootstrap(1:10,B=100,interval="basic")
stopifnot(max(abs(t$diagnostics$interval-b$diagnostics$interval))<1e-12)
bc <- bootstrap(1:10,B=200,interval="bc")
r <- bc$diagnostics$replicates
z <- qnorm(mean(r<5.5)+mean(r==5.5)/2)
stopifnot(max(abs(bc$diagnostics$interval-quantile(r,pnorm(2*z+qnorm(c(.025,.975))))))<1e-10)
for (m in c("sr1","shifted")) {
  a <- minimize_fn(function(x) sum(x*(A%*%x))/2,function(x) drop(A%*%x),
                   c(1,2),m,function(x) A)
  stopifnot(a$status=="converged",max(abs(a$estimate))<1e-6)
}
a <- minimize_fn(function(x) (x^2-1)^2,function(x) 4*x*(x^2-1),.25,"shifted",
                 function(x) matrix(12*x^2-4))
stopifnot(abs(a$estimate-1)<1e-6)
calls <- 0
a <- solve_system(function(x) {calls <<- calls+1;x^2-c(2,3)},NULL,c(1,1))
stopifnot(a$n_eval==calls,max(abs(a$estimate-sqrt(2:3)))<1e-7)
x <- matrix(1:9)
y <- c(0,0,0,1,0,1,1,0,1)
dev <- function(z) -2*sum(table(z)*log(table(z)/length(z)))
loss <- sapply(1:8,function(i) dev(y[1:i])+dev(y[-(1:i)]))
f <- regression_tree(x,y,criterion="deviance")
stopifnot(abs(f$diagnostics$tree$cost-min(loss))<1e-10,
          bad(regression_tree(x,1:9,criterion="deviance")),
          all(tree_ensemble(x,y,trees=5,criterion="deviance")$estimate>=0))
stopifnot(identical(shuffle_uniform(c(.1,.6,.3,.2),2),c(.6,.3)),
          bad(shuffle_uniform(c(.1,1),1)))
# Check literal MC2 example 7, including the random stream and stopping index.
h <- function(x) (cos(50*x)+sin(20*x))^2
for (seed in 1:12) {
  set.seed(seed)
  x <- runif(1)
  v <- h(x)
  for (i in 1:200) {
    T0 <- 1/log(1+i)
    z <- x[i]+runif(1,-1,1)*sqrt(T0)
    if (z>1 || z<0 || log(runif(1))*T0>h(z)-v[i]) z <- x[i]
    x <- c(x,z)
    v <- c(v,h(z))
    if (i>10 && length(unique(x[(i/2):i]))>1 && max(v)-max(v[1:(i/2)])<=1e-4) break
  }
  set.seed(seed)
  a <- anneal_unit(h,max_iter=200)
  stopifnot(identical(a$diagnostics$path,x),a$diagnostics$value==max(v))
}
stopifnot(anneal_unit(h,max_iter=1)$status=="max_iter")
set.seed(12345)
z <- rbinom(200,1,.75)
y <- rnorm(200,1)*z+rnorm(200)*(1-z)
M <- cbind(dnorm(y,1),dnorm(y))
em <- mixture_weights(M,max_iter=500,tol=1e-12)
ref <- optimize(function(p) sum(log(M%*%c(p,1-p))),c(0,1),maximum=TRUE,tol=1e-10)
stopifnot(abs(em$estimate[1]-ref$maximum)<1e-6,all(diff(em$diagnostics$loglik)>=-1e-10),
          bad(mixture_weights(M*0)),mixture_weights(M,max_iter=1)$status=="max_iter")
a <- acf_ess(y,5,"flat")
r <- acf(y,lag.max=5,plot=FALSE)$acf[-1]
stopifnot(max(abs(a$diagnostics$acf-r))<1e-12,
          abs(a$estimate-length(y)/(1+2*sum(r)))<1e-9,
          acf_ess(rep(2,5))$status=="undefined")
g <- gibbs_sample(list(function(x)x[1]+1,function(x)x[2]+1),c(0,0),n=10,burn=0,scan="random")
stopifnot(all(rowSums(g$estimate)==1:10))

lec <- mixture_weights(M)
stopifnot(abs(lec$diagnostics$information["observed"]-172.5584)<.001,
          abs(lec$diagnostics$information["complete"]-1059.848)<.002)
x <- cbind(rep(0:1,each=20),1)
y <- x[,1]
set.seed(7)
orig <- tree_ensemble(x,y,trees=20)
set.seed(7)
forest <- tree_ensemble(x,y,trees=20,proximity=TRUE,importance=TRUE)
stopifnot(identical(orig$estimate,forest$estimate),
          identical(orig$diagnostics$oob,forest$diagnostics$oob),
          forest$diagnostics$importance[1]>0,forest$diagnostics$importance[2]==0,
          all(forest$diagnostics$proximity==outer(y,y,"==")),
          bad(tree_ensemble(x,y,method="boosting",importance=TRUE)))
