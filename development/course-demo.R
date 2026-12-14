# Self-contained B616 demonstration. Run after installing b616 0.4.1.
library(b616)
stopifnot(packageVersion("b616") == "0.4.1")
x <- seq(0,1,length.out=41)
y <- sin(2*pi*x)+.15*cos(31*x)
X <- bspline_basis(x,c(.25,.5,.75),c(0,1))
D <- diff(diag(ncol(X)),differences=2)
grid <- c(0,.01,.1,1,10)
a <- tune_penalty(X,y,D,grid)
b <- tune_penalty(X,y,D,grid,"loocv")
print(transform(a$diagnostics$scores,loocv=b$diagnostics$scores$loocv))
stopifnot(a$estimate==.01,b$estimate==0)

# The same four-cell score equation solved three ways.
counts <- c(125,18,20,34)
p <- function(t) c(2+t,1-t,1-t,t)/4
dp <- c(1,-1,-1,1)/4
score <- function(t) sum(counts*dp/p(t))
slope <- function(t) -sum(counts*(dp/p(t))^2)
information <- function(t) sum(counts)*sum(dp^2/p(t))
a <- bisect_root(score,1e-8,1-1e-8,1e-10,0)
b <- solve_root(score,1e-8,1-1e-8,slope)
cfit <- solve_root(score,1e-8,1-1e-8,information,"fisher")
exact <- (15+sqrt(15^2+4*197*68))/(2*197)
for (r in list(a,b,cfit)) {
  print(r)
  stopifnot(r$status=="converged",abs(r$estimate-exact)<1e-9)
}

# One integral, three work budgets and two different kinds of uncertainty.
f <- function(x) x*sin(x)
a <- quad_integrate(f,0,pi,"romberg",abs_tol=1e-8,rel_tol=0)
b <- gauss_integrate(f,0,pi)
set.seed(616)
s <- importance_integral(f,function(n) pi*rbeta(n,3,2),
                         function(x) 12*x^2*(pi-x)/pi^4,n=20000)
print(data.frame(method=c(a$method,b$method,s$method),
                 estimate=c(a$estimate,b$estimate,s$estimate),
                 work=c(a$n_eval,b$n_eval,s$n_eval)))
print(c(romberg_change=a$diagnostics$error_indicator,mc_se=s$diagnostics$mc_se))
stopifnot(abs(a$estimate-pi)<1e-8,abs(b$estimate-pi)<1e-10,
          abs(s$estimate-pi)<5*s$diagnostics$mc_se)

# A fitted latent-rate mean and posterior simulation answer different questions.
y <- rep(0:4,10)
S <- sum(y)
n <- length(y)
exact_fit <- poisson_em(y)
set.seed(616)
simulated_fit <- poisson_em(y,draws=5000,max_iter=100)
chain <- gibbs_sample(list(function(v) rgamma(1,S+n,rate=1+1/v[2]),
                           function(v) v[1]/rgamma(1,n-1)),c(1,1),n=10000)
print(c(mle=mean(y),em=exact_fit$estimate,mcem=simulated_fit$estimate,
        posterior_mean=(S+1)/(n-2),gibbs=mean(chain$estimate[,2])))
print(chain$diagnostics$summary[2,])
stopifnot(abs(exact_fit$estimate-mean(y))<1e-8,
          abs(mean(chain$estimate[,2])-(S+1)/(n-2))<.05)
