library(b616)
for (n in 1:8) for (k in 0:(2*n-1)) {
  r <- gauss_integrate(function(x) x^k, 1, 0, n)
  stopifnot(abs(r$estimate+1/(k+1))<1e-12, r$n_eval == n)
}
g <- gauss_rule(8,"normal")
stopifnot(abs(sum(g$weights*g$nodes^6)-15)<1e-10,
          gauss_integrate(function(x) stop(),1,1)$n_eval==0,
          inherits(try(gauss_rule(0),silent=TRUE),"try-error"))
y <- c(0,0,1,2,3,5,10)
a <- poisson_em(y)
set.seed(616)
b <- poisson_em(y,draws=50000,max_iter=30)
stopifnot(a$status=="converged",all(diff(a$diagnostics$loglik)> -1e-12),
          abs(a$estimate-mean(y)) < 1e-8,abs(b$estimate-mean(y))<.03,
          b$status=="budget_complete",poisson_em(y,max_iter=1)$status=="max_iter",
          poisson_em(0)$status=="boundary",
          inherits(try(poisson_em(-1),silent=TRUE),"try-error"))
x <- c(-1,1,2)
s <- c(1,2,3)
m <- rep(4,3)
r <- logit_em(x,s,m)
ll <- function(b) sum(vapply(1:3, function(i) {
  f <- function(u) dbinom(s[i],m[i],plogis(x[i]*b+u))*dnorm(u)
  log(integrate(f,-Inf,Inf,rel.tol=1e-10)$value)
},numeric(1)))
ref <- optimize(ll,c(-3,3),maximum=TRUE,tol=1e-10)
stopifnot(r$status=="converged",abs(r$estimate-ref$maximum)<1e-6,
          all(diff(r$diagnostics$loglik)> -1e-11),
          max(abs(rowSums(r$diagnostics$probabilities)-1))<1e-12,
          inherits(try(logit_em(x,s,m-3),silent=TRUE),"try-error"))
stopifnot(all(gauss_rule(128,"normal")$weights > 0),
          abs(a$diagnostics$se-sqrt(mean(y)*(1+mean(y))/length(y)))<1e-12)
z <- c(-3,-2,-1,1,2,3)
mix <- gaussian_em(z,c(-2,2))
stopifnot(mix$status=="converged", all(diff(mix$diagnostics$loglik)> -1e-12),
          max(abs(rowSums(mix$diagnostics$probabilities)-1))<1e-12,
          abs(sum(mix$estimate))<1e-9,abs(mix$estimate[2]-2)<.05)
s <- censored_em(1:5,c(1,0,1,0,1))
stopifnot(abs(s$estimate-5)<1e-7, s$status=="converged",
          all(diff(s$diagnostics$loglik)> -1e-12),
          inherits(try(censored_em(1:3,rep(0,3)),silent=TRUE),"try-error"),
          inherits(try(gaussian_em(1:3,c(1,1)),silent=TRUE),"try-error"))
