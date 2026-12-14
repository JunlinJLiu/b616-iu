# Run from the package root. Supply the course directory as the first argument.
library(b616)
args <- commandArgs(trailingOnly=TRUE)
course <- if (length(args)) args[1] else "../.."
d <- read.csv(file.path(course,"hw4","random_logit.csv"))
g <- rowsum(cbind(s=d$y,m=1L),d$i,reorder=FALSE)
x <- d$x[!duplicated(d$i)]
s <- g[,"s"]
m <- g[,"m"]
a <- logit_em(x,s,m)
ll <- function(b) sum(vapply(seq_along(x),function(i) {
  f <- function(u) {
    eta <- x[i]*b+u
    exp(s[i]*plogis(eta,log.p=TRUE)+(m[i]-s[i])*plogis(-eta,log.p=TRUE))*dnorm(u)
  }
  log(integrate(f,-Inf,Inf,rel.tol=1e-10,abs.tol=1e-13)$value)
},numeric(1)))
oracle <- optimize(ll,c(-8,8),maximum=TRUE,tol=1e-10)
print(c(logit_em=a$estimate,marginal=oracle$maximum,iterations=a$n_eval))
stopifnot(a$status=="converged", abs(a$estimate-oracle$maximum)<1e-6,
          all(diff(a$diagnostics$loglik)>-1e-9))
y <- read.csv(file.path(course,"hw5","poi_exp-1.csv"))$y
b <- poisson_em(y)
set.seed(616)
cfit <- poisson_em(y,draws=5000,max_iter=100)
print(c(em=b$estimate,marginal=mean(y),mcem=cfit$estimate,iterations=b$n_eval))
stopifnot(b$status=="converged",abs(b$estimate-mean(y))<1e-8,
          all(diff(b$diagnostics$loglik)>-1e-10))
