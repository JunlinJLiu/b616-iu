library(b616)
set.seed(616)
lp <- function(x) -x^2/2
mh <- mh_sample(lp,0,n=7000)
sl <- slice_sample(lp,0,n=2500)
for (r in list(mh,sl)) {
  s <- r$diagnostics$summary
  stopifnot(abs(s$mean)<.13,abs(s$sd-1)<.1,s$mc_se>0,s$ess>0)
}
stopifnot(mh$diagnostics$acceptance<1,mh$diagnostics$acceptance>.5,
          mh$diagnostics$target_calls==7501,
          is.na(chain_summary(rep(3,25))$ess))
# Asymmetric independence proposal equals the target.
a <- mh_sample(lp,0,function(x) rnorm(1),function(z,x) lp(z),n=100,burn=0)
stopifnot(a$diagnostics$acceptance==1)
# HW5 sufficient-statistic Gibbs chain. Marginal theta is beta prime.
y <- rep(0:4,10)
S <- sum(y)
m <- length(y)
g <- gibbs_sample(list(function(v) rgamma(1,S+m,rate=1+1/v[2]),
                       function(v) v[1]/rgamma(1,m-1)),c(1,1),n=6000)
x <- g$estimate[,2]
s <- chain_summary(x,50)
stopifnot(abs(mean(x)-(S+1)/(m-2)) < .05,
          abs(s$mc_se-sd(colMeans(matrix(x,50)))/sqrt(120)) < 1e-12,
          inherits(try(gibbs_sample(list(),1),silent=TRUE),"try-error"),
          inherits(try(mh_sample(function(x) -Inf,0),silent=TRUE),"try-error"),
          inherits(try(slice_sample(function(x) 0,1,limit=2),silent=TRUE),"try-error"))
