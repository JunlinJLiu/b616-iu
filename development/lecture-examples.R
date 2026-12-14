# Run from a fresh session after installing b616 0.5.0.
library(b616)
stopifnot(packageVersion("b616")=="0.5.0")

# L1 26-30. The first variant deliberately demonstrates cancellation.
exp_series <- function(x, reciprocal=TRUE) {
  u <- s <- 1
  for (i in 1:10000) {
    u <- u*(if (reciprocal) abs(x) else x)/i
    s <- s+u
    if (!is.finite(s)) stop("series overflow")
    if (abs(u)<=1e-8*abs(s)) return(if (reciprocal && x<0) 1/s else s)
  }
  stop("series budget")
}
stopifnot(abs(exp_series(-20)/exp(-20)-1)<1e-8)
print(c(direct=exp_series(-20,FALSE),reciprocal=exp_series(-20),truth=exp(-20)))

# L5 42. Estimate g from P(Y=1|x) after equal-size reference sampling.
density_ratio <- function(reference, prob) {
  stopifnot(all(is.finite(prob)),all(prob>=0 & prob<1),all(reference>=0))
  reference*prob/(1-prob)
}
stopifnot(abs(density_ratio(.25,2/3)-.5)<1e-12)

# L5 43-51. Always use w'x - b, no manually appended constant.
X <- matrix(1:4)
y <- c(-1,-1,1,1)
for (mode in c("soft","hard")) {
  model <- svm_linear(X,y,cost=10,margin=mode)
  stopifnot(model$status=="converged")
  score <- drop(X%*%model$estimate)-model$diagnostics$b
  print(data.frame(x=X[,1],y,score,xi=model$diagnostics$slack))
}

# MC1 20-21. These have finite means but infinite variance.
set.seed(616)
n <- 200L
z1 <- rnorm(n)
z2 <- -.5*z1+sqrt(.75)*rnorm(n)
Y <- rchisq(n,4)/4
print(c(plain=mean(z1^2/Y),paired=mean((z1^2+z2^2)/(2*Y)),
        conditional=mean(1/Y),truth=2))

# MC3 49-50. Literally transcribed point formula for inspecting the slides.
# W has M-1 in the display despite the word "average". The df expression
# also depends on scale. Do not use this as a general convergence test.
slide_ratio <- function(chains) {
  M <- ncol(chains)
  T0 <- nrow(chains)
  stopifnot(M>=2,T0>=2)
  B <- var(colMeans(chains))
  W <- sum(apply(chains,2,var))/(M-1)
  if (W<=0) stop("zero within-chain variance")
  V <- (T0-1)/T0*W+B+B/M
  nu <- 2*V^2/W
  c(B=B,W=W,nu=nu,R2=V/W*(nu+1)/(nu+3))
}
z <- cbind(1:3,2:4)
stopifnot(slide_ratio(z)["B"]==.5,slide_ratio(z)["W"]==2)
print(slide_ratio(z))

# MC3 34-35. Direct conditional simulation for the positive-support
# density proportional to exp(-sqrt(theta)).
slice_example <- function(theta,n) {
  draws <- numeric(n)
  for (i in seq_len(n)) {
    log_2z <- log(runif(1))-sqrt(theta)
    theta <- runif(1,0,log_2z^2)
    draws[i] <- theta
  }
  draws
}
stopifnot(all(slice_example(1,100)>=0))
