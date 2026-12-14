library(b616)
s <- solve_system(function(x) x^2-c(2,3), function(x) diag(2*x), c(.1,.1))
stopifnot(s$status=="converged",max(abs(s$estimate-sqrt(c(2,3))))<1e-8,
          solve_system(identity,function(x) matrix(0),1)$status=="singular")
set.seed(616)
x <- rnorm(100)
X <- cbind(1,x)
y <- rbinom(100,1,plogis(.5+x))
id <- rep(1:25,each=4)
r <- gee_logit(X,y,id)
a <- glm(y~x,family=binomial())
p <- fitted(a)
bread <- solve(crossprod(X,X*(p*(1-p))))
U <- rowsum(X*(y-p),id)
stopifnot(r$status=="converged",max(abs(r$estimate-coef(a)))<1e-7,
          max(abs(r$diagnostics$covariance-bread%*%crossprod(U)%*%bread))<1e-7)
for (radius in c(1,3,10)) {
  a <- dogleg_step(c(10,10),diag(c(2,10)),radius)
  stopifnot(abs(sum(a$estimate^2)-min(radius^2,26))<1e-9,
            a$diagnostics$predicted_reduction>0)
}
stopifnot(inherits(try(dogleg_step(1,matrix(-1),1),silent=TRUE),"try-error"),
          inherits(try(gee_logit(X,y,rep(1,100)),silent=TRUE),"try-error"))
