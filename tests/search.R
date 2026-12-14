library(b616)
for (method in c("brent","illinois","false_position")) {
  a <- bracket_root(function(x) x^2-2,0,2,method)
  stopifnot(a$status=="converged",abs(a$estimate-sqrt(2))<1e-8)
}
a <- bracket_root(function(x) x^10-1,0,2)
stopifnot(abs(a$estimate-1)<1e-8,bracket_root(identity,-1,0)$n_eval==2,
          bracket_root(function(x) x^2-2,0,2,max_iter=1)$status=="max_iter",
          inherits(try(bracket_root(exp,0,1),silent=TRUE),"try-error"))
r <- simplex_min(function(x) (1-x[1])^2+100*(x[2]-x[1]^2)^2,c(-1.2,1))
g <- golden_min(function(x) cos(x),0,5)
stopifnot(r$status=="converged",max(abs(r$estimate-1))<1e-5,
          g$status=="converged",abs(g$estimate-pi)<1e-7,
          abs(laplace_integral(function(x) -x^2/2,0,1)$estimate-sqrt(2*pi))<1e-12,
          inherits(try(laplace_integral(identity,0,0),silent=TRUE),"try-error"))
