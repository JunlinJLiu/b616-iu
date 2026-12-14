library(b616)
cnt <- c(125,18,20,34)
p <- function(x) c(2+x,1-x,1-x,x)/4
dp <- c(1,-1,-1,1)/4
score <- function(x) sum(cnt*dp/p(x))
ll <- function(x) sum(cnt*log(p(x)))
exact <- (15+sqrt(15^2+4*197*68))/(2*197)
for (method in c("newton","fisher","secant")) {
  a <- b <- 0
  answer <- solve_root(function(x) { a <<- a+1; score(x) },1e-8,1-1e-8,
    function(x) {
      b <<- b+1
      if (method=="newton") -sum(cnt*(dp/p(x))^2) else sum(cnt)*sum(dp^2/p(x))
    },method)
  stopifnot(answer$status=="converged",abs(answer$estimate-exact)<1e-11,
    abs(answer$estimate-optimize(ll,c(.01,.99),maximum=TRUE,tol=1e-10)$maximum)<1e-7,
    a==answer$n_eval, b==answer$diagnostics$derivative_calls)
}
f <- function(x) x^2 - 2
stopifnot(solve_root(f,0,2,function(x) 0)$status=="converged",
          solve_root(f,0,2,function(x) NA_real_,max_iter=1)$status=="max_iter",
          inherits(try(solve_root(f,0,1,identity),silent=TRUE),"try-error"),
          inherits(try(solve_root(log,0,2,identity),silent=TRUE),"try-error"))
r <- fixed_point(function(x) x^3-1,1.5,TRUE)
stopifnot(r$status=="converged",abs(r$estimate^3-r$estimate-1)<1e-8,
          fixed_point(function(x) x+1,0,max_iter=3)$status=="max_iter")
for (m in c("newton","bfgs","gradient")) {
  r <- minimize_fn(function(x) sum(c(1,5)*x^2), function(x) c(2,10)*x,c(5,1),
                   m, function(x) diag(c(2,10)))
  stopifnot(r$status=="converged",max(abs(r$estimate))<1e-6,
            all(diff(r$diagnostics$trace)<=0))
}
stopifnot(minimize_fn(function(x) if (x==0) 1 else Inf, function(x) 1,0)$status==
          "line_search_failed")
