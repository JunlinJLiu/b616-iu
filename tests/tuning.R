library(b616)
check_grid <- function(X, y, D, grid, criterion = "gcv") {
  ans <- tune_penalty(X, y, D, grid, criterion)
  ref <- vapply(grid, function(lam) {
    d <- qr_fit(X, y, D, lam)$diagnostics
    c(d$edf, d[[criterion]])
  }, numeric(2))
  stopifnot(max(abs(t(as.matrix(ans$diagnostics$scores[, -1])) - ref)) < 1e-9,
            ans$estimate == grid[which.min(ref[2, ])],
            identical(ans$diagnostics$fit, qr_fit(X, y, D, ans$estimate)))
  ans$estimate
}
x <- seq(0, 1, length.out = 41)
X <- bspline_basis(x, c(.25, .5, .75), c(0, 1))
y <- sin(2*pi*x) + .15*cos(31*x)
D <- diff(diag(7), differences=2)
grid <- c(0, .01, .1, 1, 10)
stopifnot(check_grid(X,y,D,grid) == .01, check_grid(X,y,D,grid,"loocv") == 0)
set.seed(616)
X <- matrix(rnorm(41*7), 41)
X[, 3] <- X[, 1] + .04*X[, 3]
s <- c(.01,1e2,2,3,5,1,.5)
check_grid(sweep(X,2,s,"*"), y, sweep(D,2,s,"*"), grid)
X <- cbind(x,x)
a <- tune_penalty(X, y, diag(2), grid)
stopifnot(a$diagnostics$path == "full", is.na(a$diagnostics$scores$gcv[1]),
          inherits(try(tune_penalty(X,y,diag(2),0),silent=TRUE), "try-error"),
          inherits(try(tune_penalty(X,y,diag(2),-1),silent=TRUE), "try-error"))
check_grid(X,y,diag(2),grid[-1])
