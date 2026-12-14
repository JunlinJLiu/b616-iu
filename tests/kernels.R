library(b616)

near <- function(a, b, tol = 1e-10) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
}
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

set.seed(616)
X <- matrix(rnorm(120 * 6), 120, 6)
X[, 2] <- X[, 1] + 1e-4 * X[, 2]
X <- sweep(X, 2, c(1, 1, 1e-20, 2, 1e15, 3), "*")
Y <- cbind(a = rnorm(120), b = rnorm(120), c = rep(1, 120))
fac <- factor_qr(X)
beta <- solve_qr(fac, Y)
ref <- lm.fit(X, Y, tol = 1e-9)
stopifnot(near(X %*% beta, ref$fitted.values, 1e-8),
          near(X %*% solve_qr(fac, Y[, 1]), ref$fitted.values[, 1], 1e-8),
          identical(dim(solve_qr(fac, Y[, 1, drop = FALSE])), c(6L, 1L)),
          identical(dim(solve_qr(factor_qr(matrix(2, 1, 1)), matrix(4, 1, 1))), c(1L,1L)),
          near(solve_qr(factor_qr(matrix(1:3, 3, 1)), 2*(1:3)), 2),
          near(solve_qr(factor_qr(matrix(1e-300, 2, 1)), rep(2e-300, 2)), 2),
          fails(factor_qr(cbind(X[, 1], X[, 1]))), fails(solve_qr(fac, 1:7)))
# A wide unpenalized design becomes identifiable under a ridge penalty.
wide <- matrix(1:6, 2, 3)
ridge <- qr_fit(wide, c(3, -1), diag(3), 1)
stopifnot(near(ridge$estimate, solve(crossprod(wide) + diag(3), crossprod(wide, c(3, -1)))))

x <- c(1, .3, 0, .5, .2, .5 + 1e-12)
for (degree in 1:4) {
  knots <- c(.2, rep(.5, degree + 1L), .75)
  B <- bspline_basis(x, knots, c(0, 1), degree)
  oracle <- splines::bs(x, knots = knots, Boundary.knots = c(0, 1),
                        degree = degree, intercept = TRUE)
  active <- bspline_basis(x, knots, c(0, 1), degree, compact = TRUE)
  restored <- matrix(0, length(x), active$n_basis)
  for (j in seq_len(degree + 1L)) {
    restored[cbind(seq_along(x), active$first + j - 1L)] <- active$weights[, j]
  }
  stopifnot(near(B, oracle), near(B, restored), near(rowSums(B), rep(1, length(x))))
}
stopifnot(near(bspline_basis(c(0,.5,1), .5, c(0,1), 0), rbind(c(1,0),c(0,1),c(0,1))),
          fails(bspline_basis(-1, boundary=c(0,1))),
          fails(bspline_basis(0.5, c(.3,.3), c(0,1), degree=0)))

stopifnot(near(log_sum_exp(c(0, -40)), log1p(exp(-40)), 1e-30),
          identical(log_sum_exp(numeric()), -Inf),
          near(log_sum_exp(c(-1000, -1000)), -1000 + log(2)),
          near(normalize_log_weights(c(1e300, 1e300, -Inf)), c(.5,.5,0)),
          fails(normalize_log_weights(c(-Inf,-Inf))), fails(log_sum_exp(NA_real_)))

seen <- numeric()
ans <- bisect_root(function(x) { seen <<- c(seen, x); cos(x) - x }, 0, 1)
oracle <- uniroot(function(x) cos(x) - x, c(0, 1), tol = 1e-13)$root
stopifnot(ans$status == "converged", length(seen) == ans$n_eval, !anyDuplicated(seen),
          abs(ans$estimate - oracle) <= ans$diagnostics$radius + 1e-13,
          bisect_root(identity, -1e308, 1e308)$estimate == 0,
          bisect_root(identity, 0, 2)$n_eval == 1, bisect_root(identity, -2, 0)$n_eval == 2,
          bisect_root(function(x) x^2-2, 1, 2, max_iter=1)$status == "max_iter",
          fails(bisect_root(function(x) x^2 + 1, -1, 1)))
adj <- bisect_root(function(x) if (x == 1) -1 else 1, 1, 1+.Machine$double.eps,
                   abs_tol = 1e-30, rel_tol = 0)
stopifnot(adj$status == "precision_limit", adj$n_eval == 2)

# The population variance can be representable even when an unscaled M2 overflows.
k <- 0
opposite <- function(n) {
  out <- rep(c(-1e153, 1e153), length.out = n + k)[k + seq_len(n)]
  k <<- k + n
  out
}
large <- mc_expect(opposite, n=400, batch_size=37)
stopifnot(near(large$diagnostics$sample_variance / 1e306, 400/399))

for (size in 1:3) {
  for (terms in list(c(1e140, -1e140, 1), c(1e140, 1, -1e140))) {
    index <- 0L
    feed <- function(n) {
      values <- terms[index + seq_len(n)]
      index <<- index + n
      values
    }
    stopifnot(near(mc_expect(feed, n=3, batch_size=size)$estimate, 1/3))
  }
}
stopifnot(mc_expect(function(k) rep(.Machine$double.xmax, k), n=3)$estimate ==
            .Machine$double.xmax)

X <- matrix(1, 2, 1)
Y <- matrix(rep(c(1e308, 4, 1e-308), each=2), 2)
stopifnot(near(solve_qr(factor_qr(X), Y) / Y[1, ], rep(1, 3)),
          fails(solve_qr(factor_qr(X * .1), Y[, 1])))
fit <- qr_fit(X, Y[, 1])
stopifnot(near(fit$estimate / 1e308, 1), near(fit$diagnostics$fitted / 1e308, c(1, 1)),
          all(fit$diagnostics$residuals == 0), fit$diagnostics$gcv == 0,
          fit$diagnostics$loocv == 0)
