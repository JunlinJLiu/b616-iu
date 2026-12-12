# Rscript --vanilla development/kernel-benchmark.R with b616 installed
library(b616)
set.seed(616)
X <- matrix(stats::rnorm(600 * 12), 600, 12)
Y <- matrix(stats::rnorm(600 * 16), 600, 16)
factored <- function() solve_qr(factor_qr(X), Y)
repeated <- function() vapply(seq_len(ncol(Y)), function(j)
  solve_qr(factor_qr(X), Y[, j]), numeric(ncol(X)))
builtin <- function() stats::lm.fit(X, Y)$coefficients
stopifnot(max(abs(factored() - repeated())) < 1e-12,
          max(abs(factored() - builtin())) < 1e-12)
timed <- function(fun, reps = 5L, calls = 3L) {
  fun()
  median(replicate(reps, unname(system.time({
    for (i in seq_len(calls)) fun()
  }, gcFirst = FALSE)["elapsed"]) * 1000/calls))
}
print(c(block_ms = timed(factored), refactor_ms = timed(repeated),
        builtin_ms = timed(builtin, calls=100L)))
x <- seq(0, 1, length.out = 12000)
knots <- seq(0, 1, length.out = 82)[-c(1, 82)]
dense <- function() bspline_basis(x, knots, c(0, 1))
compact <- function() bspline_basis(x, knots, c(0, 1), compact = TRUE)
d <- dense()
s <- compact()
stopifnot(ncol(d) == 84, ncol(s$weights) == 4,
          max(abs(rowSums(s$weights) - 1)) < 1e-14)
print(c(dense_bytes=as.numeric(object.size(d)), compact_bytes=as.numeric(object.size(s)),
        dense_ms=timed(dense), compact_ms=timed(compact)))
cat(R.version.string, "\n")
