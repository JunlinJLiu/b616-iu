library(b616)

set.seed(616)
reference <- stats::runif(2051)^2
after <- stats::runif(1)
for (size in c(1L, 128L, 2051L, 4096L)) {
  set.seed(616)
  taken <- integer()
  sampler <- function(n) {
    taken <<- c(taken, n)
    stats::runif(n)
  }
  res <- mc_expect(sampler, function(x) x^2, length(reference), size)
  stopifnot(abs(res$estimate - mean(reference)) < 1e-13,
            abs(res$diagnostics$sample_variance - var(reference)) < 1e-13,
            abs(res$diagnostics$mc_se - sd(reference)/sqrt(length(reference))) < 1e-14,
            res$n_eval == sum(taken), max(taken) <= size,
            res$status == "budget_complete", length(taken) == ceiling(2051/size),
            res$diagnostics$batches == length(taken), identical(stats::runif(1), after))
}

fixed <- function(n) rep(7, n)
z <- mc_expect(fixed, n = 2, batch_size = 1)
stopifnot(z$estimate == 7, z$diagnostics$mc_se == 0)
set.seed(12)
big <- 1e10 + stats::rnorm(701)
set.seed(12)
stable <- mc_expect(function(n) 1e10 + stats::rnorm(n), n = 701, batch_size = 16)
stopifnot(abs(stable$diagnostics$sample_variance - var(big)) < 1e-6)

# A normalized nonuniform proposal q(x) = 2x on (0, 1).
set.seed(10)
reference <- sqrt(stats::runif(209))
weights <- reference^2 / (2 * reference)
set.seed(10)
imp <- importance_integral(function(x) x^2, function(n) sqrt(stats::runif(n)),
                           function(x) 2*x, n = 209, batch_size = 17)
stopifnot(imp$method == "importance_integral",
          abs(imp$estimate - mean(weights)) < 1e-14,
          abs(imp$diagnostics$mc_se - sd(weights)/sqrt(209)) < 1e-14)

stopifnot(inherits(try(mc_expect(identity, n = 1), silent = TRUE), "try-error"),
          inherits(try(mc_expect(fixed, n = 4, batch_size = 0), silent = TRUE), "try-error"),
          inherits(try(mc_expect(function(n) NA_real_), silent = TRUE), "try-error"),
          inherits(try(mc_expect(fixed, function(x) 1), silent = TRUE), "try-error"),
          inherits(try(mc_expect(fixed, function(x) matrix(x)), silent = TRUE), "try-error"),
          inherits(try(importance_integral(identity, fixed, function(x) x*0, 2),
                       silent = TRUE), "try-error"))
