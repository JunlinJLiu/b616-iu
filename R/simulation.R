#' Scalar simulation from uniforms and rejection sampling
#'
#' @param n Requested number of observations.
#' @param seed Integer Park-Miller state in 1 through 2147483646.
#' @param quantile Vectorized inverse distribution function.
#' @param uniform Uniform generator taking a sample size.
#' @param draw Proposal generator taking a sample size.
#' @param log_accept Vectorized log acceptance ratio, log target minus log
#'   proposal minus log envelope constant. May be minus infinity.
#' @param max_draws Proposal budget.
#' @param batch_size Proposal batch limit.
#' @return \code{lcg_uniform} gives uniforms and the last state for
#'   continuation. \code{inverse_sample} gives a numeric vector.
#'   \code{rejection_sample} gives a b616_result with accepted draws, proposal
#'   count and rate. Status max_draws flags a partial sample.
#' @details The teaching LCG is deterministic and independent of R's seed.
#'   All other methods use the caller's stream. The envelope must hold over
#'   the whole target support. Only sampled violations can be detected.
#' @examples
#' lcg_uniform(3, 1)
#' set.seed(616)
#' inverse_sample(5, function(u) -log1p(-u))
#' rejection_sample(20, stats::runif, log)
#' @export
lcg_uniform <- function(n, seed = 1L) {
  n <- check_count(n, "n")
  state <- as.double(check_count(seed, "seed", 1, 2147483646))
  x <- numeric(n)
  for (i in seq_len(n)) {
    state <- (16807*state) %% 2147483647
    x[i] <- state/2147483647
  }
  list(draws = x, state = state)
}

#' @rdname lcg_uniform
#' @export
inverse_sample <- function(n, quantile, uniform = stats::runif) {
  n <- check_count(n, "n")
  check_function(quantile, "quantile")
  check_function(uniform, "uniform")
  u <- checked_values(uniform(n), n, "uniform")
  if (any(u <= 0 | u >= 1)) stop("Uniform draws must lie in (0,1).", call. = FALSE)
  checked_values(quantile(u), n, "quantile")
}

#' @rdname lcg_uniform
#' @export
rejection_sample <- function(n, draw, log_accept, max_draws = 1000000L,
                             batch_size = 1024L) {
  n <- check_count(n, "n")
  max_draws <- check_count(max_draws, "max_draws")
  batch_size <- check_count(batch_size, "batch_size")
  check_function(draw, "draw")
  check_function(log_accept, "log_accept")
  x <- numeric(min(n,max_draws))
  count <- used <- 0
  while (count < n && used < max_draws) {
    k <- min(n-count, max_draws-used, batch_size)
    z <- checked_values(draw(k), k, "draw")
    a <- log_accept(z)
    if (!is_real_vector(a) || length(a) != k || anyNA(a) || any(a > 0))
      stop("Invalid log acceptance ratio or envelope.", call. = FALSE)
    keep <- z[log(stats::runif(k)) <= a]
    x[count+seq_along(keep)] <- keep
    count <- count+length(keep)
    used <- used+k
  }
  new_result("rejection", x[seq_len(count)], if (count == n) "complete" else "max_draws",
             used, list(accepted = count, rate = count/used))
}

#' Monte Carlo variance reduction and importance resampling
#'
#' @param f Vectorized integrand on the unit interval.
#' @param pairs Independent uniform pairs (one uniform and its complement).
#' @param values Numeric contributions or particles.
#' @param control Observed control variate, paired with values.
#' @param expectation Known control mean.
#' @param coefficient Fixed coefficient or NULL to estimate by regression.
#' @param log_weights Log importance ratios, allowing negative infinity.
#' @param n Number of particles to resample with replacement.
#' @return A b616_result. Antithetic estimation reports the mean, point
#'   count and pair-based mc_se. Control adjustment reports the adjusted
#'   mean, sample size, coefficient and mc_se (asymptotic for a fitted
#'   coefficient). Resampling gives the resampled particles, input count,
#'   weight effective sample size, normalized weights and weighted mean.
#' @examples
#' set.seed(616)
#' antithetic_mc(identity, 100)
#' control_mc(1:5, 1:5, 3)
#' importance_resample(1:3, log(c(.2, .3, .5)))
#' @export
antithetic_mc <- function(f, pairs = 5000L) {
  check_function(f, "f")
  g <- function(u) {
    a <- checked_values(f(u), length(u), "f")
    b <- checked_values(f(1-u), length(u), "f")
    a/2+b/2
  }
  ans <- mc_expect(stats::runif, g, pairs)
  ans$method <- "antithetic"
  ans$n_eval <- 2*ans$n_eval
  ans$diagnostics$pairs <- pairs
  ans
}

#' @rdname antithetic_mc
#' @export
control_mc <- function(values, control, expectation, coefficient = NULL) {
  check_vector(values, "values", 2L)
  n <- length(values)
  control <- checked_values(control, n, "control")
  check_scalar(expectation, "expectation")
  if (is.null(coefficient)) {
    u <- control-mean(control)
    if (all(u == 0) || n < 3) stop("Need variation and at least three pairs.", call. = FALSE)
    coefficient <- sum((values-mean(values))*u)/sum(u^2)
  }
  check_scalar(coefficient, "coefficient")
  z <- values-coefficient*(control-expectation)
  new_result("control", mean(z), "complete", n, list(coefficient = coefficient,
             mc_se = sqrt(sample_variance(z)$estimate/n)))
}

#' @rdname antithetic_mc
#' @export
importance_resample <- function(values, log_weights, n = length(values)) {
  check_vector(values, "values")
  n <- check_count(n, "n")
  if (length(values) != length(log_weights)) stop("Weight length mismatch.", call. = FALSE)
  w <- normalize_log_weights(log_weights)
  ix <- sample.int(length(w), n, replace = TRUE, prob = w)
  new_result("sir", values[ix], "budget_complete", length(w),
             list(weights = w, ess = 1/sum(w^2), weighted_mean = sum(w*values)))
}
