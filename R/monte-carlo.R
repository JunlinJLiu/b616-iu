#' Estimate an expectation from independent scalar draws
#'
#' Process draws in bounded batches and merge centered first and second moments.
#' @param draw Function of a positive integer returning that many independent
#'   real draws from the target distribution.
#' @param f Vectorized transform. The default estimates the mean of the draws.
#' @param n Total independent observations. At least two are needed for an SE.
#' @param batch_size Maximum observations per callback; at least one.
#' @return A \code{b616_result} with the sample mean, \code{n_eval = n},
#'   and \code{status = "budget_complete"}. Diagnostics contain
#'   \code{sample_variance} (denominator \code{n - 1}), \code{mc_se}
#'   (sample SD divided by the square root of \code{n}), \code{batches},
#'   and the requested \code{batch_size}.
#' @details Draws must be IID with finite second moment for the reported
#'   Monte Carlo standard error. Control randomness with \code{set.seed()}
#'   before the call. Batches consume the current R random stream in order.
#'   Custom draw functions can depend on the requested batch size.
#' @examples
#' set.seed(616)
#' mc_expect(stats::runif, function(x) x^2, n = 5000)
#' @export
mc_expect <- function(draw, f = identity, n = 10000L, batch_size = 1024L) {
  check_function(draw, "draw")
  check_function(f, "f")
  mc_reduce(draw, function(x) checked_values(f(x), length(x), "f"),
            n, batch_size, "mc_expect")
}

#' Importance sampling for an ordinary integral
#'
#' Estimate the integral of \code{f} with the sample mean of \code{f(X)/q(X)}
#' for independent draws \code{X} from the normalized proposal density \code{q}.
#' @param f Vectorized integrand, including any support restriction.
#' @param draw Function returning IID scalar draws from the proposal.
#' @param density Vectorized normalized proposal density matching \code{draw}.
#'   It must be positive wherever the integrand is nonzero. Values at sampled
#'   points must be finite and strictly positive.
#' @inheritParams mc_expect
#' @return A \code{b616_result} with the integral estimate and the same
#'   diagnostics as \code{mc_expect}, calculated on the weighted contributions.
#'   A finite second moment of these contributions is needed for the MC SE.
#' @examples
#' set.seed(616)
#' importance_integral(function(x) x * sin(x),
#'   draw = function(n) stats::runif(n, 0, pi),
#'   density = function(x) rep(1 / pi, length(x)), n = 5000)
#' @export
importance_integral <- function(f, draw, density, n = 10000L, batch_size = 1024L) {
  check_function(f, "f")
  check_function(draw, "draw")
  check_function(density, "density")
  contribution <- function(x) {
    q <- checked_values(density(x), length(x), "density")
    if (any(q <= 0)) stop("density must be positive at each draw.", call. = FALSE)
    finite_arithmetic(checked_values(f(x), length(x), "f") / q, "importance weights")
  }
  mc_reduce(draw, contribution, n, batch_size, "importance_integral")
}

mc_reduce <- function(draw, contribution, n, batch_size, method) {
  n <- check_count(n, "n", 2L)
  batch_size <- check_count(batch_size, "batch_size")
  count <- 0
  center <- 0
  population_var <- 0
  running_sum <- correction <- 0
  batches <- 0
  while (count < n) {
    k <- as.integer(min(batch_size, n - count))
    x <- checked_values(draw(k), k, "draw")
    y <- contribution(x)
    if (count == 0) origin <- y[1L]
    # Keep the small change in mean across batches on a centered scale.
    offset <- finite_arithmetic(y - origin, "moment offsets")
    batch_mean <- mean(offset)
    batch_var <- centered_variance(offset, batch_mean, k)
    total <- count + k
    if (count == 0) {
      center <- batch_mean
      population_var <- batch_var
    } else {
      delta <- batch_mean - center
      old_fraction <- count / total
      new_fraction <- k / total
      center <- center + delta * new_fraction
      shift <- delta * sqrt(old_fraction * new_fraction)
      population_var <- old_fraction * population_var + new_fraction * batch_var + shift^2
    }
    finite_arithmetic(c(center, population_var), "merged moments")
    # Sum the original contributions independently of the variance origin.
    # Above this bound a nonconstant double sample cannot have finite variance.
    if (abs(origin) <= .Machine$double.xmax / n) {
      part <- block_sum(y)
      next_sum <- running_sum + part[1L]
      error <- if (abs(running_sum) >= abs(part[1L])) {
        (running_sum - next_sum) + part[1L]
      } else {
        (part[1L] - next_sum) + running_sum
      }
      correction <- correction + (error + part[2L])
      running_sum <- next_sum
    }
    count <- total
    batches <- batches + 1
  }
  variance <- finite_arithmetic(population_var * (n / (n - 1)), "sample variance")
  estimate <- if (abs(origin) > .Machine$double.xmax / n) origin else
    running_sum / n + correction / n
  estimate <- finite_arithmetic(estimate, "sample mean")
  new_result(method, estimate, "budget_complete", count,
             list(sample_variance = variance, mc_se = sqrt(variance) / sqrt(n),
                  batches = batches, batch_size = batch_size))
}

# Use R's vector reduction for ordinary chunks; retain a low term when
# cancellation or a wide spread makes the order of addition consequential.
block_sum <- function(x) {
  rough <- sum(x)
  if (length(x) == 1L) return(c(rough, 0))
  mag <- abs(x)
  cutoff <- max(mag) * sqrt(.Machine$double.eps)
  if (abs(rough) > cutoff && !any(mag > 0 & mag < cutoff)) return(c(rough, 0))
  hi <- lo <- 0
  for (value in x) {
    next_hi <- hi + value
    roundoff <- if (abs(hi) >= abs(value)) (hi - next_hi) + value else
      (value - next_hi) + hi
    lo <- lo + roundoff
    hi <- next_hi
  }
  c(hi, lo)
}
