#' Bracketed Newton, Fisher scoring or secant iteration
#'
#' @inheritParams bisect_root
#' @param derivative For Newton, the derivative of f. For Fisher, the
#'   positive expected information when f is the log likelihood score.
#' @param method Select Newton, Fisher scoring, or a secant update.
#' @param start Optional interior point. The default is the midpoint.
#' @param tol Positive tolerance on the absolute residual and relative
#'   correction. An exact zero terminates immediately.
#' @return A b616_result with root estimate, count of f evaluations,
#'   final bracket, f_value, derivative_calls, fallbacks and iterations.
#'   Status is converged, precision_limit or max_iter. The budget counts
#'   interior evaluations. A nonfinite slope or inadmissible step triggers
#'   bisection. Nonfinite function values raise an error.
#' @examples
#' solve_root(function(x) x^2-2, 0, 2, function(x) 2*x)
#' solve_root(function(x) 2-x, 0, 3, function(x) 1, "fisher")
#' @export
solve_root <- function(f, lower, upper, derivative = NULL,
                       method = c("newton", "fisher", "secant"), start = NULL,
                       tol = 1e-10, max_iter = 100L) {
  method <- match.arg(method)
  check_function(f, "f")
  if (method != "secant") check_function(derivative, "derivative")
  check_scalar(lower, "lower")
  check_scalar(upper, "upper")
  if (lower >= upper) stop("Unordered interval.", call. = FALSE)
  positive(tol, "tol")
  max_iter <- check_count(max_iter, "max_iter")
  lo <- as.double(lower)
  hi <- as.double(upper)
  midpoint <- function() if (lo < 0 && hi > 0) lo/2 + hi/2 else lo + (hi-lo)/2
  if (!is.null(start)) {
    check_scalar(start, "start")
    if (start <= lo || start >= hi) stop("start must be interior.", call. = FALSE)
  }
  calls <- deriv <- fallback <- iteration <- 0
  evaluate <- function(x) {
    calls <<- calls + 1
    checked_values(f(x), 1L, "f")
  }
  finish <- function(x, fx, status) {
    new_result(method, x, status, calls, list(f_value = fx, bracket = c(lo, hi),
      iterations = iteration, derivative_calls = deriv, fallbacks = fallback))
  }
  fl <- evaluate(lo)
  if (fl == 0) return(finish(lo, fl, "converged"))
  fh <- evaluate(hi)
  if (fh == 0) return(finish(hi, fh, "converged"))
  if (sign(fl) == sign(fh)) stop("Expected a sign change.", call. = FALSE)
  x <- if (is.null(start)) midpoint() else as.double(start)
  last <- lo
  old <- fl
  for (i in seq_len(max_iter)) {
    if (x == lo || x == hi)
      return(finish(x, if (x == lo) fl else fh, "precision_limit"))
    iteration <- i
    fx <- evaluate(x)
    if (fx == 0) return(finish(x, fx, "converged"))
    if (sign(fx) == sign(fl)) {
      lo <- x
      fl <- fx
    } else {
      hi <- x
      fh <- fx
    }
    if (method == "secant") {
      slope <- (fx-old)/(x-last)
    } else {
      slope <- derivative(x)
      deriv <- deriv + 1
      if (!is_real_vector(slope) || length(slope) != 1L)
        stop("derivative must return a scalar.", call. = FALSE)
      if (method == "fisher") slope <- if (is.finite(slope) && slope > 0) -slope else NA_real_
    }
    step <- if (is.finite(slope) && slope != 0) -fx/slope else Inf
    if (abs(fx) <= tol && min(abs(step), abs(x-last), hi-lo) <= tol*max(1,abs(x)))
      return(finish(x, fx, "converged"))
    if (i == max_iter) return(finish(x, fx, "max_iter"))
    last <- x
    old <- fx
    x <- last + step
    if (!is.finite(x) || x <= lo || x >= hi || abs(step) > .8*(hi-lo)) {
      fallback <- fallback + 1
      x <- midpoint()
    }
  }
}

#' Scalar fixed point iteration with optional Aitken acceleration
#'
#' @param g A finite scalar mapping.
#' @param start Initial scalar.
#' @param accelerate Apply a delta-squared step when the denominator is usable.
#' @param tol Positive absolute tolerance on the fixed point residual.
#' @param max_iter Maximum number of residual checks.
#' @return A b616_result with the last checked point, mapping calls, residual
#'   and iteration count. Status is converged or max_iter.
#' @examples
#' fixed_point(cos, 1, TRUE)
#' @export
fixed_point <- function(g, start, accelerate = FALSE, tol = 1e-8, max_iter = 100L) {
  check_function(g, "g")
  check_scalar(start, "start")
  check_flag(accelerate, "accelerate")
  positive(tol, "tol")
  max_iter <- check_count(max_iter, "max_iter")
  x <- as.double(start)
  count <- 0
  for (i in seq_len(max_iter)) {
    y <- checked_values(g(x), 1, "g")
    count <- count + 1
    r <- y-x
    if (abs(r) <= tol || i == max_iter) break
    if (accelerate) {
      z <- checked_values(g(y), 1, "g")
      count <- count + 1
      den <- (z-y)-r
      if (abs(den) > .Machine$double.eps*max(abs(r), abs(z-y))) {
        a <- x - r*(r/den)
        if (is.finite(a)) y <- a
      }
    }
    x <- y
  }
  new_result("fixed_point", x, if (abs(r) <= tol) "converged" else "max_iter",
             count, list(residual = r, iterations = i))
}
