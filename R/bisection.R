#' Find a bracketed scalar root by bisection
#'
#' @param f Continuous scalar function returning one finite numeric value.
#' @param lower,upper Finite ordered endpoints. An endpoint root is accepted.
#' @param abs_tol,rel_tol Nonnegative location tolerances, at least one positive.
#' @param max_iter Positive integer maximum number of midpoint evaluations.
#' @return A \code{b616_result} with a root estimate, callback count, and
#' diagnostics containing \code{bracket}, \code{radius}, \code{iterations},
#' and \code{f_value}. Status is \code{"converged"}, \code{"max_iter"}, or
#' \code{"precision_limit"} when the bracket cannot be bisected further.
#' The radius bounds location error when the function is continuous and the
#' bracket contains a root.
#' @examples
#' bisect_root(function(x) x^2 - 2, 1, 2)
#' @export
bisect_root <- function(f, lower, upper, abs_tol = 1e-8, rel_tol = 1e-8,
                        max_iter = 100L) {
  check_function(f, "f")
  check_scalar(lower, "lower")
  check_scalar(upper, "upper")
  check_scalar(abs_tol, "abs_tol")
  check_scalar(rel_tol, "rel_tol")
  if (lower >= upper || min(abs_tol, rel_tol) < 0 || max(abs_tol, rel_tol) == 0) {
    stop("Require lower < upper and valid positive location tolerance.", call. = FALSE)
  }
  max_iter <- check_count(max_iter, "max_iter")
  lo <- as.double(lower)
  hi <- as.double(upper)
  evaluate <- function(x) checked_values(f(x), 1L, "f")
  finish <- function(point, value, status, calls, iterations, a, b) {
    new_result("bisection", point, status, calls,
               list(bracket = c(a, b), radius = max(point - a, b - point),
                    iterations = iterations, f_value = value))
  }
  flo <- evaluate(lo)
  if (flo == 0) return(finish(lo, flo, "converged", 1, 0L, lo, lo))
  fhi <- evaluate(hi)
  if (fhi == 0) return(finish(hi, fhi, "converged", 2, 0L, hi, hi))
  if (sign(flo) == sign(fhi)) stop("Endpoint values must have opposite signs.", call. = FALSE)
  for (i in seq_len(max_iter)) {
    mid <- if (lo < 0 && hi > 0) lo / 2 + hi / 2 else lo + (hi - lo) / 2
    radius <- max(mid - lo, hi - mid)
    threshold <- max(abs_tol, rel_tol * abs(mid))
    if (mid == lo || mid == hi) {
      value <- if (mid == lo) flo else fhi
      status <- if (radius <= threshold) "converged" else "precision_limit"
      return(finish(mid, value, status, 1 + as.double(i), i - 1L, lo, hi))
    }
    value <- evaluate(mid)
    if (value == 0) return(finish(mid, value, "converged", 2 + as.double(i), i, mid, mid))
    if (radius <= threshold || i == max_iter) {
      status <- if (radius <= threshold) "converged" else "max_iter"
      return(finish(mid, value, status, 2 + as.double(i), i, lo, hi))
    }
    if (sign(value) == sign(flo)) {
      lo <- mid
      flo <- value
    } else {
      hi <- mid
      fhi <- value
    }
  }
}
