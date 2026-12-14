#' Integrate a smooth function on a finite interval
#'
#' Composite trapezoidal, Simpson, and Romberg rules share a nested grid.
#' Each refinement calls the integrand on the newly introduced midpoints.
#' @param f Vectorized real integrand returning one finite value for each point.
#' @param lower,upper Finite bounds. Reversing them reverses the integral's sign.
#' @param method One of \code{"simpson"} (default), \code{"trapezoid"}, or
#'   \code{"romberg"}.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances.
#'   At least one must be positive. Stop when the error indicator is at most
#'   \code{max(abs_tol, rel_tol * abs(estimate))}.
#' @param max_levels Maximum number of grid doublings, from 2 to 20. Level
#'   \code{k} has \code{2^k} panels. Default 16 permits 65,537 evaluations.
#' @param min_levels Require this many grid doublings before accepting a
#'   small indicator. Default four resolves the HW stress case with four
#'   full periods. A smaller budget returns \code{"max_levels"}.
#' @return A \code{b616_result} with signed \code{estimate}, distinct-point
#'   count \code{n_eval}, and \code{status} equal to \code{"converged"} or
#'   \code{"max_levels"}. Diagnostics contain \code{levels}, \code{panels},
#'   \code{error_indicator}, and the final \code{threshold}. Equal bounds
#'   give zero with no evaluations.
#' @details For trapezoidal and Simpson rules the indicator divides successive
#' differences by 3 and 15, respectively. Romberg uses the absolute change
#' between consecutive diagonal extrapolants. These indicators assume a
#' sufficiently resolved smooth integrand and do not bound true error.
#' Split the interval at known discontinuities or localized features. Extreme
#' scales that overflow arithmetic or collapse grid points raise an error.
#' @examples
#' quad_integrate(function(x) x * sin(x), 0, pi)
#' quad_integrate(exp, 0, 1, method = "romberg")
#' @export
quad_integrate <- function(f, lower, upper,
                           method = c("simpson", "trapezoid", "romberg"),
                           abs_tol = 1e-8, rel_tol = 1e-6, max_levels = 16L,
                           min_levels = 4L) {
  method <- match.arg(method)
  check_function(f, "f")
  check_scalar(lower, "lower")
  check_scalar(upper, "upper")
  check_scalar(abs_tol, "abs_tol")
  check_scalar(rel_tol, "rel_tol")
  if (min(abs_tol, rel_tol) < 0 || max(abs_tol, rel_tol) == 0) {
    stop("Tolerances must be nonnegative and at least one positive.", call. = FALSE)
  }
  max_levels <- check_count(max_levels, "max_levels", 2L, 20L)
  min_levels <- check_count(min_levels, "min_levels", 1L, 20L)
  if (lower == upper) {
    return(new_result(method, 0, "converged", 0,
                      list(levels = 0L, panels = 0, error_indicator = 0,
                           threshold = abs_tol)))
  }

  width <- finite_arithmetic(as.double(upper) - as.double(lower), "interval width")
  endpoints <- checked_values(f(c(lower, upper)), 2L, "f")
  trapezoid <- finite_arithmetic(width * mean(endpoints), "initial trapezoid")
  previous <- if (method == "simpson") NA_real_ else trapezoid
  row <- trapezoid
  status <- "max_levels"
  for (level in seq_len(max_levels)) {
    panels <- 2^level
    step <- width / panels
    odd <- seq.int(1, panels - 1, by = 2)
    nodes <- lower + odd * step
    # Each midpoint must lie strictly between its two coarse-grid neighbors.
    left <- lower + (odd - 1) * step
    right <- lower + (odd + 1) * step
    right[length(right)] <- upper
    if (any(nodes == left | nodes == right) || any(!is.finite(nodes))) {
      stop("Grid points coincide at floating-point precision.", call. = FALSE)
    }
    values <- checked_values(f(nodes), length(nodes), "f")
    refined <- finite_arithmetic(trapezoid / 2 + (width / 2) * mean(values),
                                 "trapezoid refinement")
    estimate <- switch(method,
      trapezoid = refined,
      simpson = refined + (refined - trapezoid) / 3,
      romberg = {
        next_row <- numeric(level + 1L)
        next_row[1L] <- refined
        for (j in seq_len(level)) {
          next_row[j + 1L] <- next_row[j] + (next_row[j] - row[j]) / (4^j - 1)
        }
        row <- next_row
        row[level + 1L]
      })
    estimate <- finite_arithmetic(estimate, "quadrature extrapolation")
    divisor <- switch(method, trapezoid = 3, simpson = 15, romberg = 1)
    indicator <- abs(estimate - previous) / divisor
    threshold <- finite_arithmetic(max(abs_tol, rel_tol * abs(estimate)), "tolerance")
    if (level >= min_levels && is.finite(indicator) && indicator <= threshold) {
      status <- "converged"
      break
    }
    previous <- estimate
    trapezoid <- refined
  }
  new_result(method, estimate, status, panels + 1,
             list(levels = level, panels = panels, error_indicator = indicator,
                  threshold = threshold))
}
