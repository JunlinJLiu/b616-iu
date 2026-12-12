#' Construct a clamped B-spline basis on a fixed interval
#'
#' @param x Finite real evaluation points within the closed boundary interval.
#' @param knots Sorted interior knots. Multiplicity up to degree + 1 is allowed.
#' @param boundary Two increasing finite endpoints. Defaults to the range of x.
#' @param degree Nonnegative polynomial degree; cubic (3) by default.
#' @param compact Logical. Return only the active columns and their weights.
#' @return By default, a matrix with length(x) rows and
#' length(knots) + degree + 1 columns, including the full intercept space.
#' With compact=TRUE, a list with \code{first} (first active column per row),
#' \code{weights} (degree + 1 consecutive entries per row) and \code{n_basis}.
#' @details Cox-de Boor recursion is evaluated only on the knot span containing
#' each point. Interior ties use the span on the right. The last boundary is
#' included in the final span. Extrapolation is unsupported.
#' @examples
#' x <- seq(0, 1, length.out = 21)
#' B <- bspline_basis(x, knots = c(.25, .5, .75), boundary = c(0, 1))
#' range(rowSums(B))
#' @export
bspline_basis <- function(x, knots = numeric(), boundary = range(x),
                          degree = 3L, compact = FALSE) {
  if (!is_real_vector(x) || !length(x) || any(!is.finite(x))) {
    stop("x must contain finite real points.", call. = FALSE)
  }
  if (!is_real_vector(boundary) || length(boundary) != 2L ||
      any(!is.finite(boundary)) || boundary[1L] >= boundary[2L] ||
      !is.finite(as.double(boundary[2L]) - boundary[1L])) {
    stop("boundary must define a finite positive width.", call. = FALSE)
  }
  if (any(x < boundary[1L] | x > boundary[2L])) {
    stop("x lies outside the boundary interval.", call. = FALSE)
  }
  degree <- check_count(degree, "degree", 0L, .Machine$integer.max - 1L)
  if (!identical(compact, FALSE) && !identical(compact, TRUE)) {
    stop("compact must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_real_vector(knots) || any(!is.finite(knots)) || is.unsorted(knots) ||
      any(knots <= boundary[1L] | knots >= boundary[2L]) ||
      any(rle(knots)$lengths > degree + 1L)) {
    stop("Supply sorted interior knots of multiplicity at most degree + 1.", call. = FALSE)
  }
  order <- degree + 1L
  grid <- as.double(c(rep(boundary[1L], order), knots, rep(boundary[2L], order)))
  p <- length(grid) - order
  span <- pmin.int(p, findInterval(x, grid))
  first <- span - degree
  weights <- matrix(0, length(x), order)
  weights[, 1L] <- 1
  for (j in seq_len(degree)) {
    saved <- numeric(length(x))
    for (k in seq_len(j)) {
      hi <- grid[span + k]
      lo <- grid[span + k - j]
      width <- hi - lo
      old <- weights[, k]
      weights[, k] <- saved + ((hi - x) / width) * old
      saved <- ((x - lo) / width) * old
    }
    weights[, j + 1L] <- saved
  }
  if (compact) return(list(first = first, weights = weights, n_basis = p))
  basis <- matrix(0, length(x), p)
  rows <- seq_along(x)
  for (j in seq_len(order)) basis[cbind(rows, first + (j - 1L))] <- weights[, j]
  basis
}
