#' Gaussian quadrature for a finite integral or a standard normal mean
#'
#' @param n Order from 1 through 128.
#' @param rule Legendre on [-1,1] or Hermite scaled for standard normal expectation.
#' @param f Vectorized integrand.
#' @param lower,upper Finite integration limits for the Legendre rule.
#' @return \code{gauss_rule} gives nodes and weights. \code{gauss_integrate}
#'   gives a b616_result with a fixed-order estimate, point count and
#'   transformed nodes and weights. Equal bounds cost zero evaluations.
#' @details Golub-Welsch construction via a symmetric Jacobi matrix. Exact
#'   for polynomials through degree 2n-1 in exact arithmetic. No error test.
#' @examples
#' gauss_integrate(function(x) x*sin(x), 0, pi)
#' g <- gauss_rule(8, "normal")
#' sum(g$weights*g$nodes^4)
#' @export
gauss_rule <- function(n = 8L, rule = c("legendre", "normal")) {
  n <- check_count(n, "n", 1, 128)
  rule <- match.arg(rule)
  J <- matrix(0, n, n)
  j <- seq_len(n-1L)
  J[cbind(j+1L,j)] <- if (rule == "normal") sqrt(j) else j/sqrt(4*j^2-1)
  e <- eigen(J + t(J), symmetric = TRUE)
  ix <- rev(seq_len(n))
  nodes <- e$values[ix]
  weights <- 2*e$vectors[1,ix]^2
  if (rule == "normal") {
    # Eigenvector entries in the far tails can round to zero. The reciprocal
    # sum of squared orthonormal Hermite polynomials retains these weights.
    previous <- numeric(n)
    current <- total <- rep(1,n)
    for (k in j) {
      next_poly <- (nodes*current-sqrt(k-1)*previous)/sqrt(k)
      total <- total+next_poly^2
      previous <- current
      current <- next_poly
    }
    weights <- 1/total
  }
  list(nodes = nodes, weights = weights)
}

#' @rdname gauss_rule
#' @export
gauss_integrate <- function(f, lower, upper, n = 8L) {
  check_function(f, "f")
  check_scalar(lower, "lower")
  check_scalar(upper, "upper")
  g <- gauss_rule(n)
  if (lower == upper) return(new_result("legendre", 0, "complete", 0,
                                       list(nodes = numeric(), weights = numeric())))
  half <- upper/2 - lower/2
  g$nodes <- (upper/2 + lower/2) + half*g$nodes
  g$weights <- g$weights*half
  if (anyDuplicated(g$nodes) || any(g$nodes == lower | g$nodes == upper))
    stop("Unresolved quadrature nodes.", call. = FALSE)
  value <- sum(g$weights * checked_values(f(g$nodes), n, "f"))
  new_result("legendre", finite_arithmetic(value,"integral"), "complete", n, g)
}
