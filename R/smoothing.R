#' Local regression and kernel density estimation
#'
#' @param x Finite observed predictor values.
#' @param y One response per observation.
#' @param bandwidth Positive bandwidth in the units of x.
#' @param at Evaluation points. At training points in original order
#'   local regression also computes leverage and LOOCV.
#' @param degree Zero for Nadaraya-Watson, one for local linear regression.
#' @param kernel Gaussian, Epanechnikov, uniform, biweight or triangular. Uniform uses strict interior support.
#' @return A b616_result containing values at the requested points and
#'   number of evaluation points. Local fits with no usable neighborhood
#'   are NA and produce partial status. LOOCV is NA for unit leverage.
#'   The density integrates to one over the real line with no boundary correction.
#' @examples
#' x <- seq(-1, 1, length.out = 20)
#' local_fit(x, x^2, .3)
#' kernel_density(x, .3, at = c(-1, 0, 1))
#' @export
local_fit <- function(x, y, bandwidth, at = x, degree = 1L,
                      kernel = c("gaussian","epanechnikov", "uniform", "biweight", "triangular")) {
  check_vector(x, "x")
  check_vector(at, "at")
  positive(bandwidth, "bandwidth")
  degree <- check_count(degree, "degree", 0, 1)
  kernel <- match.arg(kernel)
  y <- checked_values(y, length(x), "y")
  training <- length(x) == length(at) && all(x == at)
  values <- h <- rep(NA_real_, length(at))
  for (i in seq_along(at)) {
    u <- (as.double(x)-at[i])/bandwidth
    w <- kernel_weight(u, kernel)
    idx <- which(w > 0)
    if (length(idx) <= degree) next
    w <- w[idx]/sum(w[idx])
    if (degree == 1) {
      center <- sum(w*u[idx])
      v <- u[idx]-center
      ss <- sum(w*v^2)
      if (ss <= .Machine$double.eps*sum(w*u[idx]^2)) next
      w <- w*(1-center*v/ss)
    }
    values[i] <- sum(w*y[idx])
    if (training) h[i] <- w[match(i,idx)]
  }
  cv <- if (training && all(is.finite(h)) && all(1-h > sqrt(.Machine$double.eps)))
    mean_square((y-values)/(1-h)) else NA_real_
  new_result("local_fit", values, if (anyNA(values)) "partial" else "complete",
             length(at), list(at = at, leverage = if (training) h, loocv = cv))
}

kernel_weight <- function(u,kernel) {
  switch(kernel, gaussian = exp(-.5*u^2)/sqrt(2*pi),
         epanechnikov = .75*pmax(0,1-u^2), uniform = .5*(abs(u)<1),
         biweight = (15/16)*pmax(0,1-u^2)^2, triangular = pmax(0,1-abs(u)))
}

#' @rdname local_fit
#' @export
kernel_density <- function(x, bandwidth, at = x, kernel = c("gaussian","epanechnikov", "uniform", "biweight", "triangular")) {
  check_vector(x, "x")
  check_vector(at, "at")
  positive(bandwidth, "bandwidth")
  kernel <- match.arg(kernel)
  values <- vapply(at, function(a) mean(kernel_weight((as.double(x)-a)/bandwidth,
                                                      kernel))/bandwidth, numeric(1))
  new_result("kde", finite_arithmetic(values,"density"), "complete",
             length(at), list(at = at, bandwidth = bandwidth))
}

#' Truncated power and natural cubic spline designs
#'
#' @param x Finite evaluation points.
#' @param knots Strictly increasing interior knots.
#' @param degree Positive polynomial degree through ten.
#' @param boundary Ordered boundary knots for the natural spline.
#' @return Design matrix with intercept. Natural cubic splines have linear
#'   tails. The basis spans the same space as other natural spline bases
#'   but column parameterizations can differ.
#' @examples
#' truncated_basis(0:6, c(2,4))
#' natural_basis(0:6, c(2,4), c(0,6))
#' @export
truncated_basis <- function(x, knots = numeric(), degree = 3L) {
  check_vector(x, "x")
  check_vector(knots, "knots", 0)
  if (is.unsorted(knots, strictly = TRUE)) stop("Unordered knots.", call. = FALSE)
  degree <- check_count(degree, "degree", 1, 10)
  B <- outer(as.double(x), 0:degree, "^")
  if (length(knots)) B <- cbind(B, pmax(outer(as.double(x),knots,"-"),0)^degree)
  finite_arithmetic(B, "power basis")
}

#' @rdname truncated_basis
#' @export
natural_basis <- function(x, knots = numeric(), boundary = range(x)) {
  check_vector(x, "x")
  check_vector(knots, "knots", 0)
  t <- c(checked_values(boundary,2,"boundary")[1],knots,boundary[2])
  if (is.unsorted(t, strictly = TRUE)) stop("Knots must be interior and ordered.", call. = FALSE)
  X <- cbind(1,as.double(x))
  if (!length(knots)) return(X)
  last <- t[length(t)]
  d <- function(k) (pmax(x-k,0)^3-pmax(x-last,0)^3)/(last-k)
  base <- d(t[length(t)-1L])
  B <- vapply(t[seq_along(knots)], function(k) d(k)-base, numeric(length(x)))
  finite_arithmetic(cbind(X,matrix(B,nrow=length(x))), "natural spline")
}
