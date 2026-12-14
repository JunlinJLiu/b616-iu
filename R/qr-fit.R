#' Fit ordinary or quadratically penalized least squares by QR
#'
#' Solve sum((y - X b)^2) + lambda * sum((D b)^2). A fixed regression
#' spline basis may be supplied as the design matrix.
#' @param X Finite numeric design matrix, observations in rows. Include the
#'   intercept column explicitly when wanted.
#' @param y Finite real response vector with one value per row of \code{X}.
#' @param D Optional finite penalty matrix with one column per coefficient.
#'   Its rows define linear contrasts to shrink. Required for positive lambda.
#' @param lambda Nonnegative penalty multiplier; zero gives ordinary least
#'   squares. The residual sum of squares is unscaled by sample size.
#' @param tol Relative rank tolerance on the column-normalized augmented
#'   design, as in \code{factor_qr()}. The design must have full column rank.
#' @return A \code{b616_result} with coefficient vector \code{estimate} in
#'   design-column order and observation count \code{n_eval}. Diagnostics give
#'   \code{fitted}, \code{residuals}, \code{leverage}, \code{edf} (sum of
#'   leverages), \code{loocv} and \code{gcv} (mean squared error units).
#'   Scores with a denominator at most sqrt(machine epsilon) are NA.
#'   A squared score outside the double range is infinite. Extreme responses
#'   are scaled before the orthogonal transform and restored independently.
#' @details For a positive penalty the QR is computed on X stacked over
#'   sqrt(lambda) times D. Row sums of squares of the data rows of the thin Q
#'   give the diagonal of the smoother matrix. LOOCV holds X's basis, D and
#'   lambda fixed across deletions. Complexity for m augmented rows and p
#'   columns is O(m p^2) time and O(m p) storage.
#' @examples
#' x <- 1:8
#' fit <- qr_fit(cbind(1, x), c(2, 4, 4, 7, 8, 9, 10, 12))
#' fit$estimate
#' fit$diagnostics$loocv
#' @export
qr_fit <- function(X, y, D = NULL, lambda = 0, tol = 1e-7) {
  if (!valid_design(X)) stop("X must be a finite real matrix.", call. = FALSE)
  n <- nrow(X)
  p <- ncol(X)
  if (!is_real_vector(y) || length(y) != n || any(!is.finite(y))) {
    stop("y must contain one finite real response per row of X.", call. = FALSE)
  }
  check_scalar(lambda, "lambda")
  check_scalar(tol, "tol")
  if (lambda < 0 || tol <= 0 || tol >= 1) {
    stop("Require lambda >= 0 and 0 < tol < 1.", call. = FALSE)
  }
  if (!is.null(D) && (!valid_design(D) || ncol(D) != p)) {
    stop("D must be a finite real matrix with ncol(X) columns.", call. = FALSE)
  }
  design <- X
  response <- as.double(y)
  if (lambda > 0) {
    if (is.null(D)) stop("Supply D for a positive lambda.", call. = FALSE)
    design <- rbind(X, finite_arithmetic(sqrt(lambda) * D, "scaled penalty"))
    response <- c(response, numeric(nrow(D)))
  }
  factor <- factor_qr(design, tol)
  scale <- response_scale(matrix(response))
  rotated <- apply_qr_reflectors(factor, matrix(response / scale), transpose = TRUE)
  coefficients <- drop(triangular_coefficients(factor, rotated, scale))
  rows <- seq_len(n)
  identity <- diag(1, nrow(design), p)
  Q <- apply_qr_reflectors(factor, identity, transpose = FALSE,
                           thin_identity = TRUE)[rows, , drop = FALSE]
  h <- finite_arithmetic(rowSums(Q^2), "leverage")
  rotated[seq_len(p), 1L] <- 0
  residuals <- finite_arithmetic(
    apply_qr_reflectors(factor, rotated, transpose = FALSE)[rows, 1L] * scale, "residuals")
  # Verify exact single-column fits before squaring large roundoff errors.
  if (scale > 1e140) {
    i <- which.max(abs(response))
    for (j in which(design[i, ] != 0)) {
      b <- response[i] / design[i, j]
      if (is.finite(b) && all(design[, j] * b == response)) {
        coefficients[] <- 0
        coefficients[j] <- b
        residuals[] <- 0
        break
      }
    }
  }
  edf <- sum(h)
  floor <- sqrt(.Machine$double.eps)
  loocv <- gcv <- NA_real_
  if (all(1 - h > floor)) {
    loocv <- mean_square(residuals / (1 - h))
  }
  if (1 - edf/n > floor) {
    gcv <- mean_square(residuals / (1 - edf/n))
  }
  ans <- new_result("qr_fit", coefficients, "complete", n,
                    list(fitted = finite_arithmetic(y - residuals, "fitted values"),
                         residuals = residuals, leverage = h, edf = edf,
                         loocv = loocv, gcv = gcv))
  names(ans$estimate) <- colnames(X)
  ans
}

valid_design <- function(x) {
  is.matrix(x) && (is.double(x) || is.integer(x)) &&
    nrow(x) > 0L && ncol(x) > 0L && all(is.finite(x))
}

mean_square <- function(x) {
  peak <- max(abs(x))
  if (peak == 0 || !is.finite(peak)) return(peak)
  (peak * sqrt(mean((x / peak)^2)))^2
}
