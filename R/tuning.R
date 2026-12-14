#' Choose a quadratic penalty on a fixed grid
#'
#' @inheritParams qr_fit
#' @param grid Nonempty vector of nonnegative penalty multipliers.
#' @param criterion Generalized or leave-one-out cross-validation.
#' @return A b616_result with selected multiplier, number of candidates,
#'   and diagnostics containing the scores table, selected row, computation
#'   path and full winning fit. Ties select the first minimum. Rank failures
#'   and undefined scores are skipped. If none remain an error is raised.
#' @details GCV reuses one scaled, pivoted factorization of X. LOOCV and
#'   rank-deficient X use the full augmented estimator for each candidate.
#' @examples
#' x <- seq(0, 1, length.out = 25)
#' X <- cbind(1, x, x^2)
#' tune_penalty(X, sin(x), diag(3), c(0, .1, 1))
#' @export
tune_penalty <- function(X, y, D, grid, criterion = c("gcv", "loocv"), tol = 1e-7) {
  criterion <- match.arg(criterion)
  check_matrix(X)
  check_matrix(D)
  check_vector(grid, "grid")
  check_scalar(tol, "tol")
  n <- nrow(X)
  p <- ncol(X)
  y <- checked_values(y, n, "y")
  if (any(grid < 0) || ncol(D) != p || tol <= 0 || tol >= 1)
    stop("Check grid, D columns and rank tolerance.", call. = FALSE)
  original <- if (criterion == "gcv")
    tryCatch(factor_qr(X, tol), b616_rank_error = function(e) NULL)
  if (!is.null(original)) {
    top <- seq_len(p)
    units <- response_scale(matrix(y))
    rotated <- apply_qr_reflectors(original, matrix(y / units), TRUE)
    z <- rotated[top, 1L]
    orthogonal <- sum(rotated[-top, 1L]^2)
    R <- original$packed[top, , drop = FALSE]
    R[lower.tri(R)] <- 0
    ix <- original$pivot
    penalty <- sweep(D[, ix, drop = FALSE], 2L, original$peak[ix], "/")
    penalty <- sweep(penalty, 2L, original$size[ix], "/")
    if (any(!is.finite(penalty)) || units > 1e140) original <- NULL
  }
  score <- function(lambda) {
    if (is.null(original)) {
      d <- qr_fit(X, y, D, lambda, tol)$diagnostics
      return(c(d$edf, d[[criterion]]))
    }
    rss <- orthogonal
    edf <- p
    if (lambda > 0) {
      small <- factor_qr(rbind(R, sqrt(lambda) * penalty), tol)
      Q <- apply_qr_reflectors(small, diag(1, nrow(small$packed), p), FALSE, TRUE)
      U <- Q[top, , drop = FALSE]
      edf <- sum(U^2)
      rss <- rss + sum((z - U %*% crossprod(U, z))^2)
    }
    gap <- 1 - edf/n
    value <- if (gap > sqrt(.Machine$double.eps)) (sqrt(rss/n) * units / gap)^2 else NA_real_
    c(edf, value)
  }
  values <- vapply(grid, function(lam)
    tryCatch(score(lam), b616_rank_error = function(e) c(NA_real_, NA_real_)), numeric(2))
  scores <- data.frame(lambda = grid, edf = values[1, ])
  scores[[criterion]] <- values[2, ]
  idx <- which(is.finite(values[2, ]))
  if (!length(idx)) stop("No identifiable fit with a finite score.", call. = FALSE)
  best <- idx[which.min(values[2, idx])]
  fit <- qr_fit(X, y, D, grid[best], tol)
  new_result(paste0("tune_", criterion), grid[best], "complete", length(grid),
             list(scores = scores, selected = best, fit = fit,
                  path = if (is.null(original)) "full" else "reduced"))
}
