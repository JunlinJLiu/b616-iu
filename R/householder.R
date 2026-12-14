#' Factor a dense full-column-rank design once
#'
#' Construct a column-pivoted Householder QR of a column-scaled matrix.
#' @param X Finite real matrix with at least as many rows as columns.
#' @param tol Positive relative rank tolerance below one. Columns are first
#' normalized to unit Euclidean norm. A trailing column of norm at most
#' \code{tol} after pivot selection indicates numerical rank deficiency.
#' @return A \code{b616_qr} factor for \code{solve_qr()}. Reflectors and the
#' triangular factor share one matrix. Reuse the object for new responses.
#' @examples
#' X <- cbind(intercept = 1, x = 1:6)
#' factor <- factor_qr(X)
#' solve_qr(factor, cbind(a = 2 + 1:6, b = 3 - 1:6))
#' @export
factor_qr <- function(X, tol = 1e-7) {
  if (!valid_design(X)) stop("X must be a finite real matrix.", call. = FALSE)
  check_scalar(tol, "tol")
  if (tol <= 0 || tol >= 1) stop("tol must lie between zero and one.", call. = FALSE)
  m <- nrow(X)
  p <- ncol(X)
  if (m < p) rank_error("Too few rows for full column rank.")
  packed <- matrix(0, m, p)
  peak <- size <- tau <- numeric(p)
  for (j in seq_len(p)) {
    column <- X[, j]
    peak[j] <- max(abs(column))
    if (peak[j] == 0) rank_error("Design has a zero column.")
    scaled <- column / peak[j]
    size[j] <- sqrt(sum(scaled^2))
    packed[, j] <- scaled / size[j]
  }
  pivot <- seq_len(p)
  for (j in seq_len(p)) {
    rows <- j:m
    active <- j:p
    trailing <- packed[rows, active, drop = FALSE]
    norms <- sqrt(colSums(trailing * trailing))
    best <- which.max(norms)
    length_x <- norms[best]
    if (length_x <= tol) rank_error("Design is numerically rank deficient.")
    target <- active[best]
    if (target != j) {
      swap <- c(j, target)
      packed[, swap] <- packed[, rev(swap), drop = FALSE]
      pivot[swap] <- rev(pivot[swap])
    }
    v <- packed[rows, j]
    diagonal <- if (v[1L] >= 0) -length_x else length_x
    v <- v / (v[1L] - diagonal)
    v[1L] <- 1
    tau[j] <- 1 - packed[j, j] / diagonal
    if (j < p) {
      cols <- (j + 1L):p
      block <- packed[rows, cols, drop = FALSE]
      packed[rows, cols] <- block - tcrossprod(v, tau[j] * drop(crossprod(v, block)))
    }
    packed[rows, j] <- v
    packed[j, j] <- diagonal
  }
  structure(list(packed = packed, tau = tau, pivot = pivot, peak = peak,
                 size = size, columns = colnames(X)), class = "b616_qr")
}

# Apply Q or its transpose to a block without forming a square orthogonal matrix.
apply_qr_reflectors <- function(factor, b, transpose, thin_identity = FALSE) {
  p <- ncol(factor$packed)
  m <- nrow(factor$packed)
  order <- if (transpose) seq_len(p) else rev(seq_len(p))
  for (j in order) {
    rows <- j:m
    cols <- if (thin_identity) j:p else seq_len(ncol(b))
    v <- factor$packed[rows, j]
    v[1L] <- 1
    block <- b[rows, cols, drop = FALSE]
    b[rows, cols] <- block - tcrossprod(v, factor$tau[j] * drop(crossprod(v, block)))
  }
  b
}

#' Solve least squares for one or many responses
#'
#' @param factor A reusable object returned by \code{factor_qr()}.
#' @param y A finite response vector or matrix with one row per design row.
#' @return A coefficient vector for vector input, or a coefficient matrix
#' for matrix input. Rows follow the original design columns.
#' @examples
#' X <- cbind(1, 1:4)
#' solve_qr(factor_qr(X), 3 + 2 * (1:4))
#' @export
solve_qr <- function(factor, y) {
  if (!inherits(factor, "b616_qr")) stop("Expected a b616_qr factor.", call. = FALSE)
  vector_y <- is_real_vector(y)
  b <- if (vector_y) matrix(y, ncol = 1L) else y
  if (!valid_design(b) || nrow(b) != nrow(factor$packed)) {
    stop("y must be finite with one row per design row.", call. = FALSE)
  }
  scale <- response_scale(b)
  rotated <- apply_qr_reflectors(factor, sweep(b, 2L, scale, "/"), transpose = TRUE)
  coef <- triangular_coefficients(factor, rotated, scale)
  if (vector_y) return(drop(coef[, 1L]))
  coef
}

# Each right-hand side has its own units. Avoid scaling ordinary inputs.
response_scale <- function(b) {
  scale <- apply(abs(b), 2L, max)
  scale[scale == 0 | (scale >= 1e-140 & scale <= 1e140)] <- 1
  scale
}

triangular_coefficients <- function(factor, rotated, scale) {
  p <- ncol(factor$packed)
  z <- rotated[seq_len(p), , drop = FALSE]
  for (j in rev(seq_len(p))) {
    z[j, ] <- z[j, ] / factor$packed[j, j]
    if (j > 1L) {
      rows <- seq_len(j - 1L)
      z[rows, ] <- z[rows, , drop = FALSE] - tcrossprod(factor$packed[rows, j], z[j, ])
    }
  }
  coef <- matrix(0, p, ncol(z), dimnames = list(factor$columns, colnames(z)))
  index <- factor$pivot
  z <- z / factor$size[index]
  peak <- factor$peak[index]
  for (j in seq_len(ncol(z))) {
    ratio <- scale[j] / peak
    value <- z[, j] * ratio
    # An extreme ratio can overflow even when the final product fits.
    retry <- !is.finite(ratio) | ratio < .Machine$double.xmin
    value[retry] <- (z[retry, j] * scale[j]) / peak[retry]
    coef[index, j] <- value
  }
  finite_arithmetic(coef, "back substitution")
}

rank_error <- function(message) {
  stop(errorCondition(message, class = "b616_rank_error"))
}
