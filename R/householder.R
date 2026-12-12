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
  if (m < p) stop("Too few rows for full column rank.", call. = FALSE)
  packed <- matrix(0, m, p)
  peak <- size <- tau <- numeric(p)
  for (j in seq_len(p)) {
    column <- X[, j]
    peak[j] <- max(abs(column))
    if (peak[j] == 0) stop("Design has a zero column.", call. = FALSE)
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
    if (length_x <= tol) stop("Design is numerically rank deficient.", call. = FALSE)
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
  rotated <- apply_qr_reflectors(factor, b, transpose = TRUE)
  coef <- triangular_coefficients(factor, rotated)
  if (vector_y) return(drop(coef[, 1L]))
  coef
}

triangular_coefficients <- function(factor, rotated) {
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
  coef[index, ] <- (z / factor$size[index]) / factor$peak[index]
  finite_arithmetic(coef, "back substitution")
}
