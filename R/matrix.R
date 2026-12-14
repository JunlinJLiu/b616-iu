#' Dense matrix decompositions and conditioning
#'
#' @param A Finite numeric matrix. LU, Cholesky and the three condition
#'   numbers require a square matrix.
#' @param tol Relative singular-value threshold for numerical rank.
#' @return \code{factor_lu} gives L, U and row indices pivot such that
#'   \code{A[pivot, ] = L \%*\% U}. \code{factor_cholesky} gives a lower
#'   triangular factor for a symmetric positive definite input.
#'   \code{pseudo_inverse} gives the truncated Moore-Penrose inverse.
#'   \code{matrix_condition} gives 1, 2 and infinity norm condition numbers
#'   (infinite for numerical rank deficiency), rank and singular values.
#' @details Partial row pivoting is used in LU. The spectral methods use
#'   the thin singular vectors from base R. Values at or below tol times
#'   the largest singular value are omitted from the inverse.
#' @examples
#' A <- rbind(c(1, .5), c(.667, .333))
#' matrix_condition(A)
#' factor_lu(A)
#' factor_cholesky(crossprod(A))
#' pseudo_inverse(cbind(A, A))
#' @export
factor_lu <- function(A) {
  check_matrix(A, TRUE)
  n <- nrow(A)
  U <- A
  storage.mode(U) <- "double"
  L <- diag(n)
  pivot <- seq_len(n)
  for (k in seq_len(n)) {
    j <- k - 1L + which.max(abs(U[k:n, k]))
    if (U[j, k] == 0) stop("Singular pivot.", call. = FALSE)
    if (j != k) {
      swap <- c(j, k)
      pivot[swap] <- pivot[rev(swap)]
      U[swap, ] <- U[rev(swap), , drop = FALSE]
      prev <- seq_len(k - 1L)
      L[swap, prev] <- L[rev(swap), prev, drop = FALSE]
    }
    if (k < n) {
      rows <- (k+1L):n
      L[rows, k] <- U[rows, k] / U[k, k]
      U[rows, rows] <- U[rows, rows, drop = FALSE] - tcrossprod(L[rows,k], U[k,rows])
      U[rows, k] <- 0
    }
  }
  list(L = L, U = finite_arithmetic(U, "elimination"), pivot = pivot)
}

#' @rdname factor_lu
#' @export
factor_cholesky <- function(A) {
  check_matrix(A, TRUE)
  if (!isSymmetric(unname(A))) stop("A must be symmetric.", call. = FALSE)
  n <- nrow(A)
  L <- matrix(0, n, n)
  for (k in seq_len(n)) {
    prev <- seq_len(k-1L)
    d <- A[k,k] - sum(L[k,prev]^2)
    if (!is.finite(d) || d <= 0) stop("A must be positive definite.", call. = FALSE)
    L[k,k] <- sqrt(d)
    if (k < n) {
      rows <- (k+1L):n
      v <- L[rows, prev, drop = FALSE] %*% L[k, prev]
      L[rows, k] <- (A[rows,k] - v) / L[k,k]
    }
  }
  L
}

inverse_parts <- function(A, tol) {
  check_scalar(tol, "tol")
  if (tol < 0 || tol >= 1) stop("Require 0 <= tol < 1.", call. = FALSE)
  f <- svd(A)
  keep <- which(f$d > tol*f$d[1L])
  left <- sweep(f$v[, keep, drop = FALSE], 2, f$d[keep], "/")
  B <- tcrossprod(left, f$u[, keep, drop = FALSE])
  list(inverse = finite_arithmetic(B, "inverse"), rank = length(keep), d = f$d)
}

#' @rdname factor_lu
#' @export
pseudo_inverse <- function(A, tol = sqrt(.Machine$double.eps)) {
  check_matrix(A)
  inverse_parts(A, tol)$inverse
}

#' @rdname factor_lu
#' @export
matrix_condition <- function(A, tol = sqrt(.Machine$double.eps)) {
  check_matrix(A, TRUE)
  s <- max(abs(A))
  X <- if (s > 0) A/s else A
  f <- inverse_parts(X, tol)
  k <- c(one = Inf, two = Inf, infinity = Inf)
  if (f$rank == nrow(X)) {
    norms <- function(b) c(max(colSums(abs(b))), max(rowSums(abs(b))))
    k[c(1, 3)] <- norms(X)*norms(f$inverse)
    k[2] <- max(f$d)/min(f$d)
  }
  list(condition = k, rank = f$rank, singular_values = f$d*s)
}
