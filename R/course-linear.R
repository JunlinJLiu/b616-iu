#' Solve a dense system by substitution or successive corrections
#'
#' @param A Finite square coefficient matrix.
#' @param rhs Right hand side vector or matrix with one column per system.
#' @param method Pivoted LU, Cholesky, LU refinement, Gauss-Seidel or SOR.
#' @param start Optional starting values for stationary iteration, default zero.
#' @param omega Relaxation for SOR strictly between zero and two.
#' @param tol Relative residual tolerance with a unit absolute scale.
#' @param max_iter Maximum refinement steps or stationary sweeps.
#' @return A b616_result with solution, update count and maximum residual.
#'   Direct methods report complete. Iterations report converged or max_iter.
#' @details Direct methods use O(n cubed) factorization and O(n squared)
#'   per right hand side. Refinement reuses LU and uses double precision.
#'   Stationary sweeps require nonzero diagonal and need not converge.
#' @examples
#' linear_system(rbind(c(4,1),c(1,3)), c(1,2), method="sor", omega=1.1)
#' @export
linear_system <- function(A, rhs, method = c("lu","cholesky","refine","gauss_seidel","sor"),
                          start = NULL, omega = 1, tol = 1e-9, max_iter = 500L) {
  check_matrix(A, TRUE)
  n <- nrow(A)
  method <- match.arg(method)
  positive(tol, "tol")
  max_iter <- check_count(max_iter, "max_iter")
  vector <- is_real_vector(rhs)
  block <- function(x) {
    if (is_real_vector(x)) x <- matrix(x)
    check_matrix(x)
    if (nrow(x) != n) stop("Incorrect row count.", call. = FALSE)
    storage.mode(x) <- "double"
    x
  }
  B <- block(rhs)
  stationary <- method %in% c("gauss_seidel","sor")
  if (stationary) {
    positive(omega,"omega")
    if (omega >= 2 || any(diag(A)==0)) stop("Invalid relaxation or diagonal.",call.=FALSE)
    if (method == "gauss_seidel") omega <- 1
    x <- if (is.null(start)) B*0 else block(start)
    if (ncol(x)!=ncol(B)) stop("Incorrect initial shape.", call.=FALSE)
  } else {
    if (method == "cholesky") {
      L <- factor_cholesky(A)
      U <- t(L)
      pivot <- seq_len(n)
    } else {
      f <- factor_lu(A)
      L <- f$L
      U <- f$U
      pivot <- f$pivot
    }
    substitute_rhs <- function(z) {
      z <- z[pivot,,drop=FALSE]
      for (i in seq_len(n)) {
        j <- seq_len(i-1L)
        z[i,] <- (z[i,]-drop(L[i,j,drop=FALSE] %*% z[j,,drop=FALSE]))/L[i,i]
      }
      for (i in n:1L) {
        j <- i+seq_len(n-i)
        z[i,] <- (z[i,]-drop(U[i,j,drop=FALSE] %*% z[j,,drop=FALSE]))/U[i,i]
      }
      finite_arithmetic(z,"triangular substitution")
    }
    x <- substitute_rhs(B)
  }
  steps <- 0L
  repeat {
    residual <- finite_arithmetic(B-A%*%x,"linear residual")
    if (!stationary && method != "refine") { status <- "complete"; break }
    if (all(apply(abs(residual),2,max) <= tol*pmax(1,apply(abs(B),2,max)))) {
      status <- "converged"
      break
    }
    if (steps == max_iter) { status <- "max_iter"; break }
    if (stationary) {
      for (i in seq_len(n)) {
        j <- seq_len(n)[-i]
        next_x <- (B[i,]-drop(A[i,j,drop=FALSE]%*%x[j,,drop=FALSE]))/A[i,i]
        x[i,] <- x[i,]+omega*(next_x-x[i,])
      }
    } else x <- x+substitute_rhs(residual)
    steps <- steps+1L
  }
  new_result(method, if (vector) as.vector(x) else x, status, steps,
             list(max_residual=max(abs(residual))))
}

#' Integrated curvature factor for a cubic B-spline
#'
#' @param knots Strictly increasing interior knots, matching bspline_basis.
#' @param boundary Two increasing boundary knots.
#' @return A contrast matrix D for qr_fit and tune_penalty. Its crossproduct
#'   is the exact integrated product of the basis second derivatives.
#' @details Differentiate the clamped coefficients twice. Integrate each
#'   piecewise linear derivative product with two Gauss points per interval.
#'   Storage and work are quadratic in the number of knots.
#' @examples
#' x <- 0:6
#' B <- bspline_basis(x, 1:5)
#' D <- curvature_factor(1:5, range(x))
#' qr_fit(B, sin(x), D, lambda=.1)
#' @export
curvature_factor <- function(knots = numeric(), boundary = c(0,1)) {
  boundary <- checked_values(boundary,2,"boundary")
  check_vector(knots, "knots", 0)
  t <- c(boundary[1],knots,boundary[2])
  if (is.unsorted(t,strictly=TRUE) || !is.finite(diff(boundary)))
    stop("Require ordered distinct breakpoints.",call.=FALSE)
  grid <- c(rep(t[1],3),t,rep(t[length(t)],3))
  M <- diag(length(t)+2L)
  for (degree in 3:2) {
    j <- seq_len(nrow(M)-1L)
    M <- (M[j+1L,,drop=FALSE]-M[j,,drop=FALSE])*
         (degree/(grid[j+degree+1L]-grid[j+1L]))
    grid <- grid[-c(1L,length(grid))]
  }
  h <- diff(t)
  j <- seq_along(h)
  rows <- function(a) sqrt(h/2)*((1-a)*M[j,,drop=FALSE]+a*M[j+1L,,drop=FALSE])
  finite_arithmetic(rbind(rows(.5-.5/sqrt(3)),rows(.5+.5/sqrt(3))),"curvature")
}
