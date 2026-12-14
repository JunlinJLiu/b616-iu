#' Restricted likelihood selection for a random-coefficient smoother
#'
#' @param X Full-rank fixed-effect design including any intercept.
#' @param Z Random-effect design with common coefficient variance.
#' @param y Response vector.
#' @param grid Positive ratios of residual variance to coefficient variance.
#' @return A b616_result with the selected ratio, grid size, profile negative
#'   twice restricted log likelihood up to a constant, residual variance
#'   estimates for each ratio and the full winning penalized fit.
#' @details Orthogonal contrasts remove the fixed effects. A thin SVD of
#'   the transformed random design diagonalizes the covariance of the
#'   contrasts. The residual variance is profiled out for each ratio.
#' @examples
#' x <- seq(0, 1, length.out = 30)
#' reml_grid(cbind(1,x), cbind(x^2,x^3), sin(5*x), 10^(-4:2))
#' @export
reml_grid <- function(X, Z, y, grid) {
  check_matrix(X)
  check_matrix(Z)
  check_vector(grid,"grid")
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Z)
  y <- checked_values(y,n,"y")
  if (nrow(Z) != n || n <= p || any(grid <= 0))
    stop("Need positive ratios, aligned rows and residual degrees of freedom.", call. = FALSE)
  f <- factor_qr(X)
  block <- apply_qr_reflectors(f, cbind(y,Z), TRUE)[-seq_len(p),,drop=FALSE]
  r <- block[,1L]
  s <- svd(block[,-1L,drop=FALSE],nv=0)
  u <- drop(crossprod(s$u,r))
  ss <- sum((r-s$u %*% u)^2)
  m <- n-p
  if (sum(r^2) <= .Machine$double.eps^2*sum(y^2))
    stop("No estimable residual variance.", call. = FALSE)
  profile <- vapply(grid, function(lambda) {
    v <- s$d^2/lambda
    sigma2 <- (ss + sum(u^2/(1+v)))/m
    c(deviance = m*log(sigma2) + sum(log1p(v)), sigma2 = sigma2)
  }, numeric(2))
  finite_arithmetic(profile,"restricted likelihood")
  k <- which.min(profile[1,])
  D <- cbind(matrix(0,q,p),diag(q))
  fit <- qr_fit(cbind(X,Z),y,D,grid[k])
  new_result("reml", grid[k], "complete", length(grid),
             list(scores = data.frame(lambda = grid,t(profile)), fit = fit))
}
