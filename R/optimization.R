#' Unconstrained minimization with backtracking
#'
#' @param fn Scalar objective. Nonfinite trial values cause step halving.
#' @param gradient Function returning a gradient vector.
#' @param start Initial finite parameter vector.
#' @param method Inverse BFGS, steepest descent, Newton, inverse SR1 or shifted Newton.
#' @param hessian Hessian function for Newton or shifted Newton.
#' @param tol Absolute infinity norm threshold for the gradient.
#' @param max_iter Maximum accepted steps.
#' @return A b616_result with parameters, objective evaluation count,
#'   objective trace, gradient, gradient_calls and iterations. Status is
#'   converged, max_iter or line_search_failed.
#' @details Armijo backtracking halves the step up to 40 times. A singular
#'   or non-descent Newton direction falls back to the negative gradient.
#' @examples
#' minimize_fn(function(x) sum(x^2), function(x) 2*x, c(1, 2))
#' @export
minimize_fn <- function(fn, gradient, start, method = c("bfgs","gradient","newton", "sr1", "shifted"),
                        hessian = NULL, tol = 1e-7, max_iter = 200L) {
  method <- match.arg(method)
  check_function(fn, "fn")
  check_function(gradient, "gradient")
  if (method %in% c("newton","shifted")) check_function(hessian, "hessian")
  check_vector(start, "start")
  positive(tol, "tol")
  max_iter <- check_count(max_iter, "max_iter")
  p <- length(start)
  x <- as.double(start)
  value <- checked_values(fn(x), 1, "fn")
  g <- checked_values(gradient(x), p, "gradient")
  calls <- 1
  steps <- 0L
  history <- numeric(max_iter + 1)
  history[1L] <- value
  if (method %in% c("bfgs","sr1")) H <- diag(p)
  status <- "max_iter"
  while (steps < max_iter && max(abs(g)) > tol) {
    d <- switch(method, gradient = -g, sr1 = , bfgs = -drop(H %*% g), shifted = , newton = {
      A <- hessian(x)
      check_matrix(A, TRUE)
      if (nrow(A) != p) stop("Incorrect Hessian size.", call. = FALSE)
      if (method=="shifted") {
        if (!isSymmetric(unname(A))) stop("Expected symmetric Hessian.",call.=FALSE)
        if (!tryCatch({factor_cholesky(A); TRUE},error=function(e) FALSE)) {
          radius <- rowSums(abs(A))-abs(diag(A))
          diag(A) <- diag(A)+max(radius-diag(A))+max(1,max(abs(A)))*1e-5
        }
      }
      tryCatch(solve_qr(factor_qr(A), -g), b616_rank_error = function(e) -g)
    })
    if (!is.finite(sum(d*g)) || sum(d*g) >= 0) d <- -g
    accepted <- FALSE
    for (a in 2^-(0:40)) {
      trial <- x + a*d
      if (any(!is.finite(trial)) || all(trial == x)) next
      v <- fn(trial)
      calls <- calls + 1
      if (!is_real_vector(v) || length(v) != 1) stop("fn must return a scalar.", call. = FALSE)
      if (is.finite(v) && v <= value + 1e-4*a*sum(g*d)) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted) {
      status <- "line_search_failed"
      break
    }
    next_g <- checked_values(gradient(trial), p, "gradient")
    if (method=="sr1") {
      y <- next_g-g
      r <- trial-x-drop(H%*%y)
      den <- sum(r*y)
      if (abs(den)>1e-8*sqrt(sum(r^2)*sum(y^2))) H <- H+tcrossprod(r)/den
    }
    if (method == "bfgs") {
      s <- trial-x
      y <- next_g-g
      sy <- sum(s*y)
      if (sy > 1e-12*sqrt(sum(s^2)*sum(y^2))) {
        Hy <- drop(H %*% y)
        H <- H + (1+sum(y*Hy)/sy)*tcrossprod(s)/sy -
          (tcrossprod(s,Hy) + tcrossprod(Hy,s))/sy
      }
    }
    x <- trial
    g <- next_g
    value <- v
    steps <- steps + 1L
    history[steps+1L] <- value
  }
  if (max(abs(g)) <= tol) status <- "converged"
  new_result(method, x, status, calls, list(value = value, gradient = g,
    gradient_calls = steps+1L, iterations = steps, trace = history[seq_len(steps+1L)]))
}
