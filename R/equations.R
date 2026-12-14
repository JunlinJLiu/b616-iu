#' Damped Newton systems and marginal logistic regression
#'
#' @param f Function returning the vector of estimating equations.
#' @param jacobian Function returning its square derivative matrix, or NULL for forward differences.
#' @param start Finite starting parameters.
#' @param tol Positive absolute tolerance on the largest equation residual.
#' @param max_iter Maximum Newton updates.
#' @param X Full-column-rank numeric design with explicit intercept if needed.
#' @param y Binary responses.
#' @param cluster Group identifier for each observation.
#' @return A b616_result with parameters, equation evaluations, residuals
#'   and iteration count. Status is converged, singular, line_search_failed
#'   or max_iter. On convergence GEE adds fitted probabilities and a
#'   cluster-robust sandwich covariance without small-sample corrections.
#' @details Newton uses pivoted QR and backtracking on the squared residual.
#'   Logistic GEE uses working independence. Independent clusters and a
#'   correctly specified marginal mean are assumed.
#' @examples
#' solve_system(function(x) x^2-c(2,3), function(x) diag(2*x), c(1,1))
#' gee_logit(cbind(1,1:8), c(0,0,1,0,1,1,0,1), rep(1:4,each=2))
#' @export
solve_system <- function(f, jacobian, start, tol = 1e-8, max_iter = 100L) {
  check_function(f,"f")
  if (!is.null(jacobian)) check_function(jacobian,"jacobian")
  check_vector(start,"start")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  p <- length(start)
  x <- as.double(start)
  r <- checked_values(f(x),p,"f")
  calls <- 1
  steps <- 0L
  status <- "max_iter"
  while (steps < max_iter && max(abs(r)) > tol) {
    if (is.null(jacobian)) {
      J <- matrix(0,p,p)
      for (j in seq_len(p)) {
        z <- x
        z[j] <- x[j]+sqrt(.Machine$double.eps)*max(1,abs(x[j]))
        J[,j] <- (checked_values(f(z),p,"f")-r)/(z[j]-x[j])
        calls <- calls+1
      }
    } else J <- jacobian(x)
    check_matrix(J,TRUE)
    if (nrow(J) != p) stop("Wrong Jacobian dimension.", call. = FALSE)
    d <- tryCatch(solve_qr(factor_qr(J),-r), b616_rank_error = function(e) NULL)
    if (is.null(d)) {
      status <- "singular"
      break
    }
    ok <- FALSE
    for (a in 2^-(0:40)) {
      z <- x+a*d
      if (any(!is.finite(z)) || all(z == x)) next
      v <- f(z)
      calls <- calls+1
      if (!is_real_vector(v) || length(v) != p)
        stop("Incorrect equation dimensions.", call. = FALSE)
      if (all(is.finite(v)) && mean_square(v) < mean_square(r)) {
        ok <- TRUE
        break
      }
    }
    if (!ok) {
      status <- "line_search_failed"
      break
    }
    steps <- steps+1L
    r <- v
    x <- z
  }
  if (max(abs(r)) <= tol) status <- "converged"
  new_result("newton_system", x, status, calls, list(residual = r, iterations = steps))
}

#' @rdname solve_system
#' @export
gee_logit <- function(X, y, cluster, start = numeric(ncol(X)), tol = 1e-8,
                      max_iter = 100L) {
  check_matrix(X)
  y <- checked_values(y,nrow(X),"y")
  start <- checked_values(start,ncol(X),"start")
  if (!all(y %in% c(0,1)) || length(cluster) != nrow(X) || anyNA(cluster) ||
      !is.atomic(cluster) || !is.null(dim(cluster)) || length(unique(cluster)) < 2L)
    stop("Require binary responses and at least two clusters.", call. = FALSE)
  factor_qr(X)
  mu <- function(b) stats::plogis(drop(X %*% b))
  f <- function(b) as.vector(crossprod(X,y-mu(b)))
  J <- function(b) {
    p <- mu(b)
    -crossprod(X, X*(p*(1-p)))
  }
  r <- solve_system(f,J,start,tol,max_iter)
  r$method <- "gee_logit"
  if (r$status == "converged") {
    fitted <- mu(r$estimate)
    scores <- rowsum(X*(y-fitted),cluster)
    bread <- tryCatch(factor_qr(-J(r$estimate)), b616_rank_error = function(e) NULL)
    if (is.null(bread)) {
      r$status <- "singular"
    } else {
      influences <- solve_qr(bread,t(scores))
      r$diagnostics$covariance <- tcrossprod(influences)
      r$diagnostics$fitted <- fitted
    }
  }
  r
}

#' Trust-region dogleg step for a positive definite quadratic
#'
#' @param gradient Gradient at the current iterate.
#' @param hessian Symmetric positive definite Hessian.
#' @param radius Positive Euclidean radius.
#' @return A b616_result with the proposed step, one model evaluation,
#'   predicted reduction and status newton, cauchy or dogleg.
#' @details Use the Newton step inside the ball. Otherwise follow the
#'   negative gradient to the Cauchy point and then toward the Newton
#'   solution until reaching the sphere.
#' @examples
#' dogleg_step(c(10,10), diag(c(2,10)), 3)
#' @export
dogleg_step <- function(gradient, hessian, radius) {
  check_vector(gradient,"gradient")
  check_matrix(hessian,TRUE)
  positive(radius,"radius")
  if (length(gradient) != nrow(hessian)) stop("Invalid dimensions.", call. = FALSE)
  factor_cholesky(hessian)
  g <- as.double(gradient)
  s <- solve_qr(factor_qr(hessian),-g)
  status <- "newton"
  if (sum(s^2) > radius^2) {
    cauchy <- -g*(sum(g^2)/sum(g*(hessian %*% g)))
    if (sum(cauchy^2) >= radius^2) {
      s <- -radius*g/sqrt(sum(g^2))
      status <- "cauchy"
    } else {
      d <- s-cauchy
      b <- sum(cauchy*d)
      a <- sum(d^2)
      delta <- radius^2-sum(cauchy^2)
      t <- delta/(b+sqrt(b^2+a*delta))
      s <- cauchy + t*d
      status <- "dogleg"
    }
  }
  reduction <- -sum(g*s)-.5*sum(s*(hessian %*% s))
  new_result("trust_region",s,status,1,list(predicted_reduction = reduction))
}
