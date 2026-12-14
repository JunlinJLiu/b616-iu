#' Exact EM and Monte Carlo EM for a Poisson-exponential mixture
#'
#' @param y Nonnegative integer counts from conditionally Poisson observations
#'   whose individual rates are independent exponential variables of mean theta.
#' @param start Positive initial theta.
#' @param draws Zero for exact EM. A positive integer requests that many
#'   independent replicates per E-step using the conditional gamma sum.
#' @param tol Relative stopping tolerance for exact EM.
#' @param max_iter Update budget. MCEM always uses the full budget.
#' @return A b616_result with fitted theta, number of updates, path and
#'   marginal log likelihood including the initial point, simulated replicate
#'   count and analytic MLE. At an interior MLE diagnostics also give
#'   the observed information (complete minus missing information)
#'   and the associated standard error. All-zero counts give the boundary MLE zero.
#' @examples
#' poisson_em(c(0, 1, 2, 5))
#' set.seed(616)
#' poisson_em(c(0, 1, 2, 5), draws = 2000)
#' @export
poisson_em <- function(y, start = 1, draws = 0L, tol = 1e-9, max_iter = 200L) {
  check_counts(y)
  positive(start, "start")
  positive(tol, "tol")
  draws <- check_count(draws, "draws", 0L)
  max_iter <- check_count(max_iter, "max_iter")
  n <- length(y)
  S <- sum(y)
  path <- numeric(max_iter+1)
  path[1L] <- start
  status <- if (draws) "budget_complete" else "max_iter"
  if (S == 0) {
    path <- 0
    k <- 0L
    status <- "boundary"
  } else {
    for (k in seq_len(max_iter)) {
      t <- path[k]
      scale <- t/(1+t)
      path[k+1L] <- if (draws) {
        stats::rgamma(1L, shape = draws*(S+n), scale = scale)/(n*as.double(draws))
      } else (1+S/n)*scale
      if (!is.finite(path[k+1L]) || path[k+1L] <= 0)
        stop("E-step outside the representable range.", call. = FALSE)
      if (!draws && abs(path[k+1L]-t) <= tol*t) {
        status <- "converged"
        break
      }
    }
    path <- path[seq_len(k+1L)]
  }
  ll <- if (S == 0) 0 else S*log(path) - (S+n)*log1p(path)
  mle <- S/n
  info <- if (S > 0) n/(mle*(1+mle)) else NA_real_
  new_result(if (draws) "poisson_mcem" else "poisson_em", path[k+1L], status, k,
             list(path = path, loglik = ll, replicates = k*as.double(draws),
                  mle = mle, information = info, se = 1/sqrt(info)))
}

check_counts <- function(y) {
  check_vector(y, "counts")
  if (any(y < 0 | y != floor(y))) stop("Expected nonnegative counts.", call. = FALSE)
}

#' EM for grouped logistic responses with a shared normal intercept
#'
#' @param x Finite predictor, one value per independent subject.
#' @param successes,trials Number of successes and positive number of trials per subject.
#' @param start Initial common slope.
#' @param bounds Ordered pair bracketing the M-step roots and initial slope.
#' @param order Standard normal quadrature order.
#' @param tol Positive absolute tolerance on the change in slope.
#' @param max_iter Maximum number of M-steps.
#' @return A b616_result with slope, number of M-steps, parameter path,
#'   approximate log likelihood (without binomial constants), and final
#'   conditional node probabilities by subject. Status is converged or max_iter.
#' @details The logit equals x times the slope plus a standard normal random
#'   intercept. The E-step uses normalized log weights. Each M-step solves a
#'   bracketed score equation. An unbracketed or unresolved M-step raises an error.
#' @examples
#' logit_em(c(-1, 1, 2), c(1, 2, 3), rep(4, 3))
#' @export
logit_em <- function(x, successes, trials, start = 0, bounds = c(-8,8),
                     order = 40L, tol = 1e-9, max_iter = 100L) {
  check_vector(x, "x")
  check_counts(successes)
  check_counts(trials)
  check_scalar(start, "start")
  positive(tol, "tol")
  max_iter <- check_count(max_iter, "max_iter")
  bounds <- checked_values(bounds, 2, "bounds")
  if (length(successes) != length(x) || length(trials) != length(x) ||
      any(successes > trials | trials < 1) || all(x == 0) ||
      start <= bounds[1] || start >= bounds[2])
    stop("Check data, start and bounds.", call. = FALSE)
  g <- gauss_rule(order, "normal")
  eta <- function(b) outer(x*b, g$nodes, "+")
  post <- function(b) {
    u <- eta(b)
    lp <- successes*stats::plogis(u, log.p = TRUE) +
      (trials-successes)*stats::plogis(-u, log.p = TRUE)
    a <- sweep(lp, 2L, log(g$weights), "+")
    peak <- apply(a, 1L, max)
    w <- exp(a-peak)
    list(prob = w/rowSums(w), ll = sum(peak + log(rowSums(w))))
  }
  path <- ll <- numeric(max_iter+1)
  path[1] <- start
  z <- post(start)
  ll[1] <- z$ll
  status <- "max_iter"
  for (k in seq_len(max_iter)) {
    score <- function(b) sum(z$prob*x*(successes-trials*stats::plogis(eta(b))))
    r <- bisect_root(score, bounds[1], bounds[2], min(tol/10,1e-12), 0)
    if (r$status != "converged") stop("Unresolved M-step.", call. = FALSE)
    path[k+1L] <- r$estimate
    z <- post(r$estimate)
    ll[k+1L] <- z$ll
    if (abs(path[k+1L]-path[k]) <= tol) {
      status <- "converged"
      break
    }
  }
  ix <- seq_len(k+1L)
  new_result("logit_em", path[k+1L], status, k,
             list(path = path[ix], loglik = ll[ix], probabilities = z$prob))
}
