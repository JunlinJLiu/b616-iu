#' Markov chain sampling and batch means
#'
#' @param log_target Scalar log density up to an additive constant. Use
#'   minus infinity off support. Initial log density must be finite.
#' @param start Initial state, scalar except for Gibbs.
#' @param propose A draw given current state, default normal random walk.
#' @param log_q Log proposal density function of (destination, origin).
#'   Omit only for symmetric proposals.
#' @param conditionals List of scalar full-conditional generators taking
#'   the entire current state.
#' @param scan Update all coordinates in order or one uniform random coordinate per transition.
#' @param n Retained states, at least four.
#' @param burn Number of initial transitions discarded.
#' @param width Positive initial slice bracket width.
#' @param limit Maximum expansions per side and shrinkage attempts per
#'   slice. Exhaustion raises an error.
#' @param chain A numeric vector or a matrix with one state per row.
#' @param batch_size Length of each complete nonoverlapping batch.
#' @return Samplers return a b616_result containing retained draws, count
#'   of transitions including burn-in, and a summary per coordinate. MH
#'   adds the fraction accepted over all transitions. Slice and MH report
#'   target evaluations. \code{chain_summary} returns a data frame of
#'   means, standard deviations, batch-means mc_se, approximate ess and
#'   batch counts. An unresolved or constant chain has undefined ess.
#' @details Batch means use complete batches only. Means and marginal SDs
#'   include all draws. Reliable inference needs adequate mixing and many
#'   batches longer than the dependence scale. A fixed budget does not
#'   certify convergence. Set the seed before sampling.
#' @examples
#' set.seed(616)
#' lp <- function(x) -x^2/2
#' mh_sample(lp, 0, n = 1000)$diagnostics$summary
#' slice_sample(lp, 0, n = 100)$diagnostics$summary
#' gibbs_sample(list(function(x) stats::rnorm(1)), 0, n = 100)
#' chain_summary(stats::rnorm(100))
#' @export
chain_summary <- function(chain, batch_size = floor(sqrt(NROW(chain)))) {
  if (is_real_vector(chain)) chain <- matrix(chain)
  check_matrix(chain)
  n <- nrow(chain)
  size <- check_count(batch_size, "batch_size", 2, floor(n/2))
  batches <- floor(n/size)
  d <- vapply(seq_len(ncol(chain)), function(j) {
    x <- chain[,j]
    b <- colMeans(matrix(x[seq_len(batches*size)], nrow = size))
    v <- sample_variance(x)$estimate
    long <- size*sample_variance(b)$estimate
    c(mean = mean(x), sd = sqrt(v), mc_se = if (long > 0) sqrt(long/n) else NA_real_,
      ess = if (long > 0 && v > 0) n*(v/long) else NA_real_, batches = batches)
  }, numeric(5))
  as.data.frame(t(d))
}

chain_budget <- function(n, burn) {
  check_count(n, "n", 4L)
  check_count(burn, "burn", 0L, .Machine$integer.max-n)
  as.integer(n+burn)
}

log_density <- function(x) {
  if (!is_real_vector(x) || length(x) != 1L || is.na(x) || x == Inf)
    stop("Log density must be finite or -Inf.", call. = FALSE)
  as.double(x)
}

#' @rdname chain_summary
#' @export
mh_sample <- function(log_target, start, propose = function(x) x+stats::rnorm(1),
                      log_q = NULL, n = 5000L, burn = 500L) {
  total <- chain_budget(n,burn)
  check_scalar(start, "start")
  check_function(log_target, "log_target")
  check_function(propose, "propose")
  if (!is.null(log_q)) check_function(log_q, "log_q")
  x <- start
  lp <- log_target(x)
  check_scalar(lp, "initial log density")
  accepted <- 0
  draws <- numeric(n)
  for (i in seq_len(total)) {
    z <- checked_values(propose(x), 1L, "propose")
    lz <- log_density(log_target(z))
    ratio <- lz-lp
    if (!is.null(log_q)) {
      forward <- log_q(z,x)
      check_scalar(forward, "proposal log density")
      ratio <- ratio + (log_density(log_q(x,z))-forward)
    }
    if (log(stats::runif(1)) < ratio) {
      x <- z
      lp <- lz
      accepted <- accepted+1
    }
    if (i > burn) draws[i-burn] <- x
  }
  new_result("metropolis_hastings", draws, "budget_complete", total,
             list(acceptance = accepted/total, target_calls = total+1,
                  summary = chain_summary(draws)))
}

#' @rdname chain_summary
#' @export
gibbs_sample <- function(conditionals, start, n = 5000L, burn = 500L,
             scan = c("systematic", "random")) {
  total <- chain_budget(n,burn)
  check_vector(start, "start")
  scan <- match.arg(scan)
  p <- length(start)
  if (!is.list(conditionals) || length(conditionals) != p ||
      !all(vapply(conditionals,is.function,logical(1))))
    stop("Supply a full conditional per coordinate.", call. = FALSE)
  x <- start
  draws <- matrix(0, n, p)
  for (i in seq_len(total)) {
    for (j in if (scan=="random") sample.int(p,1L) else seq_len(p))
      x[j] <- checked_values(conditionals[[j]](x), 1L, "conditional")
    if (i > burn) draws[i-burn,] <- x
  }
  new_result("gibbs", draws, "budget_complete", total,
             list(summary = chain_summary(draws), coordinates = names(start)))
}

#' @rdname chain_summary
#' @export
slice_sample <- function(log_target, start, width = 1, n = 5000L, burn = 500L,
                         limit = 1000L) {
  total <- chain_budget(n,burn)
  positive(width, "width")
  check_scalar(start, "start")
  check_function(log_target, "log_target")
  limit <- check_count(limit, "limit")
  calls <- 0
  target <- function(x) {
    calls <<- calls+1
    log_density(log_target(x))
  }
  x <- start
  lp <- target(x)
  check_scalar(lp, "initial log density")
  draws <- numeric(n)
  for (i in seq_len(total)) {
    level <- lp + log(stats::runif(1))
    a <- x-width*stats::runif(1)
    b <- a+width
    for (side in c(-1,1)) {
      end <- if (side < 0) a else b
      count <- 0L
      while (target(end) > level) {
        if (count >= limit) stop("Slice expansion limit.", call. = FALSE)
        end <- finite_arithmetic(end+side*width, "slice expansion")
        count <- count+1L
      }
      if (side < 0) a <- end else b <- end
    }
    for (j in seq_len(limit)) {
      z <- stats::runif(1,a,b)
      lz <- target(z)
      if (lz >= level) {
        x <- z
        lp <- lz
        break
      }
      if (j == limit) stop("Slice shrinkage limit.", call. = FALSE)
      if (z < x) a <- z else b <- z
    }
    if (i > burn) draws[i-burn] <- x
  }
  new_result("slice", draws, "budget_complete", total,
             list(target_calls = calls, summary = chain_summary(draws)))
}
