#' Binomial tails by vectorized log-mass summation
#'
#' @param q Numeric vector of cutoffs, rounded down. Infinite cutoffs allowed.
#' @param size Nonnegative integer number of trials, shared across cutoffs.
#' @param prob Scalar success probability in [0, 1].
#' @param lower.tail TRUE for P(X <= q), FALSE for P(X > q).
#' @param log.p Return log probabilities.
#' @return A numeric vector in cutoff order. The smaller tail is computed
#'   directly near either endpoint. Complementation uses expm1 and log1p.
#' @details Uses vectorized log binomial coefficients within each tail.
#'   Work scales with the number of terms summed. Intended for moderate size.
#' @examples
#' binomial_tail(c(5, 10), 20, .25)
#' binomial_tail(74, 100, .25, lower.tail = FALSE)
#' @export
binomial_tail <- function(q, size, prob, lower.tail = TRUE, log.p = FALSE) {
  if (!is_real_vector(q) || anyNA(q)) stop("Invalid cutoff.", call. = FALSE)
  size <- check_count(size, "size", 0L)
  check_scalar(prob, "prob")
  if (prob < 0 || prob > 1) stop("Invalid probability.", call. = FALSE)
  check_flag(lower.tail, "lower.tail")
  check_flag(log.p, "log.p")
  vapply(floor(q), function(k) {
    if (k < 0 || k >= size || prob == 0 || prob == 1) {
      below <- k >= size || (prob == 0 && k >= 0)
      mass <- as.numeric(below == lower.tail)
      return(if (log.p) log(mass) else mass)
    }
    left <- k < size*prob
    i <- if (left) 0:k else (k+1):size
    a <- min(0, log_sum_exp(lchoose(size,i) + i*log(prob) + (size-i)*log1p(-prob)))
    if (left == lower.tail) {
      if (log.p) a else exp(a)
    } else {
      if (!log.p) -expm1(a) else if (a < -log(2)) log1p(-exp(a)) else log(-expm1(a))
    }
  }, numeric(1))
}
