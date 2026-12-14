#' Stable log totals and normalized weights
#'
#' @param x Numeric log contributions. Negative infinity represents zero.
#'   NA, NaN and positive infinity are rejected.
#' @return \code{log_sum_exp} returns the log of the sum of exponentials;
#' an empty vector or all zero mass returns negative infinity.
#' \code{normalize_log_weights} returns probabilities summing to one and
#' requires at least one finite contribution.
#' @details Subtract the largest log weight before exponentiation. Normalize
#' directly on the shifted scale, preserving equal probabilities even when
#' the absolute log total is too large to retain its low digits.
#' @examples
#' log_sum_exp(c(-1200, -1201))
#' normalize_log_weights(c(-1200, -1201, -Inf))
#' @export
log_sum_exp <- function(x) {
  shifted_weights(x, normalize = FALSE)
}

#' @rdname log_sum_exp
#' @export
normalize_log_weights <- function(x) {
  shifted_weights(x, normalize = TRUE)
}

shifted_weights <- function(x, normalize) {
  if (!is_real_vector(x) || anyNA(x) || any(x == Inf)) {
    stop("Log contributions must be finite or -Inf.", call. = FALSE)
  }
  peak <- if (length(x)) max(x) else -Inf
  if (peak == -Inf) {
    if (normalize) stop("Cannot normalize zero total mass.", call. = FALSE)
    return(-Inf)
  }
  w <- exp(x - as.double(peak))
  if (normalize) return(w / sum(w))
  # Keep a small correction when one term dominates the sum.
  w[which.max(x)] <- 0
  peak + log1p(sum(w))
}
