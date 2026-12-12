#' Compare sample variance algorithms
#'
#' @param x Finite real observations, length at least two.
#' @param method Use \code{"two_pass"} for a centered computation or
#'   \code{"raw_moment"} for the HW1 cancellation experiment.
#' @return A \code{b616_result} with the sample variance (denominator n - 1),
#'   the observation count, and the sample mean in \code{diagnostics$center}.
#'   Raw-moment cancellation can yield zero or a negative estimate. Numerical
#'   overflow raises an error.
#' @details The centered method scales deviations before squaring. The
#'   raw-moment formula subtracts two terms that may be nearly equal on
#'   data with a large offset and a small spread.
#' @examples
#' x <- 1e9 + c(-2, -1, 0, 1, 2)
#' sample_variance(x)
#' sample_variance(x, "raw_moment")
#' @export
sample_variance <- function(x, method = c("two_pass", "raw_moment")) {
  method <- match.arg(method)
  if (!is_real_vector(x) || length(x) < 2L || any(!is.finite(x))) {
    stop("x must contain at least two finite real observations.", call. = FALSE)
  }
  x <- as.double(x)
  n <- length(x)
  center <- mean(x)
  if (method == "two_pass") {
    estimate <- centered_variance(x, center, n - 1)
  } else {
    estimate <- (sum(x^2) - sum(x) * center) / (n - 1)
  }
  estimate <- finite_arithmetic(estimate, "sample variance")
  new_result(paste0("variance_", method), estimate, "complete", n, list(center = center))
}

# The same centered reduction supplies population or sample variance.
centered_variance <- function(x, center, divisor) {
  deviations <- finite_arithmetic(x - center, "centering")
  scale <- max(abs(deviations))
  if (scale == 0) return(0)
  scaled <- deviations / scale
  # Recover the small centering residual lost when a large mean rounds.
  sd_scaled <- sqrt(sum((scaled - mean(scaled))^2) / divisor)
  finite_arithmetic((scale * sd_scaled)^2, "centered variance")
}
