#' Bootstrap and delete-one jackknife for a scalar statistic
#'
#' @param x Numeric sample of length at least two.
#' @param statistic Function returning one finite number.
#' @param B Number of bootstrap replicates, at least two.
#' @param level Confidence level strictly between zero and one.
#' @param interval Percentile, basic or bias-corrected accelerated interval.
#' @param simulate Optional parametric generator taking the original sample
#'   and returning a simulated vector of the same length.
#' @return A b616_result with the original statistic, count of statistic
#'   calls and diagnostics containing replicates, bias and standard error
#'   (se). Bootstrap adds interval endpoints. Jackknife adds the corrected
#'   estimate. A degenerate BCa adjustment raises an error.
#' @details BCa uses the delete-one acceleration and the fraction strictly
#'   below the estimate with half credit for ties. Quantiles use type 7.
#'   Set the seed before calling bootstrap.
#' @examples
#' set.seed(616)
#' bootstrap(1:10, B = 500)
#' jackknife(1:10)
#' @export
bootstrap <- function(x, statistic = mean, B = 1000L, level = .95,
                      interval = c("percentile","basic","bca"), simulate = NULL) {
  interval <- match.arg(interval)
  check_vector(x, "x", 2L)
  check_function(statistic, "statistic")
  if (!is.null(simulate)) check_function(simulate, "simulate")
  B <- check_count(B, "B", 2L)
  check_scalar(level, "level")
  if (level <= 0 || level >= 1) stop("Invalid confidence level.", call. = FALSE)
  n <- length(x)
  stat <- function(z) checked_values(statistic(z), 1L, "statistic")
  original <- stat(x)
  reps <- vapply(seq_len(B), function(i) {
    z <- if (is.null(simulate)) x[sample.int(n,n,TRUE)] else
      checked_values(simulate(x), n, "simulate")
    stat(z)
  }, numeric(1))
  probs <- (1+c(-level,level))/2
  calls <- B+1
  if (interval == "bca") {
    z0 <- stats::qnorm(mean(reps < original) + .5*mean(reps == original))
    deletes <- delete_values(x,stat)
    calls <- calls+n
    u <- mean(deletes)-deletes
    u <- u/max(abs(u))
    a <- sum(u^3)/(6*sum(u^2)^1.5)
    z <- z0 + stats::qnorm(probs)
    if (!is.finite(z0) || !is.finite(a) || any(1-a*z <= 0))
      stop("Undefined BCa correction.", call. = FALSE)
    probs <- stats::pnorm(z0 + z/(1-a*z))
  }
  ci <- stats::quantile(reps, probs, names = FALSE, type = 7)
  if (interval == "basic") ci <- 2*original - rev(ci)
  new_result("bootstrap", original, "budget_complete", calls,
    list(replicates = reps, bias = mean(reps)-original, se = sqrt(sample_variance(reps)$estimate),
         interval = ci, level = level, type = interval))
}

delete_values <- function(x, stat) vapply(seq_along(x), function(i) stat(x[-i]), numeric(1))

#' @rdname bootstrap
#' @export
jackknife <- function(x, statistic = mean) {
  check_vector(x, "x", 2L)
  check_function(statistic, "statistic")
  stat <- function(z) checked_values(statistic(z), 1, "statistic")
  n <- length(x)
  original <- stat(x)
  d <- delete_values(x, stat)
  bias <- (n-1)*(mean(d)-original)
  se <- sqrt((n-1)*mean_square(d-mean(d)))
  new_result("jackknife", original, "complete", n+1,
             list(replicates = d, bias = bias, se = se, corrected = original-bias))
}
