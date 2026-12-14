#' Bootstrap and delete-one jackknife for a scalar statistic
#'
#' @param x Numeric sample of length at least two.
#' @param statistic Function returning one finite number.
#' @param B Number of bootstrap replicates, at least two.
#' @param level Confidence level strictly between zero and one.
#' @param interval Percentile, basic, BCa, bias corrected (bc) or studentized interval.
#' @param simulate Optional parametric generator taking the original sample
#'   and returning a simulated vector of the same length.
#' @param sampling Ordinary, balanced permutation of B copies, or antithetic
#'   pairs using reflected ranks in the sorted sample (even B). Only ordinary
#'   sampling permits a custom simulator.
#' @param se For student intervals, function of a sample returning a positive
#'   standard error, evaluated on the original and on each replicate.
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
                      interval = c("percentile","basic","bca", "bc", "student"), simulate = NULL,
                      sampling = c("ordinary", "balanced", "antithetic"), se = NULL) {
  interval <- match.arg(interval)
  check_vector(x, "x", 2L)
  check_function(statistic, "statistic")
  if (!is.null(simulate)) check_function(simulate, "simulate")
  B <- check_count(B, "B", 2L)
  check_scalar(level, "level")
  if (level <= 0 || level >= 1) stop("Invalid confidence level.", call. = FALSE)
  n <- length(x)
  stat <- function(z) checked_values(statistic(z), 1L, "statistic")
  sampling <- match.arg(sampling)
  if (sampling!="ordinary" && !is.null(simulate)) stop("Use ordinary for simulate.", call.=FALSE)
  if (sampling=="balanced") index <- matrix(sample(rep(seq_len(n),B)),n)
  if (sampling=="antithetic") {
    if (B%%2) stop("Antithetic pairs require even B.",call.=FALSE)
    ix <- matrix(sample.int(n,n*as.double(B/2),TRUE),n)
    index <- cbind(ix,n+1-ix)
    sorted <- sort(x)
  }
  original <- stat(x)
  if (interval=="student") {
    check_function(se,"se")
    std <- function(z) {
      s <- se(z)
      positive(s,"standard error")
      s
    }
    base_se <- std(x)
    errors <- numeric(B)
  }
  reps <- vapply(seq_len(B), function(i) {
    z <- switch(sampling, balanced=x[index[,i]], antithetic=sorted[index[,i]],
                ordinary=if (is.null(simulate)) x[sample.int(n,n,TRUE)] else
                  checked_values(simulate(x),n,"simulate"))
    if (interval=="student") errors[i] <<- std(z)
    stat(z)
  }, numeric(1))
  probs <- (1+c(-level,level))/2
  calls <- B+1
  if (interval %in% c("bca","bc")) {
    z0 <- stats::qnorm(mean(reps < original) + .5*mean(reps == original))
    a <- 0
    if (interval=="bca") {
      deletes <- delete_values(x,stat)
      calls <- calls+n
      u <- mean(deletes)-deletes
      u <- u/max(abs(u))
      a <- sum(u^3)/(6*sum(u^2)^1.5)
    }
    z <- z0 + stats::qnorm(probs)
    if (!is.finite(z0) || !is.finite(a) || any(1-a*z <= 0))
      stop("Undefined BCa correction.", call. = FALSE)
    probs <- stats::pnorm(z0 + z/(1-a*z))
  }
  ci <- stats::quantile(reps, probs, names = FALSE, type = 7)
  if (interval=="student")
    ci <- original-base_se*rev(stats::quantile((reps-original)/errors,probs,names=FALSE))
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
