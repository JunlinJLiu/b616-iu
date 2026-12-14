#' EM for a univariate Gaussian mixture or censored exponential times
#'
#' @param x Numeric observations.
#' @param means Distinct initial component locations.
#' @param sd_floor Positive standard deviation floor to prevent collapse.
#' @param time Positive observed times.
#' @param event One for an observed event, zero for right censoring.
#' @param start Positive initial exponential mean.
#' @param tol Relative tolerance on parameters with a unit absolute scale.
#' @param max_iter Update budget.
#' @return A b616_result with component means or exponential mean, count of
#'   updates and observed log likelihood history. Gaussian diagnostics include
#'   mixing weights, component SDs and posterior probabilities. Status is
#'   converged or max_iter. A component with zero posterior mass raises an error.
#' @details The mixture starts with equal proportions and common empirical
#'   standard deviation. Compare multiple starts for local maxima. The
#'   censored model assumes independent noninformative censoring.
#' @examples
#' gaussian_em(c(-3,-2,-1,1,2,3), c(-2,2))
#' censored_em(1:4, c(0,1,0,1))
#' @export
gaussian_em <- function(x, means, sd_floor = 1e-6, tol = 1e-8, max_iter = 200L) {
  check_vector(x,"x",2L)
  check_vector(means,"means")
  positive(sd_floor,"sd_floor")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  k <- length(means)
  if (anyDuplicated(means) || k > length(x)) stop("Invalid mixture means.", call. = FALSE)
  w <- rep(1/k,k)
  sigma <- rep(max(sd_floor,sqrt(mean_square(x-mean(x)))),k)
  ll <- numeric(max_iter+1)
  e_step <- function() {
    lp <- vapply(seq_len(k),function(j)
      log(w[j])-log(sigma[j])-.5*log(2*pi)-.5*((x-means[j])/sigma[j])^2,
      numeric(length(x)))
    peak <- finite_arithmetic(apply(lp,1L,max),"mixture log probabilities")
    v <- exp(lp-peak)
    list(tau = v/rowSums(v), ll = sum(peak+log(rowSums(v))))
  }
  z <- e_step()
  ll[1L] <- z$ll
  status <- "max_iter"
  for (i in seq_len(max_iter)) {
    old <- c(means,w,sigma)
    mass <- colSums(z$tau)
    if (any(mass == 0)) stop("Empty mixture component.", call. = FALSE)
    w <- mass/length(x)
    means <- colSums(z$tau*x)/mass
    sigma <- pmax(sd_floor,sqrt(colSums(z$tau*outer(x,means,"-")^2)/mass))
    z <- e_step()
    ll[i+1L] <- z$ll
    if (max(abs(c(means,w,sigma)-old)/pmax(1,abs(old))) <= tol) {
      status <- "converged"
      break
    }
  }
  new_result("gaussian_em",means,status,i,list(weights=w,sd=sigma,
             probabilities=z$tau,loglik=ll[seq_len(i+1L)]))
}

#' @rdname gaussian_em
#' @export
censored_em <- function(time, event, start = mean(time), tol = 1e-9, max_iter = 500L) {
  check_vector(time,"time")
  event <- checked_values(event,length(time),"event")
  positive(start,"start")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  if (any(time <= 0) || !all(event %in% c(0,1)) || !any(event == 1))
    stop("Require positive times and at least one observed event.", call. = FALSE)
  theta <- numeric(max_iter+1)
  theta[1L] <- start
  censored <- mean(event == 0)
  avg <- mean(time)
  status <- "max_iter"
  for (i in seq_len(max_iter)) {
    theta[i+1L] <- avg + censored*theta[i]
    if (abs(theta[i+1L]-theta[i]) <= tol*max(1,theta[i])) {
      status <- "converged"
      break
    }
  }
  path <- theta[seq_len(i+1L)]
  new_result("censored_em",path[i+1L],status,i,
             list(path=path,loglik= -sum(event)*log(path)-sum(time)/path))
}
