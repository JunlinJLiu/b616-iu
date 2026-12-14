#' Stochastic optimization with a fixed iteration budget
#'
#' @param fn Finite scalar objective to minimize.
#' @param start Initial parameter vector.
#' @param propose Symmetric proposal generator given a parameter vector.
#' @param temperature Positive initial temperature.
#' @param cooling Geometric temperature multiplier in (0,1].
#' @param steps Number of proposals or noisy gradients.
#' @param gradient Noisy gradient function with mean equal to the gradient.
#' @param gain Positive initial learning rate.
#' @param power Learning rate decay exponent in (0.5,1].
#' @return A b616_result with budget_complete status. Annealing returns the
#'   best visited point, objective call count, best value, acceptance and
#'   final point. Stochastic approximation returns the final point,
#'   gradient call count and second-half average.
#' @examples
#' set.seed(616)
#' anneal(function(x) sum(x^2), 2, function(x) x+stats::rnorm(1), steps=100)
#' stochastic_approx(function(x) x-2+stats::rnorm(1), 1)
#' @export
anneal <- function(fn, start, propose, temperature = 1, cooling = .995, steps = 1000L) {
  check_function(fn,"fn")
  check_function(propose,"propose")
  check_vector(start,"start")
  positive(temperature,"temperature")
  positive(cooling,"cooling")
  if (cooling > 1) stop("cooling must be at most one.", call. = FALSE)
  steps <- check_count(steps,"steps")
  best <- x <- start
  minimum <- value <- checked_values(fn(x),1L,"fn")
  accepted <- 0
  for (i in seq_len(steps)) {
    z <- checked_values(propose(x), length(x), "propose")
    v <- checked_values(fn(z),1L,"fn")
    if (v <= value || log(stats::runif(1)) < (value-v)/temperature) {
      x <- z
      value <- v
      accepted <- accepted+1
      if (v < minimum) {
        minimum <- v
        best <- x
      }
    }
    temperature <- max(.Machine$double.xmin, temperature*cooling)
  }
  new_result("annealing",best,"budget_complete",steps+1,
             list(value=minimum, acceptance=accepted/steps, final=x))
}

#' @rdname anneal
#' @export
stochastic_approx <- function(gradient, start, gain = 1, power = .75, steps = 1000L) {
  check_function(gradient,"gradient")
  check_vector(start,"start")
  positive(gain,"gain")
  check_scalar(power,"power")
  if (power <= .5 || power > 1) stop("Require 0.5 < power <= 1.", call. = FALSE)
  steps <- check_count(steps,"steps")
  x <- start
  average <- numeric(length(x))
  skip <- floor(steps/2)
  for (k in seq_len(steps)) {
    g <- checked_values(gradient(x),length(x),"gradient")
    x <- finite_arithmetic(x-(gain/k^power)*g,"gradient step")
    if (k > skip) average <- average+(x-average)/(k-skip)
  }
  new_result("stochastic_approximation",x,"budget_complete",steps,list(average=average))
}
