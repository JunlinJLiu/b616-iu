#' Bracketed interpolation for scalar equations
#'
#' @inheritParams bisect_root
#' @param method Brent-style inverse quadratic interpolation, false position,
#'   or the Illinois modification of false position.
#' @param tol Positive absolute location tolerance.
#' @return A b616_result with the endpoint of smaller absolute residual,
#'   function call count, bracket, residual and iteration count. Status is
#'   converged, precision_limit or max_iter.
#' @details Brent steps must be interior and improve on half the previous
#'   step length. Otherwise the algorithm bisects. Illinois halves the
#'   interpolation weight of the endpoint retained twice in succession.
#' @examples
#' bracket_root(function(x) cos(x)-x, 0, 1)
#' @export
bracket_root <- function(f, lower, upper, method = c("brent","illinois","false_position"),
                         tol = 1e-9, max_iter = 100L) {
  method <- match.arg(method)
  check_function(f,"f")
  check_scalar(lower,"lower")
  check_scalar(upper,"upper")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  if (lower >= upper) stop("Unordered bracket.", call. = FALSE)
  a <- as.double(lower)
  b <- as.double(upper)
  calls <- i <- 0
  eval_f <- function(x) {
    calls <<- calls+1
    checked_values(f(x),1,"f")
  }
  finish <- function(x,v,status)
    new_result(method,x,status,calls,list(bracket=c(a,b),f_value=v,iterations=i))
  fa <- eval_f(a)
  if (fa == 0) return(finish(a,fa,"converged"))
  fb <- eval_f(b)
  if (fb == 0) return(finish(b,fb,"converged"))
  if (sign(fa) == sign(fb)) stop("Expected a sign change.", call. = FALSE)
  wa <- fa
  wb <- fb
  step <- b-a
  prev <- 0L
  third <- ft <- NA_real_
  status <- "max_iter"
  while (i < max_iter && b-a > tol) {
    mid <- if (a < 0 && b > 0) a/2+b/2 else a+(b-a)/2
    if (mid <= a || mid >= b) {
      status <- "precision_limit"
      break
    }
    x <- a - (wa/(wb-wa))*(b-a)
    if (method == "brent") {
      best <- if (abs(fa) < abs(fb)) a else b
      if (is.finite(ft) && ft != fa && ft != fb) {
        x <- a*(fb/(fa-fb))*(ft/(fa-ft)) + b*(fa/(fb-fa))*(ft/(fb-ft)) +
          third*(fa/(ft-fa))*(fb/(ft-fb))
      }
      if (!is.finite(x) || abs(x-best) >= step/2 || abs(x-best) < tol/4) x <- mid
      step <- abs(x-best)
    }
    if (!is.finite(x) || x <= a || x >= b) x <- mid
    fx <- eval_f(x)
    i <- i+1
    if (fx == 0) return(finish(x,fx,"converged"))
    if (sign(fx) == sign(fa)) {
      third <- a
      ft <- fa
      a <- x
      fa <- wa <- fx
      wb <- if (method == "illinois" && prev == 1L) wb/2 else fb
      prev <- 1L
    } else {
      third <- b
      ft <- fb
      b <- x
      fb <- wb <- fx
      wa <- if (method == "illinois" && prev == -1L) wa/2 else fa
      prev <- -1L
    }
  }
  if (b-a <= tol) status <- "converged"
  if (abs(fa) < abs(fb)) finish(a,fa,status) else finish(b,fb,status)
}

#' Derivative-free minimization and a scalar Laplace approximation
#'
#' @param fn Scalar objective for minimization.
#' @param lower,upper Finite bounds for unimodal minimization.
#' @param tol Positive absolute tolerance on interval width or simplex
#'   diameter and objective spread.
#' @param max_iter Maximum updates.
#' @param start Initial parameter vector for Nelder-Mead.
#' @param step Initial coordinate perturbation.
#' @param log_f Log integrand on the real line.
#' @param mode User-supplied interior maximizer of log_f.
#' @param curvature Positive negative second derivative of log_f at the mode.
#' @return A b616_result with minimizing point, value and objective calls,
#'   or a Laplace integral estimate, log estimate and one integrand call.
#'   Minimization status is converged or max_iter. Laplace is a local
#'   quadratic approximation with no error bound.
#' @examples
#' golden_min(function(x) (x-2)^2, 0, 4)
#' simplex_min(function(x) sum(x^2), c(2,3))
#' laplace_integral(function(x) -x^2/2, 0, 1)
#' @export
golden_min <- function(fn, lower, upper, tol = 1e-8, max_iter = 100L) {
  check_function(fn,"fn")
  check_scalar(lower,"lower")
  check_scalar(upper,"upper")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  a <- as.double(lower)
  b <- as.double(upper)
  if (b <= a || !is.finite(b-a)) stop("Invalid interval.", call. = FALSE)
  g <- (sqrt(5)-1)/2
  eval_f <- function(x) checked_values(fn(x),1,"fn")
  u <- b-g*(b-a)
  v <- a+g*(b-a)
  fu <- eval_f(u)
  fv <- eval_f(v)
  i <- 0
  while (b-a > tol && i < max_iter) {
    if (fu <= fv) {
      b <- v
      v <- u
      fv <- fu
      u <- b-g*(b-a)
      fu <- eval_f(u)
    } else {
      a <- u
      u <- v
      fu <- fv
      v <- a+g*(b-a)
      fv <- eval_f(v)
    }
    i <- i+1
  }
  new_result("golden",if (fu <= fv) u else v,if (b-a <= tol) "converged" else "max_iter",
             i+2,list(value=min(fu,fv),interval=c(a,b)))
}

#' @rdname golden_min
#' @export
simplex_min <- function(fn, start, step = .1, tol = 1e-7, max_iter = 500L) {
  check_function(fn,"fn")
  check_vector(start,"start")
  positive(step,"step")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  p <- length(start)
  m <- p+1L
  calls <- 0
  evaluate <- function(x) {
    calls <<- calls+1
    checked_values(fn(x),1L,"fn")
  }
  V <- cbind(start,diag(step,p,p)+start)
  f <- apply(V,2L,evaluate)
  status <- "max_iter"
  steps <- 0L
  repeat {
    ix <- order(f)
    f <- f[ix]
    V <- V[,ix,drop=FALSE]
    if (max(abs(V-V[,1])) <= tol && f[m]-f[1] <= tol) {
      status <- "converged"
      break
    }
    if (steps == max_iter) break
    steps <- steps+1L
    center <- rowMeans(V[,-m,drop=FALSE])
    r <- 2*center-V[,m]
    fr <- evaluate(r)
    if (fr < f[1L]) {
      e <- center+2*(r-center)
      fe <- evaluate(e)
      if (fe < fr) {
        r <- e
        fr <- fe
      }
    } else if (fr >= f[p]) {
      candidate <- if (fr < f[m]) r else V[,m]
      r <- center + .5*(candidate-center)
      fc <- evaluate(r)
      if (fc >= min(fr,f[m])) {
        for (j in 2:m) {
          V[,j] <- (V[,1L]+V[,j])/2
          f[j] <- evaluate(V[,j])
        }
        next
      }
      fr <- fc
    }
    V[,m] <- r
    f[m] <- fr
  }
  new_result("nelder_mead", V[,1],status,calls,list(value=f[1],iterations=steps))
}

#' @rdname golden_min
#' @export
laplace_integral <- function(log_f, mode, curvature) {
  check_function(log_f,"log_f")
  check_scalar(mode,"mode")
  positive(curvature,"curvature")
  value <- checked_values(log_f(mode),1L,"log_f") + .5*(log(2*pi)-log(curvature))
  new_result("laplace",exp(value),"approximation",1,list(log_estimate=value))
}
