#' Table shuffling of a uniform stream
#'
#' @param u Initial table followed by fresh values, all in [0,1).
#' @param size Positive number of table entries smaller than length of u.
#' @return Vector of shuffled uniforms, one per fresh input.
#' @details MC1 slide 9 starts with the last table entry. Return the
#'   selected old entry before replacing it. Work is linear in stream length.
#' @examples
#' shuffle_uniform(c(.1,.6,.3,.2), 2)
#' @export
shuffle_uniform <- function(u, size) {
  check_vector(u,"u",2)
  size <- check_count(size,"size",1,length(u)-1)
  if (any(u < 0 | u >= 1)) stop("Uniforms must be in [0,1).",call.=FALSE)
  table <- u[seq_len(size)]
  y <- table[size]
  out <- numeric(length(u)-size)
  for (i in seq_along(out)) {
    j <- floor(y*size)+1L
    out[i] <- y <- table[j]
    table[j] <- u[size+i]
  }
  out
}

#' Logarithmic annealing for a bounded scalar maximum
#'
#' @param h Scalar function to maximize on the unit interval.
#' @param start Starting value, by default one uniform draw.
#' @param k Positive multiplier of the proposal half width.
#' @param tol Absolute improvement tolerance.
#' @param max_iter Maximum number of proposals.
#' @return A b616_result with best visited location, number of h evaluations,
#'   location and value paths, best value, proposal count and improvement.
#'   Status is converged on the example stopping rule or max_iter.
#' @details MC2 example 7 uses T=1/log(1+i), a uniform step of radius
#'   k times sqrt(T), and rejects proposals outside [0,1]. The first
#'   half and movement windows use the lecture R indexing including
#'   truncation of fractional indices. Cached extrema give linear work
#'   and storage. The stopping rule does not certify global optimality.
#' @examples
#' set.seed(616)
#' anneal_unit(function(x) (cos(50*x)+sin(20*x))^2)
#' @export
anneal_unit <- function(h, start = stats::runif(1), k = 1, tol = 1e-4, max_iter = 10000L) {
  check_function(h,"h")
  check_scalar(start,"start")
  if (start<0 || start>1) stop("Start outside [0,1].",call.=FALSE)
  positive(k,"k")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter",1,.Machine$integer.max-1)
  x <- value <- peak <- numeric(max_iter+1L)
  x[1] <- start
  peak[1] <- value[1] <- checked_values(h(start),1,"h")
  calls <- 1
  last_move <- 0
  improvement <- Inf
  status <- "max_iter"
  for (i in seq_len(max_iter)) {
    temp <- 1/log(1+i)
    z <- x[i]+stats::runif(1,-1,1)*(k*sqrt(temp))
    x[i+1L] <- x[i]
    value[i+1L] <- value[i]
    if (z>=0 && z<=1) {
      v <- checked_values(h(z),1,"h")
      calls <- calls+1
      if (log(stats::runif(1))*temp <= v-value[i]) {
        x[i+1L] <- z
        value[i+1L] <- v
      }
    }
    peak[i+1L] <- max(peak[i],value[i+1L])
    # In R (i/2):i ends at i-1 after truncation when i is odd.
    end <- i-i%%2L
    if (i>=4L && i%%2L==0L) {
      if (x[end-1L]!=x[end-2L]) last_move <- end-1L
      if (x[end]!=x[end-1L]) last_move <- end
    }
    if (i>10 && last_move>floor(i/2)) {
      improvement <- peak[i+1L]-peak[floor(i/2)]
      if (improvement<=tol) { status <- "converged"; break }
    }
  }
  ix <- seq_len(i+1L)
  best <- which.max(value[ix])
  new_result("anneal_unit",x[best],status,calls,
             list(path=x[ix],values=value[ix],value=value[best],steps=i,improvement=improvement))
}

#' EM for known mixture components
#'
#' @param density Nonnegative matrix of known component densities by observation.
#' @param start Positive initial mixing fractions summing to one.
#' @param tol Absolute observed log likelihood increment tolerance.
#' @param max_iter Maximum number of EM updates.
#' @return A b616_result with weights, updates, log likelihood history and
#'   posterior probabilities. Interior two-component fits also report complete,
#'   missing and observed information and the standard error for weight one.
#'   Status is converged or max_iter.
#' @details Only proportions change. Scale each row before normalization.
#'   Work per update is linear in the number of matrix entries.
#' @examples
#' mixture_weights(rbind(c(.8,.2),c(.2,.8)))
#' @export
mixture_weights <- function(density, start = rep(1/ncol(density),ncol(density)),
                            tol = 1e-6, max_iter = 40L) {
  check_matrix(density)
  w <- checked_values(start,ncol(density),"start")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  peak <- apply(density,1,max)
  if (any(density<0) || any(peak<=0) || any(w<=0) || abs(sum(w)-1)>1e-10)
    stop("Invalid densities or mixing fractions.", call.=FALSE)
  scaled <- density/peak
  ll <- numeric(max_iter+1)
  status <- "max_iter"
  for (i in 0:max_iter) {
    z <- sweep(scaled,2,w,"*")
    mass <- rowSums(z)
    tau <- finite_arithmetic(z/mass,"mixture responsibilities")
    ll[i+1L] <- sum(log(peak)+log(mass))
    if (i>0 && abs(ll[i+1L]-ll[i])<=tol) { status <- "converged"; break }
    if (i<max_iter) w <- colMeans(tau)
  }
  diagnostics <- list(loglik=ll[seq_len(i+1L)],probabilities=tau)
  if (length(w)==2 && all(w>0)) {
    complete <- sum(tau[,1]/w[1]^2+tau[,2]/w[2]^2)
    observed <- sum(((scaled[,1]-scaled[,2])/mass)^2)
    diagnostics$information <- c(complete=complete,missing=complete-observed,
                                 observed=observed)
    diagnostics$se <- if (observed>0) sqrt(1/observed) else NA_real_
  }
  new_result("mixture_weights",w,status,i,diagnostics)
}

#' Effective size from autocorrelations
#'
#' @param x Scalar chain of length at least two.
#' @param lag Last positive lag to include, below length of x.
#' @param window Bartlett taper or unweighted truncation.
#' @return A b616_result with effective size, chain length, correlations,
#'   variance inflation and Monte Carlo standard error. Constant chains
#'   and nonpositive variance estimates have undefined status and NA size.
#' @details Estimate the zero-frequency variance using a finite lag sum.
#'   This is distinct from batch means and autoregressive spectrum fitting.
#'   Negative dependence can give effective sizes above the sample size.
#'   Work is proportional to length times lag.
#' @examples
#' acf_ess(c(2,1,0,3,4,2,3), lag=2)
#' @export
acf_ess <- function(x, lag = floor(sqrt(length(x))), window = c("bartlett","flat")) {
  check_vector(x,"x",2)
  n <- length(x)
  lag <- check_count(lag,"lag",1,n-1L)
  window <- match.arg(window)
  v <- sample_variance(x)$estimate
  z <- x-mean(x)
  if (v>0) z <- z/max(abs(z))
  ss <- sum(z^2)
  rho <- vapply(seq_len(lag), function(j) {
    ix <- seq_len(n-j)
    if (ss>0) sum(z[ix]*z[ix+j])/ss else NA_real_
  },numeric(1))
  weights <- if (window=="flat") 1 else 1-seq_len(lag)/(lag+1)
  inflation <- 1+2*sum(weights*rho)
  valid <- is.finite(inflation) && inflation>0 && v>0
  size <- if (valid) n/inflation else NA_real_
  new_result("acf_ess",size,if (valid) "complete" else "undefined",n,
             list(acf=rho,inflation=inflation,mc_se=sqrt(v/size)))
}
