% Source: R/course-simulation.R
\name{mixture_weights}
\alias{mixture_weights}
\title{EM for known mixture components}
\description{EM for known mixture components}
\usage{
mixture_weights(density, start = rep(1/ncol(density),ncol(density)),
                            tol = 1e-6, max_iter = 40L)
}
\arguments{
\item{density}{Nonnegative matrix of known component densities by observation.}
\item{start}{Positive initial mixing fractions summing to one.}
\item{tol}{Absolute observed log likelihood increment tolerance.}
\item{max_iter}{Maximum number of EM updates.}
}
\value{A b616_result with weights, updates, log likelihood history and
  posterior probabilities. Interior two-component fits also report complete,
  missing and observed information and the standard error for weight one.
  Status is converged or max_iter.}
\details{Only proportions change. Scale each row before normalization.
  Work per update is linear in the number of matrix entries.}
\examples{
mixture_weights(rbind(c(.8,.2),c(.2,.8)))
}
