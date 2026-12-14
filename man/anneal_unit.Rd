% Source: R/course-simulation.R
\name{anneal_unit}
\alias{anneal_unit}
\title{Logarithmic annealing for a bounded scalar maximum}
\description{Logarithmic annealing for a bounded scalar maximum}
\usage{
anneal_unit(h, start = stats::runif(1), k = 1, tol = 1e-4, max_iter = 10000L)
}
\arguments{
\item{h}{Scalar function to maximize on the unit interval.}
\item{start}{Starting value, by default one uniform draw.}
\item{k}{Positive multiplier of the proposal half width.}
\item{tol}{Absolute improvement tolerance.}
\item{max_iter}{Maximum number of proposals.}
}
\value{A b616_result with best visited location, number of h evaluations,
  location and value paths, best value, proposal count and improvement.
  Status is converged on the example stopping rule or max_iter.}
\details{MC2 example 7 uses T=1/log(1+i), a uniform step of radius
  k times sqrt(T), and rejects proposals outside [0,1]. The first
  half and movement windows use the lecture R indexing including
  truncation of fractional indices. Cached extrema give linear work
  and storage. The stopping rule does not certify global optimality.}
\examples{
set.seed(616)
anneal_unit(function(x) (cos(50*x)+sin(20*x))^2)
}
