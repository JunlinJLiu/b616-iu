% Source: R/course-simulation.R
\name{acf_ess}
\alias{acf_ess}
\title{Effective size from autocorrelations}
\description{Effective size from autocorrelations}
\usage{
acf_ess(x, lag = floor(sqrt(length(x))), window = c("bartlett","flat"))
}
\arguments{
\item{x}{Scalar chain of length at least two.}
\item{lag}{Last positive lag to include, below length of x.}
\item{window}{Bartlett taper or unweighted truncation.}
}
\value{A b616_result with effective size, chain length, correlations,
  variance inflation and Monte Carlo standard error. Constant chains
  and nonpositive variance estimates have undefined status and NA size.}
\details{Estimate the zero-frequency variance using a finite lag sum.
  This is distinct from batch means and autoregressive spectrum fitting.
  Negative dependence can give effective sizes above the sample size.
  Work is proportional to length times lag.}
\examples{
acf_ess(c(2,1,0,3,4,2,3), lag=2)
}
