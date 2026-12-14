% Source: R/course-linear.R
\name{curvature_factor}
\alias{curvature_factor}
\title{Integrated curvature factor for a cubic B-spline}
\description{Integrated curvature factor for a cubic B-spline}
\usage{
curvature_factor(knots = numeric(), boundary = c(0,1))
}
\arguments{
\item{knots}{Strictly increasing interior knots, matching bspline_basis.}
\item{boundary}{Two increasing boundary knots.}
}
\value{A contrast matrix D for qr_fit and tune_penalty. Its crossproduct
  is the exact integrated product of the basis second derivatives.}
\details{Differentiate the clamped coefficients twice. Integrate each
  piecewise linear derivative product with two Gauss points per interval.
  Storage and work are quadratic in the number of knots.}
\examples{
x <- 0:6
B <- bspline_basis(x, 1:5)
D <- curvature_factor(1:5, range(x))
qr_fit(B, sin(x), D, lambda=.1)
}
