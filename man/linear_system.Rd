% Source: R/course-linear.R
\name{linear_system}
\alias{linear_system}
\title{Solve a dense system by substitution or successive corrections}
\description{Solve a dense system by substitution or successive corrections}
\usage{
linear_system(A, rhs, method = c("lu","cholesky","refine","gauss_seidel","sor"),
                          start = NULL, omega = 1, tol = 1e-9, max_iter = 500L)
}
\arguments{
\item{A}{Finite square coefficient matrix.}
\item{rhs}{Right hand side vector or matrix with one column per system.}
\item{method}{Pivoted LU, Cholesky, LU refinement, Gauss-Seidel or SOR.}
\item{start}{Optional starting values for stationary iteration, default zero.}
\item{omega}{Relaxation for SOR strictly between zero and two.}
\item{tol}{Relative residual tolerance with a unit absolute scale.}
\item{max_iter}{Maximum refinement steps or stationary sweeps.}
}
\value{A b616_result with solution, update count and maximum residual.
  Direct methods report complete. Iterations report converged or max_iter.}
\details{Direct methods use O(n cubed) factorization and O(n squared)
  per right hand side. Refinement reuses LU and uses double precision.
  Stationary sweeps require nonzero diagonal and need not converge.}
\examples{
linear_system(rbind(c(4,1),c(1,3)), c(1,2), method="sor", omega=1.1)
}
