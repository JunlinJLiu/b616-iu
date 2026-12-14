% Source: R/course-simulation.R
\name{shuffle_uniform}
\alias{shuffle_uniform}
\title{Table shuffling of a uniform stream}
\description{Table shuffling of a uniform stream}
\usage{
shuffle_uniform(u, size)
}
\arguments{
\item{u}{Initial table followed by fresh values, all in [0,1).}
\item{size}{Positive number of table entries smaller than length of u.}
}
\value{Vector of shuffled uniforms, one per fresh input.}
\details{MC1 slide 9 starts with the last table entry. Return the
  selected old entry before replacing it. Work is linear in stream length.}
\examples{
shuffle_uniform(c(.1,.6,.3,.2), 2)
}
