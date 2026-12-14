\name{diss.FRECHET}
\alias{diss.FRECHET}
\title{Discrete Fréchet Distance}
\description{
Computes the discrete Fréchet distance or its sum variant between two
time series, which may have different lengths.
}
\usage{
diss.FRECHET(x, y, timeScale = 0.1, FrechetSumOrMax = "max")
}
\arguments{
  \item{x, y}{Numeric vectors or univariate time series.}
  \item{timeScale}{A finite number multiplying the observation indices.
  Set this to zero to ignore differences in time.}
  \item{FrechetSumOrMax}{Use \code{"max"} for the discrete Fréchet distance
  or \code{"sum"} to minimize the sum of distances along the alignment.}
}
\details{
An observation at index \eqn{i} is represented by the point
\eqn{(i \times s, x_i)}, where \eqn{s} is \code{timeScale}. Missing values are omitted
without renumbering the remaining observations. Each series must have
at least one observed value.

An alignment pairs the first observations and ends at the last observations.
Each step advances one series or both by one observation. The default
distance is the smallest possible maximum Euclidean distance between
paired points over all such alignments.
}
\value{A single numeric distance.}
\seealso{\code{\link{diss}}, \code{\link{diss.CORT}}, \code{\link{diss.DTWARP}}}
\examples{
x <- c(0, 1, 1)
y <- c(0, 0, 1)
diss.FRECHET(x, y)
diss.FRECHET(x, y, timeScale = 0.5, FrechetSumOrMax = "sum")
}
