\name{make_breaks}
\alias{make_breaks}
\title{Create a Time Partition for Piecewise-Exponential Hazards}
\usage{
make_breaks(tau, M = 10L, type = c("equal", "quantile"), data_time = NULL)
}
\arguments{
\item{tau}{Follow-up horizon.}
\item{M}{Number of intervals.}
\item{type}{Either \code{"equal"} or \code{"quantile"}.}
\item{data_time}{Observed times used when \code{type = "quantile"}.}
}
\value{A numeric vector of breakpoints.}
\description{
Create a fixed time partition for piecewise-exponential cause-specific hazards.
}
