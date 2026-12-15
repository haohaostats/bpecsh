\name{check_bpecsh_data}
\alias{check_bpecsh_data}
\title{Check Competing-Risks Data}
\usage{
check_bpecsh_data(data, time = "time", status = "status",
  causes = NULL, breaks = NULL)
}
\arguments{
\item{data}{Data frame.}
\item{time}{Name of follow-up time column.}
\item{status}{Name of event status column; 0 denotes censoring.}
\item{causes}{Optional vector of positive event cause labels.}
\item{breaks}{Optional piecewise time partition.}
}
\value{Invisibly returns \code{TRUE} if checks pass.}
\description{
Check that follow-up times, event status codes, event causes, and optional
piecewise breakpoints are suitable for B-PE-CSH model fitting.
Times must be finite and non-negative, with positive times for observed events.
Use numeric integer codes for status, not factor indices. Causes must be
distinct positive integers. Breakpoints must be finite and strictly increasing
from zero and cover all observed times.
}
