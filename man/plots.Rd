\name{plot_coefficients}
\alias{plot_coefficients}
\alias{plot_baseline}
\alias{plot_cif}
\title{Basic Plots for Fitted B-PE-CSH Models}
\usage{
plot_coefficients(fit, terms = NULL)
plot_baseline(fit, cause = fit$causes[1])
plot_cif(fit, newdata, times = seq(0, utils::tail(fit$breaks, 1L),
  length.out = 50), cause = NULL)
}
\arguments{
\item{fit}{A fitted \code{bpecsh_fit} object.}
\item{terms}{Optional terms to display.}
\item{cause}{Optional cause to display.}
\item{newdata}{One-row data frame of covariates for CIF plotting.}
\item{times}{Prediction times.}
}
\value{Invisibly returns the plotted data.}
\description{
Base R plotting helpers for coefficient summaries, baseline hazards, and
cumulative incidence predictions.
}
