\name{fit_bpecsh}
\alias{fit_bpecsh}
\alias{fit_bhpecsh}
\title{Fit Bayesian Piecewise-Exponential Cause-Specific Hazards Models}
\usage{
fit_bpecsh(data, formula, breaks, time = "time", status = "status",
  causes = NULL, prior = list(), stan_control = list(), keep_draws = TRUE,
  max_draws = NULL, draws_seed = NULL)

fit_bhpecsh(data, formula, breaks, time = "time", status = "status",
  causes = NULL, prior = list(), stan_control = list(), keep_draws = TRUE,
  max_draws = NULL, draws_seed = NULL)
}
\arguments{
\item{data}{Data frame containing time, status, and covariates.}
\item{formula}{Right-hand-side model formula, for example \code{~ age + stage}.}
\item{breaks}{Piecewise-exponential time partition.}
\item{time}{Name of follow-up time column.}
\item{status}{Name of event status column; 0 denotes censoring.}
\item{causes}{Optional vector of event cause labels.}
\item{prior}{List of prior scale values.}
\item{stan_control}{List passed to CmdStan sampling.}
\item{keep_draws}{Retain posterior draws for prediction and summaries.}
\item{max_draws}{Optional maximum number of posterior draws to keep.}
\item{draws_seed}{Optional seed for posterior draw subsampling.}
}
\value{A fitted \code{bpecsh_fit} object.}
\description{
\code{fit_bpecsh()} fits the non-hierarchical B-PE-CSH model.
\code{fit_bhpecsh()} fits the hierarchical BH-PE-CSH model with
partial pooling of regression coefficients across event causes.
Intervals are open on the left and closed on the right. The dot in
\code{~ .} excludes the time and status columns. Supply complete predictors.
Training factor levels and supported formula transformations are stored for
prediction. Set factor levels explicitly when a category may be rare.
}
