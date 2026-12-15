\name{validate_bpecsh}
\alias{validate_bpecsh}
\alias{loo_bpecsh}
\title{Posterior Predictive Validation for B-PE-CSH Models}
\usage{
validate_bpecsh(fit, newdata, time = fit$time, status = fit$status,
  return_draws = FALSE)

loo_bpecsh(fit, data, time = fit$time, status = fit$status,
  loo_control = list())
}
\arguments{
\item{fit}{A fitted \code{bpecsh_fit} object.}
\item{newdata}{Held-out validation data.}
\item{time}{Name of follow-up time column.}
\item{status}{Name of event status column.}
\item{return_draws}{Include draw-wise log-likelihood values.}
\item{data}{Original training data in fitting order.}
\item{loo_control}{Options for \code{cores}, \code{save_psis} and \code{is_method}.}
}
\value{
Validation objects containing posterior predictive CSH log-score summaries.
The LOO result includes the mean score, its standard error, the total score,
pointwise scores, Pareto diagnostics in \code{pareto_k}, and the underlying
\code{loo} result.
}
\description{
These functions validate B-PE-CSH and BH-PE-CSH models using posterior
predictive cause-specific hazards log-scores. \code{validate_bpecsh()} scores
a fitted model on independent held-out data. \code{loo_bpecsh()} uses
Pareto-smoothed importance sampling to approximate leave-one-out validation
from the posterior draws of a single fit. Pass the original training data
and check \code{loo::pareto_k_ids(result$loo)} before comparing models.
}
