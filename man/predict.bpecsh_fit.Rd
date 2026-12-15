\name{predict.bpecsh_fit}
\alias{predict.bpecsh_fit}
\title{Predict from a Fitted B-PE-CSH Model}
\usage{
\method{predict}{bpecsh_fit}(object, newdata,
  times = utils::tail(object$breaks, 1L),
  type = c("risk", "cif", "survival", "hazard", "cumhaz"),
  draws = FALSE, ...)
}
\arguments{
\item{object}{A fitted \code{bpecsh_fit} object.}
\item{newdata}{Data frame of covariate values.}
\item{times}{Finite numeric times from zero through the final breakpoint. At internal breakpoints the hazard uses the interval ending there. At zero the first interval is used.}
\item{type}{Prediction target.}
\item{draws}{Include posterior draw values as a list-column.}
\item{...}{Unused.}
}
\value{A data frame of posterior summaries.}
\description{
Predict cause-specific hazards, cumulative hazards, all-cause survival,
cause-specific cumulative incidence functions, or fixed-time risks.
}
