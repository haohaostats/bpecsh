\name{summary.bpecsh_fit}
\alias{summary.bpecsh_fit}
\alias{coef.bpecsh_fit}
\alias{baseline}
\alias{hyperparameters}
\alias{pooling_summary}
\title{Summaries for Fitted B-PE-CSH Models}
\usage{
\method{summary}{bpecsh_fit}(object, ...)
\method{coef}{bpecsh_fit}(object, ...)
baseline(object)
hyperparameters(object)
pooling_summary(object)
}
\arguments{
\item{object}{A fitted \code{bpecsh_fit} object.}
\item{...}{Unused.}
}
\value{Data frames or a list of posterior summaries.}
\description{
Extract posterior summaries for coefficients, baseline hazards, hierarchical
parameters, and partial-pooling quantities.
}
