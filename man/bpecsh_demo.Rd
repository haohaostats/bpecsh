\name{bpecsh_demo}
\alias{bpecsh_demo}
\docType{data}
\title{Competing-Risks Demo Dataset}
\format{
A data frame with 1500 rows and 6 variables:
\describe{
  \item{time}{Observed follow-up time.}
  \item{status}{Event status; 0 is censoring, 1--6 are event causes.}
  \item{age}{Standardized age-like continuous covariate.}
  \item{stage}{Four-level tumor-stage-like factor.}
  \item{grade}{Two-level grade-like factor.}
  \item{surgery}{Binary surgery-like indicator.}
}
}
\description{
This demo dataset includes six event causes. Follow-up ends at 5.
Baseline hazards increase over five one-unit intervals.
}
\keyword{datasets}
