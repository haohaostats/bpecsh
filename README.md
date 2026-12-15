![bpecsh — Predicted cumulative incidence for three competing causes in the demo](man/figures/bpecsh.png)

**bpecsh** fits Bayesian piecewise-exponential models for competing risks in R.
Estimate the probability of each event over time, predict event-free survival,
and compare models using posterior predictive log scores.

Use `fit_bhpecsh()` to share information across causes through partial pooling,
or `fit_bpecsh()` to estimate regression effects independently for each cause.

[MIT license](LICENSE) · [Quick start](#quick-start) · [Model comparison](#model-comparison)

## Installation

Install the R package and its Stan dependencies. The `loo` package is used for
model comparison.

```r
install.packages(c("remotes", "posterior", "loo"))
install.packages("cmdstanr", repos = c(
  "https://stan-dev.r-universe.dev",
  "https://cloud.r-project.org"
))
remotes::install_github("haohaostats/bpecsh")
```

If CmdStan is not already installed, run this once.

```r
cmdstanr::install_cmdstan()
```

## Quick start

The demo follows 1,500 individuals for up to five time units. The variable
`status` records one of six event causes or `0` for censoring. Fit a hierarchical
model with five equal intervals and four chains. Allow a few minutes for
compilation and sampling.

```r
library(bpecsh)
data(bpecsh_demo)

breaks <- make_breaks(tau = 5, M = 5)
control <- list(seed = 42, adapt_delta = 0.97, iter_sampling = 500)

fit_h <- fit_bhpecsh(
  data = bpecsh_demo,
  formula = ~ age + stage + grade + surgery,
  breaks = breaks,
  stan_control = control
)

pooling_summary(fit_h)
```

### Predict cumulative incidence

For the first individual, estimate the probability that each cause occurs
first by times 1, 3 and 5. The estimates account for all six competing causes.

```r
person <- bpecsh_demo[1, ]
risk <- predict(fit_h, newdata = person, times = c(1, 3, 5), type = "cif")
risk[, c("cause", "time", "mean", "q025", "q975")]

plot_cif(fit_h, newdata = person)
```

The banner shows the posterior means for causes 1, 3 and 6. By time 5, their estimated cumulative incidences are approximately **24%**, **17%** and **11%**, respectively.
The columns `q025` and `q975` give the limits of the 95% credible interval.

## Model comparison

Does sharing information across causes improve prediction? Fit the model
with independent regression coefficients, then compare both fits using
Pareto-smoothed importance sampling leave-one-out cross-validation (PSIS-LOO).

```r
fit <- fit_bpecsh(
  data = bpecsh_demo,
  formula = ~ age + stage + grade + surgery,
  breaks = breaks,
  stan_control = control
)

loo_b <- loo_bpecsh(fit, bpecsh_demo)
loo_bh <- loo_bpecsh(fit_h, bpecsh_demo)
loo::loo_compare(list(B = loo_b$loo, BH = loo_bh$loo))
```

Use the original training rows in the same order and keep all posterior draws.
Check MCMC diagnostics for both fits. Inspect observations with high Pareto
*k* and consider exact leave-one-out refits for those observations.

<details>
<summary>Check Pareto diagnostics and calculate the paired difference</summary>

```r
loo::pareto_k_ids(loo_b$loo)
loo::pareto_k_ids(loo_bh$loo)

delta <- loo_bh$pointwise - loo_b$pointwise
c(mean_difference = mean(delta),
  paired_se = sd(delta) / sqrt(length(delta)),
  gain_percent = 100 * expm1(mean(delta)))
```

A positive mean difference favors hierarchical pooling. The package reports
mean log scores per observation. The comparison from `loo_compare()` uses
summed scores.

</details>

## Function guide

| Task | Functions |
| --- | --- |
| Fit models | `fit_bhpecsh()`, `fit_bpecsh()` |
| Inspect estimates | `coef()`, `baseline()`, `hyperparameters()`, `pooling_summary()` |
| Predict hazards, survival or cumulative incidence | `predict()` |
| Score independent test data | `validate_bpecsh()` |
| Estimate leave-one-out performance | `loo_bpecsh()` |
| Plot results | `plot_coefficients()`, `plot_baseline()`, `plot_cif()` |

[Stan models](inst/stan) · [R documentation](man)
