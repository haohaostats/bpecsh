test_that("PSIS-LOO scores and diagnostics agree with direct loo calculations", {
  skip_if_not_installed("loo")
  draws <- readRDS(test_path("fixtures", "loo-draws.rds"))
  beta <- draws$beta
  eta <- draws$eta
  S <- dim(beta)[1]
  d <- data.frame(time = c(.5, 1, 1.5, 2), status = c(1, 0, 2, 1),
                  x = c(0, -1, 1, 0.5))
  fit <- structure(list(model = "BH-PE-CSH", formula = ~ x, time = "time",
                        status = "status", design = .make_mm(d, ~ x),
                        causes = 1:2, breaks = 0:2,
                        draws = list(beta = beta, eta = eta, lambda0 = exp(eta),
                                     chain_id = rep(1:4, each = S / 4))),
                   class = "bpecsh_fit")
  ll <- vapply(seq_len(nrow(d)), function(i) {
    t <- d$time[i]
    lp <- beta[, , 1] * d$x[i]
    H <- rowSums(exp(eta[, , 1] + lp) * min(t, 1) +
                 exp(eta[, , 2] + lp) * max(0, t - 1))
    k <- d$status[i]
    if (k == 0) return(-H)
    eta[, k, ceiling(t)] + lp[, k] - H
  }, numeric(S))
  ref <- loo::loo(ll, r_eff = loo::relative_eff(exp(ll), chain_id = fit$draws$chain_id),
                  cores = 1)
  ans <- loo_bpecsh(fit, d)
  expect_s3_class(ans, "bpecsh_loo")
  expect_equal(ans$pointwise, as.numeric(ref$pointwise[, "elpd_loo"]))
  expect_equal(ans$pareto_k, as.numeric(loo::pareto_k_values(ref)))
  expect_equal(ans$total_score, sum(ans$pointwise))
  expect_equal(ans$mean_score, mean(ans$pointwise))
  expect_equal(ans$se, as.numeric(ref$estimates["elpd_loo", "SE"]) / nrow(d))
  expect_output(print(ans), "Maximum Pareto k")
  expect_equal(validate_bpecsh(fit, d)$scores, log(colMeans(exp(ll))))
})
