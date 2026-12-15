test_that("events, exposure, scores and hazards agree at right-closed boundaries", {
  d <- data.frame(time = c(.5, 1, 1.5, 2), status = c(1, 1, 2, 0), x = 0)
  prep <- .prepare_csh_piecewise_stan_data(d, ~ ., 0:2)
  expect_identical(prep$design$colnames, "x")
  expect_identical(prep$stan_data$event_interval, c(1L, 1L, 2L, 0L))
  expect_equal(prep$stan_data$Yexp[2, ], c(1, 0))
  rates <- array(rep(c(.1, .2, .4, .3), each = 2), c(2, 2, 2))
  obj <- structure(list(formula = ~ ., design = prep$design, time = "time",
                        status = "status", causes = 1:2, breaks = 0:2,
                        draws = list(beta = array(0, c(2, 2, 1)),
                                     lambda0 = rates, eta = log(rates))),
                   class = "bpecsh_fit")
  expect_equal(validate_bpecsh(obj, d)$scores,
               c(log(.1) - .15, log(.1) - .3, log(.3) - .65, -1))
  nd <- data.frame(x = 0)
  t <- c(0, 1 - 1e-8, 1, 1 + 1e-8, 2)
  expect_equal(predict(obj, nd, t, "hazard")$mean[seq(1, 9, 2)],
               c(.1, .1, .1, .4, .4))
  cif <- matrix(predict(obj, nd, t, "cif")$mean, nrow = 2)
  expect_equal(colSums(cif) + predict(obj, nd, t, "survival")$mean, rep(1, 5))
  expect_error(predict(obj, nd, 2.1), "horizon")
  obj$draws$eta[, 1, 1] <- -50
  obj$draws$lambda0[, 1, 1] <- exp(-50)
  expect_equal(validate_bpecsh(obj, d)$scores[2], -50.2)
})

test_that("prediction preserves training transformations and factor coding", {
  d <- data.frame(x = 1:3, g = factor(LETTERS[1:3]))
  for (g in list(d$g, as.character(d$g))) {
    d$g <- g
    obj <- list(formula = ~ scale(x) + g, design = .make_mm(d, ~ scale(x) + g))
    X <- .newdata_matrix(obj, data.frame(x = 3, g = factor("B")))
    expect_equal(as.numeric(X), c(1, 1, 0))
    expect_error(.newdata_matrix(obj, data.frame(x = 1, g = "D")))
  }
  expect_error(.make_mm(data.frame(x = c(1, NA)), ~ x))
  expect_equal(dim(.make_mm(d, ~ 1)$X), c(3, 0))
  expect_equal(dim(.newdata_matrix(list(formula = ~ 1, design = .make_mm(d, ~ 1)), d)), c(3, 0))
})

test_that("invalid labels and horizons cannot silently change outcomes", {
  d <- data.frame(time = 1, status = 0:2)
  for (v in list(factor(0:2), c(.9, 1, 2), c(NA, 1, 2), c(0, 1, Inf))) {
    expect_error(check_bpecsh_data(transform(d, status = v)), "status")
  }
  expect_error(check_bpecsh_data(d, causes = c(1, 1, 2)), "causes")
  expect_error(check_bpecsh_data(d, causes = 0:2), "causes")
  expect_error(check_bpecsh_data(d, breaks = c(0, Inf)), "breaks")
  expect_error(check_bpecsh_data(transform(d, time = 0)), "positive")
  expect_error(make_breaks(1, 3, "quantile", c(.5, 2, 3)), "data_time")
})
