test_that("predict works on a lightweight fitted-object fixture", {
  fake <- list(
    model = "B-PE-CSH",
    formula = ~ x1,
    time = "time",
    status = "status",
    causes = 1:2,
    breaks = c(0, 1, 2),
    design = list(
      terms = stats::terms(~ x1),
      xlev = NULL,
      colnames = "x1",
      P_true = 1
    ),
    draws = list(
      beta = array(0, dim = c(5, 2, 1)),
      lambda0 = array(0.1, dim = c(5, 2, 2))
    )
  )
  class(fake) <- c("bpecsh_fit", "list")

  pred <- stats::predict(
    fake,
    newdata = data.frame(x1 = c(0, 1)),
    times = c(1, 2),
    type = "risk"
  )

  expect_equal(nrow(pred), 8L)
  expect_true(all(is.finite(pred$mean)))
  expect_true(all(pred$mean >= 0 & pred$mean <= 1))
})
