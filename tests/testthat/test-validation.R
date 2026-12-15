test_that("held-out validation works on a lightweight fitted-object fixture", {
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
      lambda0 = array(0.1, dim = c(5, 2, 2)),
      chain_id = rep(1L, 5)
    )
  )
  class(fake) <- c("bpecsh_fit", "list")

  val <- validate_bpecsh(
    fake,
    newdata = data.frame(time = c(1, 2), status = c(1L, 0L), x1 = c(0, 1))
  )

  expect_s3_class(val, "bpecsh_validation")
  expect_equal(length(val$scores), 2L)
  expect_true(is.finite(val$mean_score))
})
