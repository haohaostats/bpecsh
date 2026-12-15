test_that("demo data passes basic checks", {
  breaks <- make_breaks(5, M = 5)
  expect_true(check_bpecsh_data(bpecsh_demo, breaks = breaks))
  expect_equal(nrow(bpecsh_demo), 1500L)
  expect_true(all(bpecsh_demo$status %in% 0:6))
  expect_equal(sort(unique(bpecsh_demo$status)), 0:6)
  expect_true(max(bpecsh_demo$time) <= 5)
})

test_that("the introductory example has observations for every cause and interval", {
  events <- subset(bpecsh_demo, status > 0)
  intervals <- cut(events$time, make_breaks(5, M = 5))
  counts <- table(events$status, intervals)
  expect_equal(dim(counts), c(6L, 5L))
  expect_true(all(counts >= 10L))
  expect_true(all(rowSums(counts) >= 100L))
})
