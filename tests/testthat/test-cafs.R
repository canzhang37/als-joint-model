test_that("events rank below survivors and earlier events rank lower", {
  long <- data.frame(
    id = rep(1:4, each = 2),
    trt = rep(c(0, 0, 1, 1), each = 2),
    time = rep(c(0, 1), 4),
    y = c(40, 30, 40, 39, 40, 35, 40, 41)
  )
  surv <- data.frame(
    id = 1:4,
    trt = c(0, 0, 1, 1),
    time = c(1, 12, 5, 12),
    event = c(1, 0, 1, 0)
  )
  out <- cafs_test(long, surv)
  expect_equal(order(out$score), c(1, 3, 2, 4))
  expect_equal(unname(out$mean_rank), c(2, 3))
})

test_that("cafs_test gives a p-value in (0, 1]", {
  set.seed(31)
  d <- simulate_trial(n_per_arm = 50)
  p <- cafs_test(d$long, d$surv)$p_value
  expect_gt(p, 0)
  expect_lte(p, 1)
})
