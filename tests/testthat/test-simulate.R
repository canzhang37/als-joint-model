test_that("simulate_trial returns one survival row per patient", {
  set.seed(11)
  d <- simulate_trial(n_per_arm = 40)
  expect_equal(nrow(d$surv), 80)
  expect_named(d$long, c("id", "trt", "time", "y"))
  expect_true(all(d$long$time <= d$surv$time[d$long$id]))
  expect_true(all(tapply(d$long$time, d$long$id, min) == 0))
  expect_true(all(d$surv$time <= 12))
})

test_that("event_time inverts the cumulative hazard", {
  a <- c(-3, 0, 4)
  s <- c(-1.5, -0.2, -0.5)
  e <- c(0.3, 1, 2)
  t <- alsjoint:::event_time(e, a, s, 0.01, -0.2)
  for (i in seq_along(t)) {
    h <- integrate(\(u) 0.01 * exp(-0.2 * (a[i] + s[i] * u)), 0, t[i])$value
    expect_equal(h, e[i], tolerance = 1e-6)
  }
})

test_that("event_time handles a zero association and a falling hazard", {
  expect_equal(alsjoint:::event_time(1, 0, -1, 0.1, 0), 10)
  # a fading hazard may never reach e
  expect_equal(alsjoint:::event_time(5, 0, 1, 0.1, -0.5), Inf)
})

test_that("event_prob agrees with simulated trials", {
  set.seed(12)
  d <- simulate_trial(
    n_per_arm = 20000,
    beta2 = 0,
    lambda = 0.004,
    alpha = -0.2,
    drop_rate = 1e-12
  )
  p <- event_prob(lambda = 0.004, alpha = -0.2)
  obs <- mean(d$surv$event)
  expect_lt(abs(obs - p), 3 * sqrt(p * (1 - p) / 40000))
})
