sim <- function(seed) {
  set.seed(seed)
  simulate_trial(n_per_arm = 60, lambda = 0.004, alpha = -0.2)
}

test_that("the analytic score matches numerical differences", {
  d <- sim(21)
  dat <- alsjoint:::jm_data(d$long, d$surv, c(3, 6, 9))
  f <- alsjoint:::jm_funs(dat, 9, NULL)
  p <- alsjoint:::jm_start(d$long, dat, NULL)
  set.seed(22)
  p <- p + rnorm(length(p), 0, 0.05)
  num <- alsjoint:::num_grad(f$fn, p)
  expect_equal(f$gr(p), num, tolerance = 1e-5)
})

test_that("with alpha fixed at 0 the fit equals the LMM fit", {
  d <- sim(23)
  fit <- fit_jm(
    d$long,
    d$surv,
    c(3, 6, 9),
    alpha = 0,
    se = FALSE,
    reltol = 1e-14
  )
  lmm <- nlme::lme(
    y ~ time + time:trt,
    random = ~ time | id,
    data = d$long,
    method = "ML",
    control = nlme::lmeControl(opt = "optim")
  )
  expect_equal(unname(fit$par[1:3]), unname(nlme::fixef(lmm)), tolerance = 1e-5)
  expect_equal(unname(fit$variance[["sigma"]]), lmm$sigma, tolerance = 1e-5)
})

test_that("9 quadrature nodes give the same likelihood as 15", {
  d <- sim(24)
  fit <- fit_jm(d$long, d$surv, c(3, 6, 9), se = FALSE)
  dat <- alsjoint:::jm_data(d$long, d$surv, c(3, 6, 9))
  f15 <- alsjoint:::jm_funs(dat, 15, NULL)
  expect_lt(abs(f15$fn(fit$par) + fit$logLik), 1e-3)
})

test_that("fit_jm recovers the association", {
  d <- sim(25)
  fit <- fit_jm(d$long, d$surv, c(3, 6, 9))
  a <- fit$coef[fit$coef$term == "alpha", ]
  expect_equal(fit$convergence, 0)
  expect_lt(abs(a$estimate + 0.2), 4 * a$se)
})

test_that("patients without measurements are refused", {
  d <- sim(26)
  long <- d$long[d$long$id != 5, ]
  expect_error(fit_jm(long, d$surv, c(3, 6, 9)), "at least one measurement")
})
