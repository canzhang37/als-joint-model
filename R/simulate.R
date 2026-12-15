#' Simulate a two-arm trial with a declining score and death
#'
#' Each patient's true score falls linearly with a random intercept and a
#' random slope. The hazard of death depends on the current true score, so
#' the patients who decline fastest tend to leave the study first.
#'
#' @param n_per_arm Patients per arm.
#' @param beta0 Mean baseline score.
#' @param beta1 Mean slope per month on placebo.
#' @param beta2 Treatment effect on the slope.
#' @param sd_b0,sd_b1 Standard deviations of the random intercept and the
#'   random slope (independent).
#' @param sigma Residual standard deviation.
#' @param lambda Hazard of death per month at a current score of `center`.
#' @param alpha Log hazard ratio per point of the current true score.
#' @param gamma Direct treatment effect on the log hazard.
#' @param drop_rate Hazard of dropout for other reasons, per month.
#' @param visits Visit months. The last one ends follow-up.
#' @param center Score at which the hazard equals `lambda`.
#' @return A list of two data frames: `long`, one row per visit (`id`,
#'   `trt`, `time`, `y`), and `surv`, one row per patient (`id`, `trt`,
#'   `time`, `event`).
#' @examples
#' set.seed(1)
#' d <- simulate_trial(n_per_arm = 50)
#' head(d$long)
#' table(arm = d$surv$trt, event = d$surv$event)
#' @export
simulate_trial <- function(
  n_per_arm = 150,
  beta0 = 38,
  beta1 = -1,
  beta2 = 0.25,
  sd_b0 = 5,
  sd_b1 = 0.5,
  sigma = 2,
  lambda = 0.02,
  alpha = -0.2,
  gamma = 0,
  drop_rate = 0.005,
  visits = 0:12,
  center = 38
) {
  n <- 2 * n_per_arm
  trt <- rep(0:1, each = n_per_arm)
  a <- beta0 + stats::rnorm(n, 0, sd_b0)
  s <- beta1 + beta2 * trt + stats::rnorm(n, 0, sd_b1)
  death <- event_time(
    stats::rexp(n),
    a - center,
    s,
    lambda * exp(gamma * trt),
    alpha
  )
  drop <- stats::rexp(n, drop_rate)
  end <- max(visits)
  time <- pmin(death, drop, end)
  surv <- data.frame(
    id = seq_len(n),
    trt = trt,
    time = time,
    event = as.integer(death <= pmin(drop, end))
  )

  seen <- outer(time, visits, ">=")
  id <- row(seen)[seen]
  vt <- visits[col(seen)[seen]]
  o <- order(id, vt)
  id <- id[o]
  vt <- vt[o]
  y <- a[id] + s[id] * vt + stats::rnorm(length(id), 0, sigma)
  list(
    long = data.frame(id = id, trt = trt[id], time = vt, y = y),
    surv = surv
  )
}

#' Probability of the event by a time horizon on placebo
#'
#' Averages over the random intercept and slope with Gauss-Hermite
#' quadrature. The cumulative hazard has a closed form because the true
#' score is linear in time. Used to calibrate `lambda`.
#'
#' @inheritParams simulate_trial
#' @param end Time horizon.
#' @param nodes Quadrature nodes per random effect.
#' @return The probability, ignoring dropout.
#' @examples
#' event_prob(lambda = 0.02, alpha = -0.2)
#' @export
event_prob <- function(
  lambda,
  alpha,
  beta0 = 38,
  beta1 = -1,
  sd_b0 = 5,
  sd_b1 = 0.5,
  end = 12,
  center = 38,
  nodes = 40
) {
  gh <- statmod::gauss.quad.prob(nodes, "normal")
  a <- beta0 - center + sd_b0 * gh$nodes
  s <- beta1 + sd_b1 * gh$nodes
  h <- outer(a, s, function(a, s) lambda * seg_integral(a, s, 0, end, alpha))
  1 - sum(outer(gh$weights, gh$weights) * exp(-h))
}

# int_l^u exp(alpha * (a + s * v)) dv
seg_integral <- function(a, s, l, u, alpha) {
  len <- u - l
  exp(alpha * (a + s * l)) * len * exprel(alpha * s * len)
}

# expm1(x) / x without the 0 / 0
exprel <- function(x) {
  out <- expm1(x) / x
  small <- which(abs(x) < 1e-8)
  out[small] <- 1 + x[small] / 2
  out
}

# solves H(t) = e, hazard k exp(alpha (a + s t))
event_time <- function(e, a, s, k, alpha) {
  rate <- k * exp(alpha * a)
  g <- alpha * s
  t <- e / rate
  ok <- abs(g) > 1e-12
  arg <- g[ok] * e[ok] / rate[ok]
  t[ok] <- ifelse(arg > -1, log1p(pmax(arg, -1)) / g[ok], Inf)
  t
}
