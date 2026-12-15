#' Fit a shared random effects joint model
#'
#' The longitudinal part is a linear mixed model with a random intercept and
#' slope, `y ~ time + time:trt`. The hazard has a piecewise constant baseline,
#' a treatment effect and the current true value of the longitudinal outcome,
#' `h(t) = h0(t) exp(gamma trt + alpha (m(t) - center))`. Parameters are
#' estimated by maximum likelihood. The random effects are integrated out with
#' Gauss-Hermite quadrature centred at their posterior given the longitudinal
#' data, which is exact for the longitudinal part, and the cumulative hazard
#' has a closed form because `m(t)` is linear in time.
#'
#' @param long Data frame with columns `id`, `trt` (0 or 1), `time` and `y`.
#' @param surv Data frame with one row per patient: `id`, `trt`, `time` and
#'   `event` (1 for the event, 0 for censoring).
#' @param breaks Interior cut points of the baseline hazard.
#' @param nodes Quadrature nodes per random effect.
#' @param alpha Fixes the association at this value. `NULL` estimates it.
#' @param se Compute standard errors from the numerical Hessian.
#' @param reltol Relative convergence tolerance passed to [stats::optim()].
#' @return An object of class `alsjoint_fit`, a list with `coef` (estimates
#'   and standard errors of the regression parameters), `variance` (residual
#'   SD, random-effect SDs and their correlation), `logLik`, `par`, `vcov`,
#'   `convergence` and `center`.
#' @examples
#' set.seed(2)
#' d <- simulate_trial(n_per_arm = 60)
#' fit <- fit_jm(d$long, d$surv, breaks = c(3, 6, 9), se = FALSE)
#' fit$coef
#' @export
fit_jm <- function(
  long,
  surv,
  breaks,
  nodes = 9,
  alpha = NULL,
  se = TRUE,
  reltol = 1e-10
) {
  dat <- jm_data(long, surv, breaks)
  start <- jm_start(long, dat, alpha)
  f <- jm_funs(dat, nodes, alpha)
  opt <- stats::optim(
    start,
    f$fn,
    f$gr,
    method = "BFGS",
    control = list(maxit = 1000, reltol = reltol)
  )
  v <- matrix(NA_real_, length(opt$par), length(opt$par))
  if (se) {
    v <- tryCatch(solve(grad_hess(f$gr, opt$par)), error = function(e) v)
  }
  dimnames(v) <- list(names(opt$par), names(opt$par))
  keep <- intersect(
    c("(Intercept)", "time", "time:trt", "gamma", "alpha"),
    names(opt$par)
  )
  p <- opt$par
  structure(
    list(
      coef = data.frame(
        term = keep,
        estimate = unname(p[keep]),
        se = unname(sqrt(diag(v)[keep]))
      ),
      variance = c(
        sigma = exp(p[["log_sigma"]]),
        sd_intercept = exp(p[["log_sd0"]]),
        sd_slope = exp(p[["log_sd1"]]),
        rho = tanh(p[["z_rho"]])
      ),
      logLik = -opt$value,
      par = p,
      vcov = v,
      convergence = opt$convergence,
      center = dat$center
    ),
    class = "alsjoint_fit"
  )
}

#' @export
print.alsjoint_fit <- function(x, ...) {
  cat("Joint model, log-likelihood", format(x$logLik, nsmall = 2), "\n")
  print(x$coef, row.names = FALSE, digits = 4)
  invisible(x)
}

jm_data <- function(long, surv, breaks) {
  surv <- surv[order(surv$id), ]
  long <- long[order(long$id, long$time), ]
  idx <- match(long$id, surv$id)
  if (anyNA(idx) || !all(seq_len(nrow(surv)) %in% idx)) {
    stop("Every patient needs survival data and at least one measurement.")
  }
  n <- nrow(surv)
  first <- !duplicated(idx)
  cuts <- c(0, sort(breaks), Inf)
  list(
    idx = idx,
    t = long$time,
    y = long$y,
    trt_l = long$trt,
    n_i = tabulate(idx, n),
    st = rowsum(long$time, idx)[, 1],
    stt = rowsum(long$time^2, idx)[, 1],
    trt = surv$trt,
    time = surv$time,
    event = surv$event,
    cuts = cuts,
    piece = findInterval(surv$time, cuts),
    center = mean(long$y[first])
  )
}

jm_start <- function(long, dat, alpha) {
  fit <- tryCatch(
    nlme::lme(
      y ~ time + time:trt,
      random = ~ time | id,
      data = long,
      method = "ML",
      control = nlme::lmeControl(opt = "optim")
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    beta <- stats::coef(stats::lm(y ~ time + time:trt, data = long))
    ln <- c(log(stats::sd(long$y) / 2), log(stats::sd(long$y) / 2), log(0.1), 0)
  } else {
    beta <- nlme::fixef(fit)
    d <- nlme::getVarCov(fit)
    ln <- c(
      log(fit$sigma),
      0.5 * log(d[1, 1]),
      0.5 * log(d[2, 2]),
      atanh(max(min(stats::cov2cor(d)[1, 2], 0.9), -0.9))
    )
  }
  # crude piecewise rates as the baseline start
  k <- length(dat$cuts) - 1
  expo <- sapply(seq_len(k), function(j) {
    sum(pmax(pmin(dat$time, dat$cuts[j + 1]) - dat$cuts[j], 0))
  })
  ev <- tabulate(dat$piece[dat$event == 1], k)
  eta <- log((ev + 0.5) / pmax(expo, 1e-8))
  p <- c(beta, ln, eta, 0)
  names(p) <- c(
    "(Intercept)",
    "time",
    "time:trt",
    "log_sigma",
    "log_sd0",
    "log_sd1",
    "z_rho",
    paste0("eta", seq_len(k)),
    "gamma"
  )
  if (is.null(alpha)) {
    p <- c(p, alpha = 0)
  }
  p
}

jm_funs <- function(dat, nodes, alpha_fixed) {
  gh <- statmod::gauss.quad.prob(nodes, "normal")
  z1 <- rep(gh$nodes, times = nodes)
  z2 <- rep(gh$nodes, each = nodes)
  w <- rep(gh$weights, times = nodes) * rep(gh$weights, each = nodes)
  k <- length(dat$cuts) - 1
  n <- length(dat$trt)
  idx <- dat$idx
  t <- dat$t
  last <- NULL

  calc <- function(p) {
    if (identical(p, last$p)) {
      return(last)
    }
    beta <- p[1:3]
    s2 <- exp(2 * p[[4]])
    sd0 <- exp(p[[5]])
    sd1 <- exp(p[[6]])
    rho <- tanh(p[[7]])
    eta <- p[7 + seq_len(k)]
    gamma <- p[[8 + k]]
    alpha <- if (is.null(alpha_fixed)) p[[9 + k]] else alpha_fixed

    # longitudinal part: exact marginal and posterior
    d11 <- sd0^2
    d22 <- sd1^2
    d12 <- rho * sd0 * sd1
    det_d <- d11 * d22 - d12^2
    di11 <- d22 / det_d
    di22 <- d11 / det_d
    di12 <- -d12 / det_d
    r <- dat$y - beta[1] - beta[2] * t - beta[3] * t * dat$trt_l
    u1 <- rowsum(r, idx)[, 1] / s2
    u2 <- rowsum(t * r, idx)[, 1] / s2
    rr <- rowsum(r^2, idx)[, 1] / s2
    p11 <- di11 + dat$n_i / s2
    p12 <- di12 + dat$st / s2
    p22 <- di22 + dat$stt / s2
    det_p <- p11 * p22 - p12^2
    v11 <- p22 / det_p
    v12 <- -p12 / det_p
    v22 <- p11 / det_p
    mu1 <- v11 * u1 + v12 * u2
    mu2 <- v12 * u1 + v22 * u2
    # extreme trial points give NaN, rejected below
    ll_y <- suppressWarnings(
      -0.5 *
        (dat$n_i *
          log(2 * pi * s2) +
          log(det_d) +
          log(det_p) +
          rr -
          u1 * mu1 -
          u2 * mu2)
    )

    # survival part at the quadrature points
    l11 <- sqrt(v11)
    l21 <- v12 / l11
    l22 <- sqrt(pmax(v22 - l21^2, 0))
    b0 <- mu1 + outer(l11, z1)
    b1 <- mu2 + outer(l21, z1) + outer(l22, z2)
    a <- beta[[1]] - dat$center + b0
    s <- beta[[2]] + beta[[3]] * dat$trt + b1
    g <- alpha * s
    lin <- gamma * dat$trt
    h_tot <- h_one <- 0
    h_piece <- vector("list", k)
    # exp(alpha (m(lo) - center)), carried forward
    e_lo <- exp(alpha * a)
    for (j in seq_len(k)) {
      lo <- dat$cuts[j]
      len <- pmax(pmin(dat$cuts[j + 1], dat$time) - lo, 0)
      if (all(len == 0)) {
        h_piece[[j]] <- 0
        next
      }
      gl <- g * len
      em1 <- expm1(gl)
      # int_0^1 exp(gl x) dx and int_0^1 x exp(gl x) dx
      r0 <- em1 / gl
      r1 <- (gl * (em1 + 1) - em1) / gl^2
      small <- which(abs(gl) < 1e-3)
      r0[small] <- 1 + gl[small] / 2 + gl[small]^2 / 6
      r1[small] <- 0.5 + gl[small] / 3 + gl[small]^2 / 8
      e_j <- exp(eta[j] + lin) * e_lo * len
      h_piece[[j]] <- e_j * r0
      h_tot <- h_tot + h_piece[[j]]
      h_one <- h_one + e_j * (lo * r0 + len * r1)
      # only patients still at risk use the next piece
      e_lo <- e_lo * (em1 + 1)
    }
    ls <- dat$event *
      (eta[dat$piece] + lin + alpha * (a + s * dat$time)) -
      h_tot
    m <- ls[cbind(seq_len(n), max.col(ls, "first"))]
    q <- exp(ls - m) * rep(w, each = n)
    tot <- rowSums(q)
    val <- -sum(ll_y + m + log(tot))
    if (!is.finite(val)) {
      last <<- list(p = p, val = 1e10, grad = numeric(length(p)))
      return(last)
    }

    # score = posterior mean of complete-data score
    q <- q / tot
    pm <- function(x) rowSums(q * x)
    bb0 <- pm(b0)
    bb1 <- pm(b1)
    c00 <- pm(b0^2) - bb0^2
    c01 <- pm(b0 * b1) - bb0 * bb1
    c11 <- pm(b1^2) - bb1^2
    e_h <- pm(h_tot)
    e_h1 <- pm(h_one)
    res <- r - bb0[idx] - bb1[idx] * t
    d_t <- dat$event * dat$time
    g_beta <- c(
      sum(res) / s2 + alpha * sum(dat$event - e_h),
      sum(t * res) / s2 + alpha * sum(d_t - e_h1),
      sum(t * dat$trt_l * res) / s2 + alpha * sum(dat$trt * (d_t - e_h1))
    )
    rss <- sum(res^2) + sum(dat$n_i * c00 + 2 * dat$st * c01 + dat$stt * c11)
    g_sigma <- -sum(dat$n_i) + rss / s2
    m11 <- sum(c00 + bb0^2)
    m12 <- sum(c01 + bb0 * bb1)
    m22 <- sum(c11 + bb1^2)
    # d/dD of -n/2 log|D| - tr(D^-1 M) / 2
    a11 <- di11 * m11 + di12 * m12
    a12 <- di11 * m12 + di12 * m22
    a21 <- di12 * m11 + di22 * m12
    a22 <- di12 * m12 + di22 * m22
    gd11 <- 0.5 * (-n * di11 + a11 * di11 + a12 * di12)
    gd12 <- 0.5 * (-n * di12 + a11 * di12 + a12 * di22)
    gd22 <- 0.5 * (-n * di22 + a21 * di12 + a22 * di22)
    g_d <- c(
      gd11 * 2 * d11 + 2 * gd12 * d12,
      gd22 * 2 * d22 + 2 * gd12 * d12,
      2 * gd12 * (1 - rho^2) * sd0 * sd1
    )
    g_eta <- vapply(
      seq_len(k),
      function(j) sum(dat$event * (dat$piece == j)) - sum(pm(h_piece[[j]])),
      numeric(1)
    )
    g_gamma <- sum(dat$trt * (dat$event - e_h))
    grad <- c(g_beta, g_sigma, g_d, g_eta, g_gamma)
    if (is.null(alpha_fixed)) {
      e_m <- beta[[1]] -
        dat$center +
        bb0 +
        (beta[[2]] + beta[[3]] * dat$trt + bb1) * dat$time
      grad <- c(grad, sum(dat$event * e_m) - sum(pm(a * h_tot + s * h_one)))
    }
    last <<- list(p = p, val = val, grad = -grad)
    last
  }
  list(fn = function(p) calc(p)$val, gr = function(p) calc(p)$grad)
}

num_grad <- function(f, p, h = 1e-5) {
  vapply(
    seq_along(p),
    function(j) {
      e <- replace(numeric(length(p)), j, h)
      (f(p + e) - f(p - e)) / (2 * h)
    },
    numeric(1)
  )
}

# central differences of the analytic gradient
grad_hess <- function(gr, p, h = 1e-5) {
  out <- vapply(
    seq_along(p),
    function(j) {
      e <- replace(numeric(length(p)), j, h)
      (gr(p + e) - gr(p - e)) / (2 * h)
    },
    numeric(length(p))
  )
  (out + t(out)) / 2
}
