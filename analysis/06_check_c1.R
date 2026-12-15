# C1: with alpha = 0 the JM equals the LMM,
# and 9 quadrature nodes are enough.
pkgload::load_all(quiet = TRUE)
scen <- read.csv("results/scenarios.csv")

set.seed(20261215)
d <- simulate_trial(alpha = -0.2, lambda = scen$lambda[scen$scenario == "S3"])
fit0 <- fit_jm(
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
diff_lmm <- max(abs(c(
  fit0$par[1:3] - nlme::fixef(lmm),
  fit0$variance[["sigma"]] - lmm$sigma,
  fit0$variance[2:3] - sqrt(diag(nlme::getVarCov(lmm)))
)))

fit <- fit_jm(d$long, d$surv, c(3, 6, 9), se = FALSE)
dat <- alsjoint:::jm_data(d$long, d$surv, c(3, 6, 9))
ll15 <- -alsjoint:::jm_funs(dat, 15, NULL)$fn(fit$par)
diff_nodes <- abs(ll15 - fit$logLik)

out <- data.frame(
  check = "C1",
  max_diff_vs_lme = diff_lmm,
  loglik_diff_9_vs_15_nodes = diff_nodes,
  pass = diff_lmm < 1e-3 && diff_nodes < 1e-3
)
print(out)
write.csv(out, "results/checks_c1.csv", row.names = FALSE)
