# 500 trials per scenario, four analyses each.
# Args: replicates, workers, scenarios.
# S1-S4 go to sim_reps.csv, S5 to sim_reps_S5.csv
args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args) >= 1) as.integer(args[1]) else 500
workers <- if (length(args) >= 2) as.integer(args[2]) else 16
which_scen <- if (length(args) >= 3) {
  strsplit(args[3], ",")[[1]]
} else {
  paste0("S", 1:4)
}
out_file <- if (identical(which_scen, paste0("S", 1:4))) {
  "results/sim_reps.csv"
} else {
  paste0("results/sim_reps_", paste(which_scen, collapse = "_"), ".csv")
}

root <- normalizePath(".")
pkgload::load_all(root, quiet = TRUE)
scen <- read.csv("results/scenarios.csv")

wald <- function(est, se) 2 * pnorm(-abs(est / se))

fit_mmrm <- function(long) {
  base <- long[long$time == 0, ]
  post <- long[long$time > 0, ]
  post$base <- base$y[match(post$id, base$id)]
  post$chg <- post$y - post$base
  post$visit <- factor(post$time, levels = sort(unique(post$time)))
  post$id <- factor(post$id)
  for (cov in c("us", "toeph")) {
    f <- as.formula(paste0(
      "chg ~ base + visit + visit:trt + ",
      cov,
      "(visit | id)"
    ))
    fit <- tryCatch(mmrm::mmrm(f, data = post), error = function(e) NULL)
    if (!is.null(fit) && isTRUE(attr(fit, "converged"))) {
      return(c(
        estimate = unname(coef(fit)["visit12:trt"]),
        se = sqrt(vcov(fit)["visit12:trt", "visit12:trt"]),
        fallback = cov == "toeph"
      ))
    }
  }
  c(estimate = NA, se = NA, fallback = NA)
}

fit_lmm <- function(long) {
  fit <- tryCatch(
    nlme::lme(y ~ time + time:trt, random = ~ time | id, data = long),
    error = function(e) {
      tryCatch(
        nlme::lme(
          y ~ time + time:trt,
          random = ~ time | id,
          data = long,
          control = nlme::lmeControl(opt = "optim")
        ),
        error = function(e) NULL
      )
    }
  )
  if (is.null(fit)) {
    return(c(estimate = NA, se = NA))
  }
  c(
    estimate = 12 * unname(nlme::fixef(fit)["time:trt"]),
    se = 12 * sqrt(vcov(fit)["time:trt", "time:trt"])
  )
}

one_rep <- function(k, r) {
  set.seed(20261215 + 1000 * k + r)
  d <- simulate_trial(
    beta2 = scen$beta2[k],
    alpha = scen$alpha[k],
    lambda = scen$lambda[k],
    sigma = scen$sigma[k],
    visits = seq(0, 12, by = scen$visit_every[k])
  )
  mm <- fit_mmrm(d$long)
  lm <- fit_lmm(d$long)
  jm <- tryCatch(
    fit_jm(d$long, d$surv, breaks = c(3, 6, 9)),
    error = function(e) NULL
  )
  jm_ok <- !is.null(jm) && jm$convergence == 0
  jm_b <- if (jm_ok) jm$coef[jm$coef$term == "time:trt", ] else NULL
  jm_a <- if (jm_ok) jm$coef[jm$coef$term == "alpha", ] else NULL
  cafs <- cafs_test(d$long, d$surv)
  est <- c(
    mm[["estimate"]],
    lm[["estimate"]],
    if (jm_ok) 12 * jm_b$estimate else NA,
    NA
  )
  se <- c(mm[["se"]], lm[["se"]], if (jm_ok) 12 * jm_b$se else NA, NA)
  data.frame(
    scenario = scen$scenario[k],
    rep = r,
    method = c("MMRM", "LMM", "JM", "CAFS"),
    estimate = est,
    se = se,
    p_value = c(wald(est[1:3], se[1:3]), cafs$p_value),
    mmrm_fallback = c(mm[["fallback"]], NA, NA, NA),
    events_placebo = sum(d$surv$event[d$surv$trt == 0]),
    events_drug = sum(d$surv$event[d$surv$trt == 1]),
    alpha_hat = if (jm_ok) jm_a$estimate else NA,
    alpha_se = if (jm_ok) jm_a$se else NA
  )
}

grid <- expand.grid(r = seq_len(n_rep), k = match(which_scen, scen$scenario))
t0 <- Sys.time()
if (workers > 1) {
  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(cl, "root")
  parallel::clusterEvalQ(cl, {
    pkgload::load_all(root, quiet = TRUE)
    NULL
  })
  parallel::clusterExport(
    cl,
    c("scen", "wald", "fit_mmrm", "fit_lmm", "one_rep")
  )
  out <- parallel::clusterMap(
    cl,
    one_rep,
    grid$k,
    grid$r,
    .scheduling = "dynamic"
  )
  parallel::stopCluster(cl)
} else {
  out <- Map(one_rep, grid$k, grid$r)
}
res <- do.call(rbind, out)
cat("elapsed", format(Sys.time() - t0), "\n")
write.csv(res, out_file, row.names = FALSE)
