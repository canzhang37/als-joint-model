# Bias, coverage, rejection rates and checks.
# S5 (post hoc) is summarised but not checked.
files <- c("results/sim_reps.csv", "results/sim_reps_S5.csv")
reps <- do.call(rbind, lapply(files[file.exists(files)], read.csv))
scen <- read.csv("results/scenarios.csv")
reps$truth <- 12 * scen$beta2[match(reps$scenario, scen$scenario)]

rows <- split(reps, list(reps$scenario, reps$method), drop = TRUE)
summ <- do.call(
  rbind,
  lapply(rows, function(d) {
    ok <- !is.na(d$p_value)
    e <- d$estimate[ok]
    s <- d$se[ok]
    has_est <- any(!is.na(e))
    rej <- mean(d$p_value[ok] < 0.05)
    data.frame(
      scenario = d$scenario[1],
      method = d$method[1],
      n_ok = sum(ok),
      truth = d$truth[1],
      mean_est = if (has_est) mean(e) else NA,
      sd_est = if (has_est) sd(e) else NA,
      bias_sd = if (has_est) (mean(e) - d$truth[1]) / sd(e) else NA,
    rmse = if (has_est) sqrt(mean((e - d$truth[1])^2)) else NA,
      mean_se_sd = if (has_est) mean(s) / sd(e) else NA,
      coverage = if (has_est) {
        mean(abs(e - d$truth[1]) <= qnorm(0.975) * s)
      } else {
        NA
      },
      reject = rej,
      reject_mcse = sqrt(rej * (1 - rej) / sum(ok))
    )
  })
)
summ$method <- factor(summ$method, c("MMRM", "LMM", "JM", "CAFS"))
summ <- summ[order(summ$scenario, summ$method), ]
rownames(summ) <- NULL
write.csv(summ, "results/sim_summary.csv", row.names = FALSE)
print(summ, digits = 3)

get <- function(s, m, col) summ[summ$scenario == s & summ$method == m, col]
in_band <- function(x, lo, hi) x >= lo & x <= hi
p1 <- all(sapply(c("MMRM", "LMM", "JM"), function(m) {
  abs(get("S1", m, "bias_sd")) < 0.1 &&
    in_band(get("S1", m, "coverage"), 0.93, 0.97)
}))
p2 <- all(sapply(c("S2", "S3"), function(s) {
  abs(get(s, "JM", "bias_sd")) < 0.1 &&
    in_band(get(s, "JM", "coverage"), 0.93, 0.97)
}))
p3 <- get("S3", "LMM", "mean_est") <= 2.7 &&
  get("S3", "MMRM", "mean_est") <= 2.7
p4 <- all(in_band(summ$reject[summ$scenario == "S4"], 0.031, 0.069))
p5 <- get("S3", "CAFS", "reject") > get("S3", "MMRM", "reject")
checks <- data.frame(
  check = c("P1", "P2", "P3", "P4", "P5"),
  criterion = c(
    "S1: MMRM, LMM, JM |bias|/SD < 0.1 and coverage 93-97%",
    "S2, S3: JM |bias|/SD < 0.1 and coverage 93-97%",
    "S3: LMM and MMRM mean estimate <= 2.7 (truth 3.0)",
    "S4: type I error of all four methods 3.1-6.9%",
    "S3: CAFS power above MMRM power"
  ),
  pass = c(p1, p2, p3, p4, p5)
)
print(checks)
write.csv(checks, "results/checks_sim.csv", row.names = FALSE)
