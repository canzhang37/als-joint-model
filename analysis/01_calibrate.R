# Baseline hazard per scenario from the share of
# placebo deaths by month 12 (no dropout).
# S5 is post hoc.
pkgload::load_all(quiet = TRUE)

scenarios <- data.frame(
  scenario = c("S1", "S2", "S3", "S4", "S5"),
  alpha = c(0, -0.1, -0.2, -0.2, -0.2),
  beta2 = c(0.25, 0.25, 0.25, 0, 0.25),
  target = c(0.2, 0.2, 0.2, 0.2, 0.35),
  sigma = c(2, 2, 2, 2, 4),
  visit_every = c(1, 1, 1, 1, 3)
)
scenarios$lambda <- mapply(
  function(a, p) {
    uniroot(\(l) event_prob(l, a) - p, c(1e-6, 1), tol = 1e-12)$root
  },
  scenarios$alpha,
  scenarios$target
)
scenarios$p12 <- mapply(event_prob, scenarios$lambda, scenarios$alpha)
print(scenarios)
write.csv(scenarios, "results/scenarios.csv", row.names = FALSE)
