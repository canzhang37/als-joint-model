# Figures: estimates and rejection rates.
library(ggplot2)

files <- c("results/sim_reps.csv", "results/sim_reps_S5.csv")
reps <- do.call(rbind, lapply(files[file.exists(files)], read.csv))
summ <- read.csv("results/sim_summary.csv")
labels <- c(
  S1 = "S1: death unrelated to decline",
  S2 = "S2: moderate link",
  S3 = "S3: strong link",
  S4 = "S4: strong link, no drug effect",
  S5 = "S5 (post hoc): sparse visits"
)
methods <- c("MMRM", "LMM", "JM", "CAFS")
truth <- data.frame(scenario = names(labels), truth = c(3, 3, 3, 0, 3))

est <- reps[reps$method != "CAFS" & !is.na(reps$estimate), ]
est$method <- factor(est$method, methods[1:3])
p1 <- ggplot(est, aes(method, estimate)) +
  geom_hline(
    data = truth,
    aes(yintercept = truth),
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_boxplot(outlier.size = 0.6, fill = "grey90", width = 0.6) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 2.4,
    fill = "black"
  ) +
  facet_wrap(~scenario, nrow = 1, labeller = as_labeller(labels)) +
  labs(
    x = NULL,
    y = "Estimated difference at month 12 (points)",
    title = "Treatment effect on ALSFRS-R at month 12, 500 trials per scenario",
    caption = "S5: visits every 3 months, residual SD 4, 35% placebo deaths by month 12.",
    subtitle = "Dashed line: true effect. Diamond: mean estimate."
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave("figures/estimates.png", p1, width = 12, height = 4.2, dpi = 150)

summ$method <- factor(summ$method, methods)
summ$lo <- pmax(summ$reject - 1.96 * summ$reject_mcse, 0)
summ$hi <- pmin(summ$reject + 1.96 * summ$reject_mcse, 1)
ref <- data.frame(scenario = "S4", y = 0.05)
p2 <- ggplot(summ, aes(method, reject)) +
  geom_hline(
    data = ref,
    aes(yintercept = y),
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(size = 2.2) +
  facet_wrap(
    ~scenario,
    nrow = 1,
    scales = "free_y",
    labeller = as_labeller(labels)
  ) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = NULL,
    y = "Trials with p < 0.05",
    title = "Power (S1 to S3, S5) and type I error (S4)",
    subtitle = "Bars: 95% Monte Carlo interval. Dashed line: 5%. Each panel has its own scale.",
    caption = "S5: visits every 3 months, residual SD 4, 35% placebo deaths by month 12."
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave("figures/rejection.png", p2, width = 12, height = 3.6, dpi = 150)
