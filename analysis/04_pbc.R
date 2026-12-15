# Worked example on public data: the Mayo PBC
# trial of D-penicillamine (survival::pbcseq).
pkgload::load_all(quiet = TRUE)

pbc <- survival::pbcseq
# here trt = 1 is D-penicillamine, 0 placebo
# (158 and 154, matched to survival::pbc by id)
long <- data.frame(
  id = pbc$id,
  trt = pbc$trt,
  time = pbc$day / 365.25,
  y = log(pbc$bili)
)
first <- pbc[!duplicated(pbc$id), ]
surv <- data.frame(
  id = first$id,
  trt = first$trt,
  time = first$futime / 365.25,
  event = as.integer(first$status == 2)
)
breaks <- unname(quantile(surv$time[surv$event == 1], c(0.25, 0.5, 0.75)))

lmm <- nlme::lme(y ~ time + time:trt, random = ~ time | id, data = long)
jm <- fit_jm(long, surv, breaks)
print(jm)

out <- rbind(
  data.frame(
    model = "LMM",
    term = "time:trt",
    estimate = unname(nlme::fixef(lmm)["time:trt"]),
    se = sqrt(vcov(lmm)["time:trt", "time:trt"])
  ),
  data.frame(model = "JM", jm$coef)
)
out$lower <- out$estimate - qnorm(0.975) * out$se
out$upper <- out$estimate + qnorm(0.975) * out$se
print(out, digits = 3)
write.csv(out, "results/pbc_fit.csv", row.names = FALSE)

jm_a <- out[out$model == "JM" & out$term == "alpha", ]
slope <- out[out$term == "time:trt", ]
checks <- data.frame(
  check = "P6",
  criterion = paste(
    "PBC: association interval above 0;",
    "treatment-by-time interval contains 0 in LMM and JM"
  ),
  pass = jm_a$lower > 0 && all(slope$lower < 0 & slope$upper > 0)
)
print(checks)
write.csv(checks, "results/checks_pbc.csv", row.names = FALSE)
cat(
  sprintf(
    "%d patients, %d deaths, %d visits; breaks %s years\n",
    nrow(surv),
    sum(surv$event),
    nrow(long),
    paste(round(breaks, 2), collapse = ", ")
  )
)
