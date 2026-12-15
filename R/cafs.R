#' Combined assessment of function and survival (CAFS)
#'
#' Ranks every patient on one scale. Patients with the event rank below all
#' others, earlier events lower. Patients without the event are ranked by the
#' change in the score from baseline to their last visit. The two arms are
#' compared with the Wilcoxon rank-sum test.
#'
#' @inheritParams fit_jm
#' @return A list with `p_value`, the `mean_rank` in each arm and the
#'   per-patient `score` used for ranking (in the order of `surv`).
#' @examples
#' set.seed(3)
#' d <- simulate_trial(n_per_arm = 60)
#' cafs_test(d$long, d$surv)$p_value
#' @export
cafs_test <- function(long, surv) {
  long <- long[order(long$id, long$time), ]
  first <- long[!duplicated(long$id), ]
  last <- long[!duplicated(long$id, fromLast = TRUE), ]
  change <- last$y[match(surv$id, last$id)] - first$y[match(surv$id, first$id)]
  # any event ranks below any change in score
  score <- ifelse(surv$event == 1, surv$time - 1e6, change)
  test <- stats::wilcox.test(
    score[surv$trt == 1],
    score[surv$trt == 0],
    exact = FALSE
  )
  list(
    p_value = test$p.value,
    mean_rank = c(tapply(rank(score), surv$trt, mean)),
    score = score
  )
}
