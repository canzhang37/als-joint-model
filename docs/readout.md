# Readout: joint models for ALS functional decline when patients die

All numbers come from `results/*.csv`, produced by the scripts in `analysis/` under the plan in `docs/design.md`. Each scenario has 500 simulated trials with 150 patients per arm. Every fit converged: the MMRM never needed its fallback covariance, and no joint model fit failed. Five of the seven pre-registered checks were met. P3 and P5 were missed, and the reasons are below.

## Verdicts

| Check | Criterion | Result | Met |
|---|---|---|---|
| C1 | With alpha fixed at 0 the joint model equals `nlme::lme` (ML); 9 and 15 quadrature nodes give the same log-likelihood | largest difference 1.6e-7; log-likelihoods equal to 12 decimals | yes |
| P1 | S1: MMRM, LMM and JM have bias/SD below 0.1 and coverage 93% to 97% | bias/SD -0.031 to -0.017, coverage 94.8% to 95.6% | yes |
| P2 | S2 and S3: JM has bias/SD below 0.1 and coverage 93% to 97% | bias/SD 0.002 and 0.052, coverage 96.0% and 94.2% | yes |
| P3 | S3: LMM and MMRM attenuated by at least 10% (mean at most 2.7) | means 3.02 (LMM) and 3.01 (MMRM) | no |
| P4 | S4: type I error of all four methods 3.1% to 6.9% | MMRM 5.4%, LMM 6.6%, JM 5.8%, CAFS 6.0% | yes |
| P5 | S3: CAFS has more power than the MMRM | 89.4% against 96.0% | no |
| P6 | PBC data: association above 0; no treatment effect on the slope in LMM and JM | alpha 1.23 (1.05 to 1.41); slope difference intervals cover 0 in both | yes |

Software: 11 unit tests (22 expectations) pass, including the analytic score against numerical differences and `event_time()` against `integrate()`. `R CMD check --as-cran --no-manual` gives 0 errors, 0 warnings and 3 notes (new submission, the empty YEAR field left blank on purpose, and no internet to check the clock).

## Results by scenario

The true difference at month 12 is 3 points in S1 to S3 and S5, and 0 in S4. SD is the empirical standard deviation of the estimates over the 500 trials, SE / SD the ratio of the mean model standard error to it, and RMSE the root mean squared error. Monte Carlo standard errors are about 0.035 for a mean estimate, 1% for coverage and power near 95%, and 1% for a type I error of 5%.

| Scenario | Method | Mean estimate | SD | Bias / SD | RMSE | SE / SD | Coverage | p < 0.05 |
|---|---|---|---|---|---|---|---|---|
| S1 | MMRM | 2.99 | 0.80 | -0.017 | 0.796 | 1.01 | 95.6% | 97.0% |
| S1 | LMM | 2.98 | 0.76 | -0.031 | 0.761 | 1.01 | 94.8% | 97.6% |
| S1 | JM | 2.98 | 0.76 | -0.031 | 0.761 | 1.00 | 94.8% | 97.6% |
| S1 | CAFS |  |  |  |  |  |  | 66.2% |
| S2 | MMRM | 3.00 | 0.78 | 0.005 | 0.784 | 1.02 | 96.2% | 96.6% |
| S2 | LMM | 3.00 | 0.76 | -0.006 | 0.760 | 0.99 | 95.8% | 97.8% |
| S2 | JM | 3.00 | 0.76 | 0.002 | 0.763 | 0.99 | 96.0% | 97.8% |
| S2 | CAFS |  |  |  |  |  |  | 79.0% |
| S3 | MMRM | 3.01 | 0.80 | 0.006 | 0.796 | 0.99 | 93.2% | 96.0% |
| S3 | LMM | 3.02 | 0.74 | 0.024 | 0.744 | 1.00 | 94.4% | 97.4% |
| S3 | JM | 3.04 | 0.75 | 0.052 | 0.750 | 1.00 | 94.2% | 97.6% |
| S3 | CAFS |  |  |  |  |  |  | 89.4% |
| S4 | MMRM | 0.04 | 0.80 | 0.055 | 0.803 | 0.98 | 94.6% | 5.4% |
| S4 | LMM | 0.04 | 0.76 | 0.052 | 0.760 | 0.98 | 93.4% | 6.6% |
| S4 | JM | 0.04 | 0.77 | 0.051 | 0.766 | 0.97 | 94.2% | 5.8% |
| S4 | CAFS |  |  |  |  |  |  | 6.0% |
| S5 | MMRM | 2.74 | 1.01 | -0.256 | 1.046 | 0.99 | 93.8% | 76.4% |
| S5 | LMM | 2.79 | 0.96 | -0.221 | 0.978 | 0.98 | 95.2% | 83.2% |
| S5 | JM | 2.96 | 0.99 | -0.045 | 0.993 | 0.98 | 94.8% | 84.8% |
| S5 | CAFS |  |  |  |  |  |  | 58.4% |

In S1 to S4 about 29 of 150 placebo patients had the event (20% minus a few lost to dropout), against 29, 25 and 21 drug patients in S1, S2 and S3: when decline drives the hazard, slowing decline also prevents deaths.

## Why the simpler models were not biased (P3)

I expected the deaths of the fastest decliners to make the placebo arm look better than it is and so shrink the treatment effect. That did not happen in S1 to S4. With a visit every month and a residual SD of 2 points against a between-patient slope SD of 0.5 points per month, a few visits are enough to estimate each patient's slope well. The patients who die are then mostly the ones whose observed scores were already falling fast, so whether a visit is missing depends mainly on what was observed, which is the missing-at-random assumption the MMRM and LMM rely on. The LMM's random slopes carry each patient's early trend forward, and the MMRM's unstructured covariance does the same visit by visit.

## Post hoc scenario S5

S5 was added after the results above (Amendment 1 in the design) to see when the data say too little about each patient. It keeps the strong link of S3 but has visits every 3 months, a residual SD of 4 and 35% placebo deaths by month 12. Here the MMRM and LMM were biased toward zero by 8.7% and 7.0% (about 5 Monte Carlo standard errors each) while the joint model was off by 1.5% (1 standard error). The joint model's estimates were more spread out (SD 0.99 against 0.96), so its RMSE of 0.99 was no better than the LMM's 0.98, and the MMRM's was 1.05. Power was 76.4%, 83.2% and 84.8%. All three intervals kept their coverage (93.8% to 95.2%). S5 has no pass or fail criterion.

## CAFS (P5)

CAFS kept its type I error and gained power as the link got stronger (66.2%, 79.0%, 89.4% in S1 to S3), because a drug that slows decline also delays death and CAFS counts both. It still had less power than the model-based tests in every scenario. In these trials most patients survive to month 12, so CAFS ranks most of them by a single change score from baseline to the last visit, which uses less information than a model of all the visits. In S5 its power was 58.4%.

## The association between decline and death

Not pre-registered. The joint model's estimate of alpha (log hazard ratio per point of current ALSFRS-R) had mean 0.0003, -0.100, -0.205, -0.207 and -0.205 for true values 0, -0.1, -0.2, -0.2 and -0.2, with SDs of 0.022 to 0.027. Neither the MMRM nor the LMM can estimate this quantity, which is what a trial needs to say how much of a survival benefit runs through slower functional decline.

## PBC example

`survival::pbcseq` has 312 randomized patients with 1,945 bilirubin measurements and 140 deaths (transplants censored). With log bilirubin as the longitudinal outcome, time in years and baseline hazard breaks at the quartiles of the death times (2.08, 3.72 and 6.66 years), the joint model gives alpha = 1.23 (SE 0.093): each unit of current log bilirubin multiplies the hazard by 3.4, and each doubling of bilirubin by 2.3. Log bilirubin rose 0.18 per year on placebo, and the treatment-by-time effect was 0.003 (95% CI -0.045 to 0.050) in the LMM and 0.005 (-0.043 to 0.053) in the joint model. The direct treatment effect on the hazard was 0.04 (-0.31 to 0.39).

## Limitations

The simulated decline is linear with normal errors and is not bounded at 0 or 48, while real ALSFRS-R curves bend and have floor effects. The hazard depends only on the current value of the score, not on its slope. The trial size, visit schedule and event rate are those of one plausible phase 3 design, so the findings, including the lack of bias in S1 to S4, should not be carried to trials with sparser visits or more deaths without checking (S5 is one such check). The MMRM uses a normal-quantile Wald interval rather than Satterthwaite degrees of freedom, which makes little difference at 300 patients.
