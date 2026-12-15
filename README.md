# Joint models for ALS functional decline when patients die

ALS trials usually compare how fast the ALS Functional Rating Scale-Revised (ALSFRS-R, 0 to 48 points) falls in each arm. The patients who decline fastest are also the most likely to die or need permanent ventilation, so their measurements stop early. A mixed-effects model for repeated measures (MMRM) and a linear mixed model with random slopes (LMM) both treat the missing visits as missing at random. A shared random effects joint model (JM) instead fits the score and the time to death together, with a hazard that depends on each patient's current true score. This project asks, by simulation, when the simpler models go wrong, whether the joint model fixes them, and how the combined assessment of function and survival (CAFS), a rank test used in ALS trials, compares.

The criteria were written down before any simulation was run (`docs/design.md`) and the results are reported against them in `docs/readout.md`. In the four planned scenarios (150 patients per arm, monthly visits, 20% of placebo patients dying by month 12) all three models were close to unbiased even when death depended strongly on decline: mean estimates of 2.98 to 3.04 points for a true difference of 3 at month 12, 93% to 96% interval coverage, and type I error of 5.4% to 6.6%. The two slope models had the smaller error (root mean squared error 0.74 to 0.77 points against 0.78 to 0.80 for the MMRM, which does not assume linear decline). The attenuation I expected for the MMRM and LMM did not appear. Monthly measurements with little noise pin down each patient's slope before they die, so the dropout is close to missing at random. CAFS kept its type I error (6.0%) but had less power than the MMRM (89% against 96% under the strongest link). In a scenario added after these results (visits every 3 months, more measurement noise, 35% deaths), the MMRM and LMM underestimated the effect by 9% and 7% while the joint model was within 1.5%, with power of 76%, 83% and 85%. The joint model's estimates were a little more spread out, though, so its root mean squared error (0.99) was no smaller than the LMM's (0.98): it removes the bias, not the error. The joint model also estimates how strongly decline drives the hazard, which the other analyses cannot. Its mean estimate was within 0.007 of the truth in every scenario.

![Estimates by scenario](figures/estimates.png)

![Power and type I error](figures/rejection.png)

The code is a small R package, `alsjoint`. `simulate_trial()` simulates a two-arm trial with linear decline, random intercepts and slopes, a hazard that depends on the current true score, and independent dropout. `event_prob()` gives the probability of death by a time horizon and is used to calibrate the baseline hazard. `fit_jm()` fits the joint model by maximum likelihood with a piecewise constant baseline hazard. The random effects are integrated out with Gauss-Hermite quadrature centred at their posterior given the longitudinal data, which is exact for the longitudinal part, and the cumulative hazard has a closed form because the score is linear in time. The score function is analytic (the posterior mean of the complete-data score), checked against numerical differences, and the standard errors come from differences of the score. With the association fixed at zero the fit reproduces `nlme::lme` to 2e-7, and one fit to a 300-patient trial takes about 2 seconds. `cafs_test()` ranks deaths below survivors and survivors by their change in score. The package passes `R CMD check` with no errors or warnings and has 11 unit tests (22 expectations).

```r
# remotes::install_github("canzhang37/als-joint-model")
library(alsjoint)
set.seed(1)
d <- simulate_trial(n_per_arm = 150, beta2 = 0.25, alpha = -0.2, lambda = 0.0025)
fit <- fit_jm(d$long, d$surv, breaks = c(3, 6, 9))
fit
#> Joint model, log-likelihood -8859.221
#>         term estimate      se
#>  (Intercept) 38.12161 0.28308
#>         time -1.02350 0.04663
#>     time:trt  0.28910 0.06561
#>        gamma -0.07998 0.30317
#>        alpha -0.20480 0.02818
cafs_test(d$long, d$surv)$p_value
#> [1] 0.0154934
```

`time:trt` is the treatment effect on the monthly slope (12 times it is the difference at month 12), `alpha` the log hazard ratio per point of the current score and `gamma` the direct treatment effect on the hazard.

As a check on real data, `analysis/04_pbc.R` fits the same model to the Mayo Clinic trial of D-penicillamine in primary biliary cholangitis that ships with the `survival` package (312 patients, 140 deaths, 1,945 bilirubin measurements). Each unit of current log bilirubin multiplied the hazard of death by 3.4 (alpha 1.23, 95% CI 1.05 to 1.41), and neither the LMM nor the joint model found an effect of D-penicillamine on the rise of bilirubin (slope difference 0.003 and 0.005 log units per year, both intervals covering zero), in line with the trial's finding of no benefit.

To reproduce the study, install `nlme`, `statmod`, `mmrm`, `survival`, `ggplot2` and `pkgload`, then run from this folder:

```
Rscript analysis/01_calibrate.R
Rscript analysis/02_simulate.R 500 18
Rscript analysis/02_simulate.R 500 18 S5
Rscript analysis/03_summarise.R
Rscript analysis/04_pbc.R
Rscript analysis/05_figures.R
Rscript analysis/06_check_c1.R
```

The two arguments of `02_simulate.R` are the trials per scenario and the number of workers. S1 to S4 took 13 minutes on 18 workers and S5 under 2 minutes. Each trial sets its own seed, so the results do not depend on the number of workers.

Can Zhang, zhan8639@umn.edu. MIT license.
