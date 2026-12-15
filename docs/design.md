# Design: joint models for ALS functional decline when patients die

## Question

ALS trials usually compare the decline of the ALS Functional Rating Scale-Revised
(ALSFRS-R, 0 to 48 points) between arms. Patients who decline fastest are also the
ones most likely to die or need permanent ventilation, so their measurements stop
early. A mixed model or an MMRM treats the missing values as missing at random
given the observed data. When dropout depends on each patient's own unobserved rate
of decline, both can misstate the treatment effect.

A joint model fits the longitudinal outcome and the time to death together, with
the hazard depending on the patient's current true ALSFRS-R value. This project
asks, by simulation:

1. How large is the bias of the mixed model and the MMRM when death depends on
   the current ALSFRS-R value, and does a joint model remove it?
2. Do the methods keep the type I error near 5% when the drug has no effect?
3. How does the combined assessment of function and survival (CAFS), a rank test
   used in ALS trials, compare in power?

A public randomized trial with serial measurements and deaths (the Mayo PBC trial
of D-penicillamine, `survival::pbcseq`) is used as a worked example of the same
code on real data.

## Estimand

Treatment difference in mean ALSFRS-R at month 12 in the hypothetical scenario
where no patient dies before month 12 (ICH E9(R1) hypothetical strategy for the
intercurrent event of death). In the simulation model this equals 12 times the
treatment effect on the slope.

## Data-generating model

For patient i in arm `trt` (0 = placebo, 1 = drug), months t = 0, 1, ..., 12:

- true trajectory m_i(t) = (beta0 + b0i) + (beta1 + beta2 * trt + b1i) * t
- observed y_ij = m_i(t_ij) + e_ij, e_ij ~ N(0, sigma^2)
- (b0i, b1i) ~ N(0, D), sd(b0) = 5, sd(b1) = 0.5, correlation 0
- beta0 = 38, beta1 = -1.0 points per month, sigma = 2
- hazard of death or permanent ventilation:
  h_i(t) = lambda * exp(gamma * trt + alpha * (m_i(t) - 38))
- independent dropout with hazard 0.005 per month; follow-up ends at month 12
- visits after the event or dropout are not observed
- 150 patients per arm

| Scenario | alpha (per point) | gamma | beta2 | Purpose |
|---|---|---|---|---|
| S1 | 0 | 0 | 0.25 | dropout unrelated to decline |
| S2 | -0.10 | 0 | 0.25 | moderate link |
| S3 | -0.20 | 0 | 0.25 | strong link |
| S4 | -0.20 | 0 | 0 | null drug effect |

beta2 = 0.25 slows decline by 25%, a 3-point difference at month 12. In each
scenario lambda is solved so that 20% of placebo patients would have the event
by month 12 without dropout. The probability is computed exactly (quadrature
over the random effects and the closed-form cumulative hazard), so no method is
fitted during calibration.

500 replicates per scenario; replicate r of scenario k uses seed
20261215 + 1000 k + r.

## Methods compared

- **MMRM**: change from baseline at months 1 to 12, fixed effects visit, visit by
  treatment and baseline score, unstructured covariance (heterogeneous Toeplitz if
  it fails to converge), `mmrm` package, treatment difference at month 12.
- **LMM**: linear mixed model with random intercept and slope, fixed effects time
  and treatment by time (no treatment main effect, randomized), REML, `nlme`.
  Estimate 12 * beta2.
- **JM**: shared random effects joint model written for this project. Longitudinal
  part as the LMM; hazard with piecewise constant baseline (breaks at months 3, 6,
  9), treatment and the current true value m_i(t). Fitted by maximum likelihood.
  The random effects are integrated out with Gauss-Hermite quadrature centered at
  their posterior given the longitudinal data, which is exact for the longitudinal
  part. The cumulative hazard has a closed form because m_i(t) is linear in t.
  Wald intervals from the numerical Hessian.
- **CAFS**: patients with the event rank below all others, earlier events
  lower; patients without the event (completers and the few who dropped out)
  are ranked by the change in ALSFRS-R from baseline to their last visit.
  Wilcoxon rank-sum test between arms. A test only, no estimate.

MMRM, LMM and JM intervals and tests are Wald with normal quantiles. A
replicate in which a method fails to converge is dropped for that method only,
and the failures are counted in the readout.

The PBC example uses years as the time scale, death as the event (transplant
censored), log bilirubin as the longitudinal outcome, visits up to the end of
follow-up, and baseline hazard breaks at the quartiles of the death times.

## Pre-registered checks

Criteria are written before any simulation is run. Bias is reported as error
divided by the empirical SD of the estimate.

- **C1 (implementation)**: with alpha fixed at 0 the joint model's longitudinal
  estimates equal `nlme::lme` maximum likelihood estimates (largest absolute
  difference below 1e-3), and the log-likelihood with 9 and 15 quadrature nodes
  per dimension differs by less than 1e-3.
- **P1 (S1)**: MMRM, LMM and JM all have |bias| / SD < 0.1 and 95% interval
  coverage between 93% and 97%.
- **P2 (S2, S3)**: JM has |bias| / SD < 0.1 and coverage between 93% and 97%.
- **P3 (S3)**: LMM and MMRM attenuate the effect by at least 10% (mean estimate
  at most 2.7 points against the true 3.0).
- **P4 (S4)**: type I error of MMRM, LMM, JM and CAFS between 3.1% and 6.9%.
- **P5 (S3)**: CAFS has higher power than MMRM.
- **P6 (PBC data)**: the joint model's association between current log bilirubin
  and the hazard of death is positive with a 95% interval above 0, and the
  treatment effect on the log bilirubin slope has a 95% interval that contains 0
  in both LMM and JM (the trial found no benefit of D-penicillamine).

Any change after results are seen is added below as a dated amendment, and
analyses not listed here are labelled post hoc in the readout.

## Amendments

**Amendment 1 (post hoc, added after the S1 to S4 results were seen).** In
S1 to S4 the LMM and MMRM were not attenuated (P3 failed): with monthly visits
and a residual SD of 2, each patient's early measurements pin down the slope,
so dropout that depends on the true score is close to missing at random. One
exploratory scenario asks whether the joint model matters when the data say
less about each patient:

| Scenario | alpha | beta2 | Visits | sigma | Placebo events by month 12 |
|---|---|---|---|---|---|
| S5 | -0.20 | 0.25 | months 0, 3, 6, 9, 12 | 4 | 35% |

Everything else as in S3. 500 replicates, seeds 20261215 + 1000 k + r with
k = 5. No pass or fail criterion; S5 is reported as post hoc and does not
change the verdicts of P1 to P6.
