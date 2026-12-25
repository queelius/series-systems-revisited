# Errata (draft for the author)

For: *Reliability Estimation in Series Systems: Maximum Likelihood Techniques for Right-Censored and
Masked Failure Data* (2023), [doi:10.5281/zenodo.18615871](https://doi.org/10.5281/zenodo.18615871).

This is a draft. It has not been added to the paper or its Zenodo record. Section names are those of
`index.Rmd` in the paper's repository. "Saved" numbers come from the 2023 output in `data/2023/`.
"Rerun" numbers come from the new simulation in `simulate/`. A value in brackets after a number is its
Monte Carlo standard error.

## What still holds

- **The likelihood is right.** Three separate implementations agree on it: this folder's R version, its
  C version and the CRAN package maskedcauses (`make check`). Under Conditions 1 to 3 the masking
  probabilities do drop out.
- **The coverage and estimate figures come from the saved runs, and the runs can be repeated.** The paper's
  figure files are the saved runs with the rows and settings listed in items 9 and 10 left out. A rerun of
  the 2023 recipe agrees with them: 29 of 34 mean coverages are within two standard errors. The largest gap
  is at p = 0.7, where the rerun is lower by 0.03, and its cause was not found
  (`results/rerun_against_2023.csv`).
- **Intervals for the scales are close to 95%** when masking is light to moderate: 0.943 to 0.952 at
  p = 0.1 to 0.4, and 0.944 to 0.949 at n = 100 to 500.
- **The trends are right.** More masking and more censoring make estimates less precise and lower the
  coverage. More data helps. The longer-lived components are harder to estimate.
- **The bias has the stated direction** and shrinks with sample size.
- **The convergence sentence for sample size is right.** The logged rate at n = 100 is 0.986.

---

## Wrong claims

### 1. The convergence panel does not show the simulation's convergence rates

- **Where:** the convergence panel in each of the three scenarios, and the text under "Convergence Rate"
  for masking and censoring.
- **It says:** convergence "remains above 95% for masking probabilities up to p = 0.4" and is "around
  95% or greater for right-censoring quantiles q >= 0.7".
- **What is right:** the logged rate is 0.939 at p = 0.4 and 0.924 at q = 0.7125. The panel was drawn
  from 13 values typed into the plotting script, with a small random amount added to each value below 1.
  Ten of the 13 differ from the logged rates. All ten are higher, by 0.002 to 0.031. The same rounded
  values are in text files beside the logs, marked "~". Nothing in the repository shows why the rough
  values were plotted, or whether they were written down before the logs were complete.
- **Evidence:** `original/convergence/figs.py`, `data/2023/convergence-*.md`,
  `results/2023_convergence.csv`, `figures/convergence.png`. The rerun matches the logged rates
  (`results/rerun_convergence.csv`).
- **Does a conclusion change?** Two sentences do. The trend stands, and no other result uses the panel.

### 2. The intervals are not "correctly specified" for the shapes

- **Where:** abstract ("The bootstrap yields correctly specified confidence intervals even for small
  sample sizes"), the coverage paragraphs of all three scenarios, conclusion.
- **What is right:** mean coverage of the shapes is 0.847 to 0.941. It is below 0.95 by more than Monte
  Carlo error in every reported setting. Of the 65 plotted shape points, 57 exclude 0.95, and so do 14
  of the 65 scale points. The paper says openly that it accepts anything above 90%, and that the shapes fall
  below that for p > 0.4. But 90% is a lower bar, not correct specification, and 25 of the 130 points are
  below it. The abstract and conclusion carry no such limit.
- There are **two separate problems**:
  - *Heavy masking.* The refits of the bootstrap start at the estimate. When the likelihood is flat
    they do not move, and the interval collapses. At p = 0.7, 5.6% of the shape intervals and 5.9% of
    the scale intervals are narrower than a tenth of the estimate, and none of them contains the
    truth. They make up 37% of the shape misses and 58% of the scale misses.
  - *Light masking.* At p = 0.1 no interval collapses, yet the shapes still cover only 0.918 (0.005).
- **Evidence:** `results/2023_coverage.csv`, `results/2023_intervals.csv`,
  `figures/collapsed-interval.png`. In the rerun at p = 0.7, with failed intervals counted as misses, the
  2023 recipe covers 0.773 for shapes and 0.823 for scales. Giving every fit a second start raises this to
  0.908 and 0.935. Profile-likelihood intervals cover 0.981 and 0.962, but 62% of them have no upper limit, and
  such an interval for a shape is nearly always the whole range from 0 to infinity
  (`results/rerun_coverage.csv`, `figures/three-intervals.png`). At p = 0.1 the second start changes
  nothing (0.912 for shapes), and the profile intervals cover 0.952.
- **Does a conclusion change?** Yes. The claim should be limited to the scales under light to moderate
  masking. Comparing likelihood-ratio and bootstrap intervals for censored Weibull data is not new: see
  Jeng and Meeker (2000), *Technometrics* 42(2), 135-148. They study a single Weibull distribution and the
  parametric bootstrap, and find that likelihood-ratio intervals do well down to 20 or 30 expected failures
  and that a bootstrap calibration of them does well with fewer. So the result here is about this bootstrap
  recipe, not about the bootstrap in general.

### 3. Scale coverage at p = 0.7 is not "over 90%"

- **Where:** masking scenario, "Coverage Probability", and the claim that the scales are fine "up to
  p = 0.7".
- **What is right:** the mean over the five scales is 0.899 (0.007) and the lowest is 0.867 (0.016).
  With failed intervals counted as misses (item 10) the mean is 0.821.
- **Evidence:** `results/2023_coverage.csv`.
- **Does a conclusion change?** Slightly. "Up to p = 0.55" is supported (0.921).

### 4. The bias of the scales is not "quite small", and its cause is misplaced

- **Where:** censoring scenario, "Bias of MLEs"; sample-size scenario ("at around a sample size of 250,
  the estimator is essentially unbiased"); the statements that censoring introduces the bias.
- **What is right:** at q = 0.6 the mean scale estimates are 36% to 84% above the truth. At n = 250 they
  are 5% to 10% above it, and the shapes 2% to 4%. The means are pulled up by a few very large
  estimates; the medians at q = 0.6 are 8% to 11% *below* the truth. Censoring is not the source of the
  bias, though it makes it larger. With no masking and no censoring at all, the shapes are still about
  4% high at n = 90 and 1% at n = 360. This is the ordinary small-sample bias of the Weibull fit. At the
  true values, censored and failed systems pull the estimates equally hard in opposite directions.
- **Evidence:** `results/2023_estimates.csv`, `results/claims.csv`.
- **Does a conclusion change?** The wording does. "The bias shrinks as n grows" stands.

### 5. Hitting the iteration cap is not a sign that parameters cannot be identified

- **Where:** "Identifiability and Convergence Issues", "Performance Metrics" (a rate below 95% is taken as
  evidence that the estimator is not reliable), and each "Convergence Rate" paragraph.
- **It says:** failure to converge within the cap "is interpreted as evidence" of identifiability
  problems or flat regions.
- **What is right:** given 5,000 iterations, all 34,000 fits in the rerun converge. The cap measures
  slowness. The real problem is different. The paper mentions flat likelihood regions in general terms, but
  not this: for many data sets a component has **no finite estimate**, because leaving it out fits as well
  (log-likelihood lower by less than 0.01). That happens in 44% (1.1) of data sets at p = 0.7, 21% (0.9) at
  p = 0.55, 7% (0.6) at p = 0.4, 10% (0.7) at n = 50 and 4% (0.5) at q = 0.6. It is *more* common among fits
  that converged (47% at p = 0.7) than among fits that hit the cap (25%). Without any censoring the
  likelihood can even be infinite. That is rare in the paper's setting (0.24% of data sets at n = 90, p =
  0.215) but usual at p = 0.7.
- **Evidence:** `results/rerun_no_finite_estimate.csv`, `results/rerun_convergence.csv`,
  `results/claims.csv`.
- **Does a conclusion change?** Yes. "Accurate and robust performance" does not hold under heavy
  masking, and a convergence rate cannot be used as the warning sign.

### 6. Widths and asymmetry of the intervals

- **Where:** masking scenario ("the lower bound being more spread out than the upper-bound"); "neither
  too wide nor too narrow" in all three scenarios.
- **What is right:** the direction is the other way round. In every masking setting the median upper
  limit lies 1.6 to 15 times as far from the truth as the median lower limit. (The sample-size section
  has it right.) The plotted medians also hide very wide intervals: at q = 0.6, 33% of the upper limits
  for a scale are more than ten times the truth, and 87% of data sets have at least one such interval.
  At n = 100 the interval for a shape contains 1 in 82% of cases, so the data seldom settle whether a
  component wears out.
- **Evidence:** `results/2023_intervals.csv`.
- **Does a conclusion change?** One sentence reverses. The claim about widths should go.

### 7. The circuit-board example cannot be estimated

- **Where:** "Real-World Relevance".
- **It says:** a tool that reports either {1, 2} or {3} meets Conditions 1 to 3, which shows that the
  results apply.
- **What is right:** the conditions do hold, but components 1 and 2 always appear together, so nothing in
  the data separates them. Swapping their parameters leaves the likelihood unchanged. The conditions make
  the likelihood valid. They do not make the parameters identifiable.
- **Evidence:** `results/claims.csv` (first two rows).
- **Does a conclusion change?** No simulation result does. The example needs a tool that sometimes tells
  1 and 2 apart, or a sentence on what cannot be learned.

### 8. Three statements about Weibull systems

- **For a shape k > 1 "the lifetime distribution [...] is fat-tailed"** (Weibull section). It should be
  k < 1, as the paper's own footnote says.
- **A well-designed system "implies the shape parameters are homogenous"** (homogeneous shapes section).
  It does not. Components with shapes 1.2, 1.5 and 2.0 can be balanced so that the largest mean life and
  the largest chance of being the cause are each 1.18 times the smallest. The paper's own system has
  ratios of 1.15 and 1.39. Equal shapes are an extra assumption.
- **Masking is "the dominant source of uncertainty"** because 17.5% censoring is less than the masking
  probability (masking scenario). At p = 0.1 it is not less, and the two percentages cannot be compared
  that way.
- **Evidence:** `results/claims.csv` for the second.
- **Does a conclusion change?** No.

---

## Undisclosed choices

### 9. Settings that were run but not reported

- **Where:** the three scenarios. The paper states its ranges correctly but does not say that more was
  run.
- **What was run in these three studies:**

  | Setting | Coverage, shapes | Coverage, scales | Failed intervals |
  |---|---:|---:|---:|
  | p = 0.85 | 0.728 | 0.775 | 97 of 490 |
  | q = 0.25 | 0.780 | 0.824 | 197 of 790 |
  | q = 0.5 | 0.889 | 0.929 | 27 of 780 |
  | p = 0 | 0.911 | 0.932 | 0 of 205 |
  | n = 200 | 0.929 | 0.941 | 1 of 312 |
  | n = 750 | none | none | 144 of 144 |
  | n = 1000 | too few | too few | 829 of 859 |

- **Two more studies** were run and are not in the paper's results. At n = 100, p = 0.215 and q = 0.825 they
  vary the shape of component 3 from 0.1 to 1.9 (6,765 data sets) and its scale from 250 to 1,750 (2,824 data
  sets). "Future Work" mentions "some preliminary investigation" and says that the estimator "was quite
  sensitive to deviations in system design". The coverage in these files does not show that. Leaving out
  failed intervals, it is 0.868 to 0.924 for the shapes and 0.929 to 0.950 for the scales, against 0.918 and
  0.949 in the paper's own system at n = 100. The data are not copied here.
- **Evidence:** `data/2023/`, `results/2023_coverage.csv`, `figures/coverage-masking.png`. The two further
  studies are in the paper's repository at commit `1f0a419`, in `results/5_system_shape3` and
  `results/5_system_scale3`.
- **Does a conclusion change?** Nothing inside the reported ranges does. The general claims ("robust",
  "good overall performance") look weaker, because the omitted settings at the hard end are the worst. For
  coverage, the remark about system design is not supported. The estimates in the two further studies were
  not checked.

### 10. Data sets that were left out

- **Where:** simulation sections and the figures.
- **What was done:** the paper says that fits which hit the cap were discarded. It does not say that a new
  data set was drawn in their place, or that data sets whose interval calculation failed were dropped from
  the figures: 44 of 510 at p = 0.7, 27 of 520 at p = 0.55, 13 of 384 at n = 50. A single bootstrap refit
  with an error was enough to make the calculation fail.
- **Effect:** counting failed intervals as misses, coverage at p = 0.7 is 0.774 for shapes and 0.821 for
  scales, against 0.847 and 0.899 as plotted. At p <= 0.4 the difference is at most 0.02.
- **Evidence:** `original/masking-sweep.R`, `results/2023_coverage.csv`.
- **Does a conclusion change?** It strengthens items 2 and 3.

### 11. Iteration cap, resamples and replicates

- **Where:** "Identifiability and Convergence Issues" (cap of 125) and "Overview of Simulations"
  (R >= 300).
- **What was done:** the cap was 125 for the masking study and 100 for the censoring and sample-size
  studies. With 125 the rate at q = 0.7125 would have been about 0.956 and the sentence in item 1 would
  hold. The number of bootstrap resamples appears only in an example call in the appendix (B = 1000). It was
  1,000 for masking and censoring, but 500 for 97% of the sample-size rows. The number of data sets behind a
  point runs from 314 to 2,139, and no Monte Carlo error is shown.
- **A side effect:** BCa needs more resamples than systems. With 500 resamples the 2023 version of the
  boot package failed at n = 750 and n = 1000, and at n = 500 the correction for skewness was close to
  zero. Newer versions of boot hide the failure (see `VERSIONS.md`).
- **Evidence:** `original/censoring-sweep-*.R`, `original/samplesize-sweep.R`,
  `results/rerun_convergence.csv`, the `B` column in `data/2023/`.
- **Does a conclusion change?** No.

### 12. Extreme estimates were removed before the means were plotted

- **Where:** the estimate panels (red dashed lines).
- **What was done:** estimates more than 100 interquartile ranges outside the quartiles were dropped before
  taking the mean. Seven values are affected in the panels shown (components 1 and 3), 15 over all five
  components. At p = 0.25 one estimate of 7,461,060 moves the mean of scale 1 from 1,230 to 15,439.
- **What is right:** dropping them is reasonable, but the text should say so, or show medians.
- **Evidence:** `original/plot_utils.py`, `results/2023_estimates.csv`.
- **Does a conclusion change?** No.

### 13. Earlier work that should be credited

- **Where:** introduction and likelihood sections.
- **What is right:** the main likelihood is not new. Miyakawa (1984) treated estimation from incomplete
  cause-of-failure data. Usher and Hodgson (1988) gave the masked-data likelihood. Guess, Usher and Hodgson
  (1991) state what the paper calls Conditions 2 and 3; the paper cites this work only for the remark that
  masking is common in industry. Lin, Usher and Guess (1993) treat exact estimation for masked data. Usher
  (1996) has the Weibull case with censoring and confidence intervals, and already says that a component
  needs at least two failures with a known cause. Guo, Niu and Szidarovszky (2013) give the same likelihood,
  masked causes and suspended systems included, for components of any distribution. The first three
  components of the paper's base system come from there, but the paper cites it only for the data and the
  fitted values. The 1988, 1993 and 1996 papers are in the paper's bibliography file but are never cited.
- **Evidence:** the bibliography file and the citations in `index.Rmd`. Usher's 1996 example is
  reproduced by `make check`.
- **Does a conclusion change?** The list of contributions does. What remains is the simulation study of the
  estimator and the BCa intervals under masking and censoring together, and the software.

---

## Wording and typos

### 14. Code listings in the appendix

- **Quantile function.** The printed `qwei_series` lacks parentheses around the numerator of the Newton
  step, and `tol` is never defined. As printed, the first step from t = 1 goes to -924.87 and the second
  gives `NaN`.
- **Solver.** As printed it stops with an error: it passes the shapes and the scales as two arguments to a
  log-likelihood and a score that take one, `theta`. Both of those also use a variable `lifetime` that is
  never defined. The printed call to `optim` leaves out `parscale`, which the simulations did use. Without
  it, 86% to 100% of fits still report convergence, but 83% to 99.7% of those stop more than 0.1 short of
  the best log-likelihood.
- **Plotting.** The listing keeps an unused argument `k = 100` but omits the trimming of item 12.
- **Scripts.** The simulation scripts now in the repository are later rewrites with other rules. The ones
  that made the data were deleted on 2023-09-30 and are restored here in `original/`. None of them sets a
  seed.
- **Does a conclusion change?** No. The simulations used correct code.

### 15. Smaller points of wording

- "Shape parameters are more difficult to estimate than the scale parameters": what the study shows is that
  the shape *intervals* under-cover more. On a relative scale the shapes vary less than the scales.
- "Robust" and "diverse real-world scenarios" (conclusion), "rigorous validation" (abstract): one base
  system was studied, one factor at a time, with the masking conditions always true. As one test of what
  was not studied: when masking depends on which component failed, the median scale estimates are off by
  -26% to +43% at n = 500, with the shapes nearly unchanged (`results/claims.csv`).
- BCa section: the bias correction uses the share of resampled values below the estimate, not "the
  difference between the mean of the bootstrap distribution and the observed statistic".
- The likelihood section should state that the censoring time is fixed, or independent of the lifetimes.
  Only the simulation section says that it is fixed.
- "Component Cause of Failure": the proof treats three components with the first as the cause and ends
  with "Generalizing this result completes the proof". Write out the general step. That the cause is
  unique needs continuous lifetimes, not only a series structure.
- "m being he number" should read "the number". The conditional density of Y given X has the subscript
  X|Y in its formula; it should be Y|X.
- **Does a conclusion change?** No.
