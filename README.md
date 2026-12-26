# Series systems revisited

A second look at a 2023 simulation study. The study asks how well maximum likelihood recovers the
lifetimes of the parts of a machine when the machine stops as soon as one part fails, some machines are
still running when the study ends, and the record often lists several suspects in place of the part that
failed.

- The paper: A. Towell, *Reliability Estimation in Series Systems: Maximum Likelihood Techniques for
  Right-Censored and Masked Failure Data* (2023).
  [doi:10.5281/zenodo.18615871](https://doi.org/10.5281/zenodo.18615871),
  [source](https://github.com/queelius/reliability-estimation-in-series-systems)
- What was wrong or left out: [ERRATA.md](ERRATA.md)
- The story behind it: [The Data Set No Upper Limit](https://metafunctor.com/post/2026-12-26-the-data-set-no-upper-limit/)

This folder holds the saved 2023 results, the scripts that made them, short scripts that recompute the
paper's numbers from them, and a new seeded simulation that repeats the study and adds two other kinds of
interval.

## Run it

| Command | What it does | Needs | Time |
|---|---|---|---|
| `make` | every table and figure, from the saved 2023 data and the saved rerun | base R | about 10 seconds |
| `make check` | seeded checks of the simulation code | R, a C compiler | about 10 seconds |
| `make full` | the whole rerun, then `make` | R, a C compiler | 2.5 hours on 3 cores of a busy laptop |

`make check` also uses the CRAN packages boot and maskedcauses if they are installed. `CORES=8 make full`
uses eight processes. Raw output goes to `work/`, and a run that is stopped picks up at the setting where
it left off. Versions are in [VERSIONS.md](VERSIONS.md).

To try a small part of the rerun first, use `make code`, then `Rscript simulate/study.R intervals 1 5 6`: data
sets 1 to 5 of setting 6 (p = 0.7) in `simulate/settings.csv`. A later `make full` computes them again.

## What is here

| Folder | Contents |
|---|---|
| `data/` | the saved 2023 results for the paper's three studies, unreported settings included, and a [data dictionary](data/README.md) |
| `original/` | the 2023 scripts, unmodified, with [notes](original/README.md) on what each one did |
| `analysis/` | `saved.R` recomputes the 2023 numbers, `rerun.R` summarises the rerun, `figures.R` draws the figures |
| `simulate/` | the new simulation: `model.R` (read this first), `study.R`, `check.R`, and small scripts for the example and the errata |
| `results/` | tables written by the scripts above, and the saved rerun (`rerun_*.xz`) |
| `figures/` | four figures as SVG and PNG |

## The setup

Five components with Weibull lifetimes. Unless a setting is being varied, there are n = 90 machines, the
study ends when 82.5% of them are expected to have failed (q = 0.825), and each part that did not fail is
also listed as a suspect with probability p = 0.215. The likelihood of the data is a product over
machines: every machine contributes the chance that all five parts lasted as long as they did, and every
failed machine also contributes the summed hazard of its suspects.

## What reproduced

- **The paper's coverage and estimate figures.** The figure files are the saved runs minus the rows and
  settings listed in the [data dictionary](data/README.md), row for row.
- **The simulation, except at p = 0.7.** The 2023 recipe was rerun with new code and seeds on 17 settings.
  Of 34 mean coverages, 29 are within two standard errors of the saved ones, where chance alone would give
  about 32. Two of the five others are at p = 0.7 (see below). The share of failed intervals is similar: 21%
  against 20% at p = 0.85, 12% against 9% at p = 0.7.
- **The logged convergence rates.** With the caps the scripts used (125 for masking, 100 for censoring and
  sample size), the rerun is within 0.021 of the log in all 13 settings.
- **The likelihood**, against a separate implementation in the CRAN package maskedcauses, and a published
  two-component example (Usher 1996).

## What did not

- **The published convergence panel.** It was not drawn from the simulation's log. The plotting script holds 13
  rough values, the same ones as in three text files where they are marked "~", and adds a small random amount
  to those below 1. Ten are higher than the logged rates, by up to 0.031, and none is lower. Nothing in the
  paper's repository shows why the rough values were plotted, or whether they came before the logs.
- **Coverage at p = 0.7.** The rerun is lower than the saved runs by 0.029 for shapes and 0.032 for scales,
  about three standard errors. The settings on either side, p = 0.55 and p = 0.85, agree. The cause was not
  found, and chance is not ruled out: the two halves of the rerun gave 0.804 and 0.832 for shapes, against
  0.847 saved.
  The new code is an unlikely cause. In a check that is not part of this repository, the rebuilt 2023
  packages and the new code were given the same 23 data sets and resamples at p = 0.7 (B = 200). Some limits
  differed, by up to 26%, but all 230 intervals agreed on whether they contain the truth.
- **The claim that the bootstrap intervals are "correctly specified".** See the errata.

## What the rerun adds

Mean coverage of 95% intervals, shapes / scales, with failed intervals counted as misses. Standard errors are
at most 0.009 for reported settings and 0.015 for the others.

| Setting | BCa as in 2023 | BCa, second start | Profile likelihood | No finite estimate for some component |
|---|---|---|---|---|
| p = 0.1 | 0.910 / 0.940 | 0.912 / 0.946 | 0.952 / 0.946 | 0 of 2,000 |
| p = 0.4 | 0.873 / 0.923 | 0.909 / 0.946 | 0.962 / 0.958 | 7.4% (0.6) |
| p = 0.55 | 0.841 / 0.895 | 0.914 / 0.943 | 0.967 / 0.965 | 20.8% (0.9) |
| p = 0.7 | 0.773 / 0.823 | 0.908 / 0.935 | 0.981 / 0.962 | 44.0% (1.1) |
| p = 0.85, not reported in 2023 | 0.653 / 0.691 | 0.891 / 0.924 | 0.994 / 0.973 | 75.8% (1.0) |
| q = 0.6 | 0.876 / 0.908 | 0.892 / 0.925 | 0.944 / 0.945 | 4.4% (0.5) |
| n = 50 | 0.847 / 0.900 | 0.889 / 0.936 | 0.946 / 0.947 | 10.0% (0.7) |

Every setting is in `results/rerun_coverage.csv` and `results/rerun_no_finite_estimate.csv`.

- **Under heavy masking many bootstrap refits never left the estimate.** Giving every fit a second start
  repairs most of the lost coverage. The likelihood intervals cover about 95% or more, but many have no
  upper limit: 62% at p = 0.7, 33% at p = 0.55. For a shape, such an interval is nearly always the whole
  range from 0 to infinity. It covers the truth because it says nothing.
- **Under light masking there is a second, smaller problem.** The shapes cover about 0.91 even at p = 0 to 0.25,
  where hardly any interval collapses, and a second start does not help. Profile likelihood does.
- **A convergence rate does not show the problem.** At p = 0.7, 47% of the fits that converged had a component
  with no finite estimate, against 25% of those that hit the cap.

## Definitions used here

- **No finite estimate for a component.** Refitting without the component lowers the maximised
  log-likelihood by less than 0.01, with at least 12 starts for each fit. Leaving a component out is the
  same as letting its scale go to infinity, so this means that the data do not rule out a part that never
  fails.
- **BCa as in 2023.** The bootstrap interval as computed then: 125 iterations at most, refits started at
  the estimate.
- **BCa, second start.** Every fit, of the data and of each resample, also starts from a point computed
  from the data (`start_from_data` in `simulate/model.R`), runs to convergence on log parameters, and
  keeps the better of the two results.
- **Profile likelihood.** All values that a 95% likelihood-ratio test does not reject. If a component can
  be left out at a loss below 1.92, its scale has no upper limit and its shape has no limits. That is
  decided by the refit without the component, not by following a curve, because curve following sometimes
  stopped too early. Every other limit is challenged with fits from fresh starts beyond it.
- **Failed intervals count as misses**, unless a table says otherwise.
- **Coverage** in the text is the mean over the five components. Its standard error is computed from one
  average per data set, since the five intervals from one data set are not independent.

## Limits

- One system, the paper's own, with one factor varied at a time. The masking conditions always hold.
- The BCa code here is a fast copy of what the boot package computes, checked against it. The 2023
  environment itself is rebuilt by `original/rebuild-2023.sh`, which runs one data set.
- The saved rerun was made step by step, not with one `make full`. As a check, the first 25 data sets of every
  setting were fitted again in a fresh clone, with 30 checks of the number of starts and 30 data sets of the
  interval study. All agree with the saved values to every digit saved. A `make full` with small counts also
  ran from start to end.
- The interval study used 500 data sets per setting, and 1,000 for p = 0.4, 0.55, 0.7, q = 0.6 and n = 50. The
  other counts used 2,000.
- "BCa as in 2023" is slightly kinder than 2023 was. A refit that met an error is set aside here. In 2023 it
  cost the whole interval.
- With 40 starts in place of 12, at most 1.2% of data sets change class for "no finite estimate" in the
  five settings tried
  (`results/rerun_more_starts.csv`).
- In 67 of 110,000 cases the profile interval and a direct likelihood-ratio test at the true value disagree.
- The likelihood is not new. See item 13 of the errata, in particular Usher (1996), whose example
  `make check` reproduces.

## License

[CC BY 4.0](LICENSE.md), the same as the paper.
