# The 2023 scripts

These files are unmodified copies from the
[paper's repository](https://github.com/queelius/reliability-estimation-in-series-systems). The scripts
that made the saved data were deleted in commit `128e3cb` (2023-09-30). The copies here come from its
parent, `1f0a419`. They are a record, not something to run as they stand: they need the 2023 package
versions, set no seeds, and use every core of the machine.

`rebuild-2023.sh` is new. It rebuilds the 2023 environment and runs one data set. On 2026-12-23 it ran in about
9 minutes on Ubuntu 24.04 with R 4.3.3 and gave the expected fit (shape 2.495696, log-likelihood -611.7549). In
that run git was pointed at local clones of the same commits instead of GitHub.

| File here | Where it was | What it did |
|---|---|---|
| `masking-sweep.R` | `1f0a419:results/5_system_prob_mask/basement/data-boot-tau-fixed-bca-p-vs-ci-n90-large-b.R` | Made the masking runs, p = 0.85 included. Four identical copies existed, one per machine. |
| `censoring-sweep-{kit,peng,prox}.R` | `1f0a419:results/5_system_tau/<machine>/data-boot-bca-tau-vs-ci-n90-large-b.R` | Made the censoring runs, with a cap of 100 iterations. No script was found for the `base` file. |
| `samplesize-sweep.R`, `.md` | `1f0a419:results/5_system_samp_size/data-boot-bca-n.R`, `.md` | Made the sample-size runs, with a cap of 100 iterations. This is the last saved state, edited after the runs that are in `data/`: it lists other sample sizes, writes to another file, computes "basic" intervals in place of BCa, and redraws a data set whose interval failed. |
| `sim-p.R`, `sim-scenario.R` | `results/5_system_prob_mask/sim-p.R`, `results/sim-scenario.R` | Made the p = 0 run. `sim-scenario.R` is a later rewrite with different rules: it keeps fits that hit the cap and skips data sets with an error. |
| `plot_utils.py` | `results/plot_utils.py` | Drew the estimate and coverage panels. Before taking a mean it dropped values more than 100 interquartile ranges outside the quartiles. |
| `convergence/gen-convergence-rate.R` | `results/conv-rate/gen-convergence-rate.R` | Fitted 1,000 data sets per setting and logged the share that converged. The saved copy shows only its last edit (n = 100, cap 125). The logged rates of the censoring and sample-size studies match a cap of 100 in the rerun, not 125. |
| `convergence/figs.py` | `results/conv-rate/figure/figs.py` | **Drew the published convergence panel from 13 values typed into the script, not from the logs, after adding a random amount between -0.003 and 0.005 to each value below 1.** |
| `convergence/conv-rate-{1,2,3}.txt` | `results/conv-rate/figure/conv-rate-{1,2,3}.txt` | Text versions of the logs in which the same rounded values appear, marked "~". |

## What the sweeps did, step by step

1. Simulate a data set and fit it, starting at the true parameter values.
2. If the fit hit the iteration cap, throw the data set away and draw another.
3. Refit B resamples, each started at the estimate from step 1.
4. If the bootstrap raised an error, throw the data set away and draw another. This rarely took effect.
   The refits ran in parallel, where the boot package passes an error on as text, so one failed refit made
   step 5 fail instead.
5. Compute BCa intervals. If the calculation failed for any parameter, save the row with `NA` limits.

This is what the masking and censoring scripts do. The sample-size data have the same `NA` rows, so the version
that made them must have done the same.

The paper describes step 2. Steps 3 to 5, and what was done with the rows that failed, matter for reading
the results. See `ERRATA.md`.
