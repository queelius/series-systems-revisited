# Data dictionary

## 2023/: the saved simulation results

These are byte-for-byte copies of the 2023 output files, gzipped. `SHA256SUMS` lists the checksum of
each file before compression. Nothing was edited. `zcat masking-kit.csv.gz | sha256sum` should give
the listed value.

Paths are in the [paper's repository](https://github.com/queelius/reliability-estimation-in-series-systems).
The sample-size files were later removed from it and come from commit `1f0a419`.

| File | Path in the paper's repository | Rows | Settings |
|---|---|---:|---|
| `masking-{base,kit,peng,prox}` | `results/5_system_prob_mask/data-p-*.csv` | 3,110 | n = 90, q = 0.825, p = 0.1, 0.25, 0.4, 0.55, 0.7, **0.85** |
| `no-masking` | `results/5_system_prob_mask/data-p-small.csv` | 205 | n = 90, q = 0.825, **p = 0** |
| `censoring-{base,kit,peng,prox}` | `results/5_system_tau/data-tau-*.csv` | 5,352 | n = 90, p = 0.215, q = **0.25**, **0.5**, 0.6, 0.7125, 0.9, 1 |
| `samplesize-{basement,kit,peng,prox}` | `results/5_system_samp_size/*/data-boot-bca-n.csv` | 4,838 | p = 0.215, q = 0.825, n = 50, 100, **200**, 250, 500, **750**, **1000** |
| `convergence-{1,2,3}.md` | `results/conv-rate/figure/conv-rate-{1,2,3}.md` | 13 | logged convergence rates, 1,000 fits each |
| `convergence-published.csv` | read from the published figure | 13 | the 13 points as drawn in the paper |

Settings in bold were run but are not in the paper's figures. The last part of a file name is the
machine that ran it.

Not copied: two further studies, which vary the shape or the scale of component 3 (see item 9 of
`ERRATA.md`), two small files of sample-size trials with n up to 5000, and older trial runs. All of them are
in the paper's repository at commit `1f0a419`.

The figure files behind the paper are these files with two things removed: the rows with a failed
interval, and the settings in bold. That was checked row by row against the paper's `data-p.csv`
(2,532 rows), `data-tau.csv` (3,731) and `data-n.csv` (3,510).

`convergence-published.csv` was read off the vector PDFs of the published panel, using the axis and
the drawn 95% line as the scale.

### Columns

One row is one simulated data set.

| Column | Meaning |
|---|---|
| `n` | number of systems |
| `p` | masking probability: the chance that each component that did not fail is also a suspect |
| `q` | censoring quantile: the share of systems expected to fail before the study ends |
| `tau` | end of the study, the q-quantile of the system lifetime (`Inf` when q = 1) |
| `B` | number of bootstrap resamples |
| `shapes.j`, `scales.j` | **estimates** for component j |
| `shapes.lower.j`, `shapes.upper.j`, `scales.lower.j`, `scales.upper.j` | 95% BCa limits; `NA` in a whole row when the interval calculation failed for any parameter |
| `logliks` | log-likelihood at the estimate |

`no-masking` was made by a later script and names its columns differently: `shape.j` and `scale.j`
are the **true** values, `shape.mle.j` and `scale.mle.j` are the estimates, and `convergence` is the
optimiser's code. That script also kept fits that hit the iteration cap and skipped data sets with an
error, where the others drew a new data set.

The true values in every run are shapes 1.2576, 1.1635, 1.1308, 1.1802, 1.2034 and scales 994.3661,
908.9458, 840.1141, 940.1342, 923.1631.

## usher1996.csv: a published example

Thirty failures of a two-component system. `cause` is the failed component, blank when it was masked
(14 of 30). Typed from Table 1 of J. S. Usher (1996), "Weibull component reliability-prediction in the
presence of masked data", *IEEE Transactions on Reliability* 45(2), 229-232, and checked against the
printed page. Usher took the data from Usher and Guess (1989), *Quality and Reliability Engineering
International* 5, 257-261. It is an illustration made by those authors, not field data.
