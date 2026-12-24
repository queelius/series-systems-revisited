# Versions

A plain list in place of an `renv.lock`. The default run needs only base R.

## This reproduction (December 2026)

| Software | Version | Needed for |
|---|---|---|
| R | 4.3.3 | everything |
| gcc | 13.3.0 | `make check`, `make full` (any C compiler that R can use) |
| boot | 1.3-32 | one check in `make check` (skipped if missing) |
| maskedcauses | 0.10.0 | one check in `make check` (skipped if missing) |
| likelihood.model, dist.structure | 1.0.1, 0.5.0 | needed by maskedcauses |
| algebraic.dist, algebraic.mle | 1.0.0, 2.0.2 | needed by maskedcauses |
| numDeriv, mvtnorm, generics, R6, MASS | 2016.8-1.1, 1.3-6, 0.1.4, 2.6.1, 7.3-60.0.1 | needed by maskedcauses |

All of the packages are on CRAN, some of these versions in its archive by now. `make check` also passed on
2026-12-23 with the newer algebraic.mle 2.0.3, likelihood.model 1.0.2, dist.structure 0.5.1 and mvtnorm 1.5-0,
and with boot 1.3-30. The figures use the Inter font when the machine has it.

## The 2023 runs

The 2023 runs did not record their versions. These are the versions that were current then.
`original/rebuild-2023.sh` installs them.

| Software | Version |
|---|---|
| R | 4.3.x |
| CRAN packages | as of 2023-10-13 (`https://packagemanager.posit.co/cran/2023-10-13`) |
| **boot** | **1.3-28.1** |
| md.tools | GitHub `queelius/md.tools` at `77b3df3` |
| algebraic.dist | GitHub `queelius/algebraic.dist` at `951dd8e` |
| algebraic.mle | GitHub `queelius/algebraic.mle` at `0c64181` |
| wei.series.md.c1.c2.c3 | GitHub `queelius/wei.series.md.c1.c2.c3` at `2532f9b` |

**The boot version changes the result.** BCa needs an acceleration value. With fewer resamples than
systems (B < n), version 1.3-28.1 fails, and that is why nearly every interval at n = 750 and n = 1000
is missing from the saved data. Version 1.3-32 switches to a jackknife without a message and returns an
interval. With today's boot you will not see the 2023 failures.
