#!/bin/sh
# Rebuild the October 2023 environment and run one data set of the 2023 simulation.
# Needs R 4.3.x, git, a C/C++ compiler and a network connection. About 10 minutes.
# Usage: sh original/rebuild-2023.sh <empty folder>
set -e
W=${1:?give an empty folder}; mkdir -p "$W/src" "$W/lib"; cd "$W/src"
get() { [ -d "$1" ] || git clone -q "https://github.com/queelius/$1"; git -C "$1" checkout -q "$2"; }
get md.tools 77b3df3                                        # 2023-07-22
get algebraic.dist 951dd8e                                  # 2023-09-03
get algebraic.mle 0c64181                                   # 2023-09-17
get wei.series.md.c1.c2.c3 2532f9b                          # 2023-09-30
get reliability-estimation-in-series-systems 9d22067
cd ..
cat > install.R <<'R'
lib <- normalizePath("lib"); .libPaths(c(lib, .Library))
options(repos = "https://packagemanager.posit.co/cran/2023-10-13", Ncpus = 2)     # CRAN on that day; boot is 1.3-28.1
p <- c("dplyr", "tibble", "purrr", "jsonlite", "readr", "stringr", "cubature", "MASS", "numDeriv", "mvtnorm", "R6", "boot")
install.packages(setdiff(p, rownames(installed.packages(lib))), lib = lib)
for (q in c("md.tools", "algebraic.dist", "algebraic.mle", "wei.series.md.c1.c2.c3"))
  install.packages(file.path("src", q), lib = lib, repos = NULL, type = "source")
R
Rscript install.R
# sim-scenario.R loads tidyverse but never uses it
grep -v 'library(tidyverse)' src/reliability-estimation-in-series-systems/results/sim-scenario.R > sim-scenario.R
cat > demo.R <<'R'
.libPaths(c(normalizePath("lib"), .Library)); source("sim-scenario.R"); set.seed(20231013); unlink("demo.csv")
sim_scenario("demo.csv", theta = alex_weibull_series$theta, N = 90L, P = .215, Q = .825, R = 1L, B = 100L, n_cores = 1L)
x <- read.csv("demo.csv"); cat("shape.mle.1 =", x$shape.mle.1, " loglik =", x$loglik, "\nexpected      2.495696            -611.7549\n")
R
Rscript demo.R
