# The rerun. Usage, from the top folder:
#   Rscript simulate/study.R fits      <first> <last> [setting ids, comma separated]
#   Rscript simulate/study.R intervals <first> <last> [setting ids, comma separated]
#   Rscript simulate/study.R starts    <first> <last> [setting ids, comma separated]
# Data set r of setting s always starts from set.seed(1e6*s + r), so the three studies see the
# same data and a run can be split, stopped and resumed. Raw output goes to work/.
# Environment variable CORES sets the number of processes (default 3).

source("simulate/model.R")
arg <- commandArgs(TRUE); what <- match.arg(arg[1], c("fits", "intervals", "starts")); reps <- as.integer(arg[2]):as.integer(arg[3])
settings <- read.csv("simulate/settings.csv")
ids <- if (length(arg) > 3) as.integer(strsplit(arg[4], ",")[[1]]) else settings$id
cores <- as.integer(Sys.getenv("CORES", "3")); theta <- theta_2023; dir.create("work", showWarnings = FALSE)

# How each data set is fitted, and which components it cannot give a finite estimate for
study_fits <- function(D, s) {
  at <- function(cap) fits(D, theta, scale = theta, maxit = cap, factr = 1e7)
  f100 <- at(100); f125 <- at(125); f5000 <- at(5000)
  plain <- fits(D, theta, scale = rep(1, length(theta)), maxit = 125, factr = 1e7)    # the listing printed in the paper
  g <- fit_global(D)
  c(conv100 = f100$code == 0, conv125 = f125$code == 0, conv5000 = f5000$code == 0, ll_2023 = f5000$ll,
    conv_plain = plain$code == 0, ll_plain = plain$ll, ll = g$ll, unbounded = g$unbounded, max_shape = max(shapes(g$par)),
    loss = g$loss)
}
# The same check with 40 starts in place of 12
study_starts <- function(D, s) { k12 <- fit_global(D); k40 <- fit_global(D, 40); c(ll12 = k12$ll, ll40 = k40$ll, loss12 = k12$loss, loss40 = k40$loss) }

# Four intervals for each of the ten parameters, on the same data set and the same resamples
study_intervals <- function(D, s) {
  est <- fit_2023(D, theta, s$cap); b <- bootstrap_intervals(D, est, s$B); f <- fit_and_profile(D); g <- f$fit; pr <- f$profile
  list(row = c(converged = est$converged, refit_errors = b$refit_errors, missed_2023 = b$missed_2023, ll_2023 = est$ll, ll = g$ll,
               unbounded = g$unbounded, moved = pr$moved, higher = pr$higher, rounds = f$rounds, loss = g$loss),
       par = cbind(est = est$par, bca_2023 = b$bca_2023, bca_1start = b$bca_1start, bca_2start = b$bca_2start, profile = pr$ci, lr = lr_at_truth(D, g, theta)))
}

for (i in ids) {
  s <- settings[settings$id == i, ]; tau <- system_quantile(s$q, theta); began <- proc.time()[3]
  file <- sprintf("work/%s_%02d_%05d.rds", what, i, reps[1])
  if (file.exists(file) && length(readRDS(file)) >= length(reps)) next                # a shorter trial run is redone
  out <- parallel::mclapply(reps, function(r) {
    set.seed(1e6*i + r); D <- simulate_masked(s$n, s$p, tau, theta)
    tryCatch(switch(what, fits = study_fits, intervals = study_intervals, starts = study_starts)(D, s), error = function(e) conditionMessage(e))
  }, mc.cores = cores)
  saveRDS(out, file)
  cat(sprintf("%s: n=%g p=%g q=%g, data sets %d to %d, %d errors, %.0f s\n", what, s$n, s$p, s$q, reps[1], max(reps),
              sum(sapply(out, is.character)), proc.time()[3] - began))
}
