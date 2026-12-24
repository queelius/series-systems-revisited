# Fast seeded checks of the simulation code. Run with `make check` (about 10 seconds).
# Each line says what is compared; the script stops with an error if a check fails.

source("simulate/model.R")
theta <- theta_2023
say <- function(what, ok, detail = "") { cat(sprintf("%-4s %s %s\n", if (ok) "ok" else "FAIL", what, detail)); if (!ok) failed <<- TRUE }
failed <- FALSE; tau <- system_quantile(0.825, theta)

# 1. Likelihood and score: the readable R version, the C version, and numerical derivatives
set.seed(1); worst <- c(0, 0, 0)
for (r in 1:20) { D <- simulate_masked(90, runif(1), tau, theta); th <- theta*exp(rnorm(10, 0, .3)); a <- loglik_c(th, D)
  num <- sapply(1:10, function(i) { h <- 1e-5*th[i]; e <- replace(numeric(10), i, h); (loglik(th + e, D) - loglik(th - e, D))/(2*h) })
  worst <- pmax(worst, c(abs(loglik(th, D) - a[1]), max(abs(score(th, D) - a[-1])*th), max(abs(num - a[-1])*th))) }
say("likelihood and score: R against C, and score against differences", all(worst < c(1e-8, 1e-8, 1e-3)), sprintf("(largest gaps %.0e, %.0e, %.0e)", worst[1], worst[2], worst[3]))

# 2. The same likelihood in the CRAN package maskedcauses, written separately
if (requireNamespace("maskedcauses", quietly = TRUE) && requireNamespace("likelihood.model", quietly = TRUE)) {
  ll <- likelihood.model::loglik(maskedcauses::wei_series_md_c1_c2_c3()); gap <- 0
  for (r in 1:20) { D <- simulate_masked(90, .4, tau, theta); th <- theta*exp(rnorm(10, 0, .3))
    df <- data.frame(t = D$t, omega = ifelse(D$delta, "exact", "right"), setNames(as.data.frame(D$cand), paste0("x", 1:5)))
    gap <- max(gap, abs(ll(df, th) - loglik(th, D))) }
  say("likelihood against CRAN package maskedcauses", gap < 1e-8, sprintf("(%s, largest gap %.0e)", packageVersion("maskedcauses"), gap))
} else cat("skip likelihood against maskedcauses (package not installed)\n")

# 3. The C copy of the 2023 fit against R's own optim() with the 2023 settings. On a flat likelihood
#    rounding can send two long runs to slightly different points, so compare fits of under 60 calls.
gap <- 0; same <- 0; short <- 0
for (r in 1:15) { D <- simulate_masked(90, c(.1, .4, .7)[r %% 3 + 1], tau, theta)
  o <- optim(theta, loglik, score, D = D, method = "L-BFGS-B", lower = 1e-3, control = list(fnscale = -1, parscale = theta, maxit = 125))
  f <- fit_2023(D, theta, 125); same <- same + ((o$convergence == 0) == f$converged)
  if (o$convergence == 0 && o$counts[1] < 60) { short <- short + 1; gap <- max(gap, abs(o$par/f$par - 1)) } }
say("2023 fit: C against optim(L-BFGS-B, parscale)", same == 15 && short >= 5 && gap < 1e-5, sprintf("(same convergence code %d of 15; largest relative gap %.0e over %d fits)", same, gap, short))

# 4. BCa intervals against the boot package
if (requireNamespace("boot", quietly = TRUE)) {
  x <- cbind(rexp(60), rgamma(60, 2)); set.seed(2); b <- boot::boot(x, function(x, i) c(mean(x[i, 1]), sd(x[i, 2])), 400)
  mine <- bca_intervals(t(b$t), b$t0, t(boot::boot.array(b)))
  theirs <- t(sapply(1:2, function(i) boot::boot.ci(b, index = i, type = "bca")$bca[4:5]))
  say("BCa interval against boot::boot.ci", max(abs(mine/theirs - 1)) < 1e-8, sprintf("(boot %s)", packageVersion("boot")))
}

# 5. A published example: Usher (1996), IEEE Transactions on Reliability 45(2), 229-232, Table 1.
#    30 failures of a two-component system, 14 with the cause masked. The paper prints shapes
#    2.543 and 2.187, scales 15.372 and 12.540, and log-likelihood -93.97765. The printed lifetimes
#    have three decimals, so agreement to about 0.005 is all that can be asked.
u <- read.csv("data/usher1996.csv"); U <- list(t = u$time, delta = rep(TRUE, 30), cand = cbind(u$cause %in% c(1, NA), u$cause %in% c(2, NA)))
f <- best(fits(U, jitter_starts(start_from_data(U), 12)))
say("Usher (1996), two components, 30 systems", max(abs(f$par - c(2.543, 15.372, 2.187, 12.540))) < 0.006 && abs(f$ll + 93.97765) < 0.005,
    sprintf("(%s; loglik %.4f)", paste(sprintf("%.3f", f$par), collapse = " "), f$ll))

# 6. Simulator: share censored, share of extra candidates, and causes against the model
set.seed(3); D <- simulate_masked(2e5, .215, tau, theta); z <- c(mean(D$delta) - .825, (sum(D$cand) - sum(D$delta))/(4*sum(D$delta)) - .215)
say("simulator: censoring and masking rates", all(abs(z) < 4*c(sqrt(.825*.175/2e5), sqrt(.215*.785/(4*1.65e5)))))

# 7. Profile limits against the likelihood-ratio test at the true value, and one tiny coverage run
bad <- 0; hit <- matrix(0, 3, 2); N <- 12
for (r in 1:N) { set.seed(6e6 + r); D <- simulate_masked(90, .7, tau, theta); g <- fit_global(D); p <- profile_intervals(D, g)$ci
  b <- bootstrap_intervals(D, fit_2023(D, theta, 125), 200); within <- function(ci) !is.na(ci[, 1]) & ci[, 1] <= theta & theta <= ci[, 2]
  bad <- bad + sum(within(p) != (lr_at_truth(D, g, theta) < qchisq(.95, 1)))
  hit <- hit + t(sapply(list(b$bca_2023, b$bca_2start, p), function(ci) c(sum(within(ci)[c(TRUE, FALSE)]), sum(within(ci)[c(FALSE, TRUE)])))) }
say("profile limits agree with the likelihood-ratio test at the truth", bad == 0, sprintf("(%d data sets, 10 parameters)", N))
cat("     tiny run at p = 0.7, coverage of shapes and scales (too few data sets to mean much):\n")
print(matrix(round(hit/(5*N), 2), 3, dimnames = list(c("     BCa 2023", "     BCa, second start", "     profile"), c("shapes", "scales"))))
if (failed) quit(status = 1)
cat("All checks passed.\n")
