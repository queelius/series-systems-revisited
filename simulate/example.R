# One data set at p = 0.7 where the 2023 bootstrap interval collapses: the likelihood is flat out
# to an infinite scale, every refit started at the estimate stays there, and the interval is a
# sliver that misses the truth. Writes results/example_*.csv for the figure.

source("simulate/model.R"); theta <- theta_2023; tau <- system_quantile(0.825, theta)

# Take the first data set of the p = 0.7 setting with such an interval for a scale
for (r in 1:200) {
  set.seed(6e6 + r); D <- simulate_masked(90, 0.7, tau, theta); est <- fit_2023(D, theta, 125); if (!est$converged) next
  b <- bootstrap_intervals(D, est, 1000); ci <- b$bca_2023[c(FALSE, TRUE), ]; if (anyNA(ci)) next
  sliver <- which(ci[, 2] - ci[, 1] < 0.05*scales(est$par) & ci[, 1] > scales(theta)); if (length(sliver)) break
}
j <- sliver[1]; i <- 2*j; f <- fit_and_profile(D); g <- f$fit; near <- function(x, at) mean(abs(x/at - 1) < 0.01)

# The profile curve: walk out from the best fit in both directions, starting each fit at its
# neighbour too. It drops steeply at the lower limit, so add points around it.
low <- f$profile$ci[i, 1]; steps <- 2^-(3:12)
x <- sort(c(exp(seq(log(150), log(1e6), length.out = 100)), low*exp(c(-steps, 0, steps)))); drop <- numeric(length(x))
walk <- function(order) { at <- g$par
  for (a in order) { u <- profile_at(D, i, log(x[a]), cbind(g$starts, est$par, at)); drop[a] <<- u$ll - g$ll; at <- u$par } }
walk(rev(which(x <= g$par[i]))); walk(which(x > g$par[i]))

save <- function(d, name) write.csv(d, file.path("results", name), row.names = FALSE)
save(data.frame(scale = signif(x, 6), loglik_minus_max = signif(drop, 6)), "example_profile.csv")
save(data.frame(refit_2023 = signif(b$refits_2023[i, ], 6), refit_2start = signif(b$refits_2start[i, ], 6)), "example_refits.csv")
info <- data.frame(
  data_set = r, component = j, truth = scales(theta)[[j]], estimate = est$par[i], estimate_shape = est$par[i - 1],
  estimate_2start = b$fit$par[i], loss_without_component = g$loss[j], known_failures = sum(rowSums(D$cand) == 1 & D$cand[, j]),
  bca_2023_low = b$bca_2023[i, 1], bca_2023_high = b$bca_2023[i, 2], bca_2start_low = b$bca_2start[i, 1], bca_2start_high = b$bca_2start[i, 2],
  profile_low = f$profile$ci[i, 1], profile_high = f$profile$ci[i, 2], refits_2023_within_1pct = near(b$refits_2023[i, ], est$par[i]),
  refits_2start_within_1pct = near(b$refits_2start[i, ], b$fit$par[i]), refits_missing_a_better_fit = b$missed_2023, study_ends_at = tau)
save(info, "example_info.csv"); print(t(info))
