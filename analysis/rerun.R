# Summaries of the rerun, from the compact files that simulate/ wrote to results/rerun_*.csv.xz.
# Writes results/rerun_no_finite_estimate.csv, rerun_more_starts.csv, rerun_convergence.csv,
# rerun_coverage.csv and rerun_against_2023.csv.

source("analysis/common.R")
settings <- read.csv("simulate/settings.csv"); settings$reported <- settings$reported == "yes"
settings$value <- with(settings, ifelse(sweep == "masking", p, ifelse(sweep == "censoring", q, n)))
cutoff <- qchisq(.95, 1)/2                                             # 1.92: loss of log-likelihood a 95% test allows
load <- function(name) read.csv(file.path("results", paste0(name, ".csv.xz")))
by_setting <- function(d, f) do.call(rbind, lapply(split(d, d$setting), function(x) {
  s <- settings[settings$id == x$setting[1], ]; cbind(s[c("sweep", "value", "reported", "n", "p", "q")], f(x, s), row.names = NULL) }))

# ---- Components with no finite estimate ------------------------------------------------------
# loss1..loss5: how much the maximised log-likelihood drops when the component is left out
fit <- load("rerun_fits")
none <- by_setting(fit, function(d, s) {
  loss <- as.matrix(d[paste0("loss", 1:5)]); gone <- rowSums(loss < 0.01) > 0; met <- d[[paste0("conv", s$cap)]] == 1
  data.frame(data_sets = nrow(d), no_finite_estimate = mean(gone), se = std_error(gone), if_converged_in_cap = mean(gone[met]),
             if_not_converged_in_cap = if (sum(!met) >= 50) mean(gone[!met]) else NA, per_component = mean(loss < 0.01),
             some_scale_has_no_upper_limit = mean(rowSums(loss < cutoff) > 0), infinite_likelihood = mean(d$unbounded))
})
save_table(none, "rerun_no_finite_estimate.csv")

more <- by_setting(load("rerun_starts"), function(d, s) {
  gone <- function(k) rowSums(d[paste0("loss", k, 1:5)] < 0.01) > 0
  data.frame(data_sets = nrow(d), share_12_starts = mean(gone(12)), share_40_starts = mean(gone(40)), se = std_error(gone(40)),
             classified_the_same = mean(gone(12) == gone(40)), higher_with_40 = mean(d$ll40 > d$ll12 + 0.01))
})
save_table(more, "rerun_more_starts.csv")

# ---- Convergence at each cap, better fits missed, and the solver as printed in the paper ------
logged <- read.csv("results/2023_convergence.csv")
convergence <- by_setting(fit, function(d, s) {
  row <- match(paste(s$sweep, s$value), paste(logged$sweep, logged$value)); stopped <- d$conv_plain == 1
  data.frame(data_sets = nrow(d), cap_in_2023 = s$cap, logged_2023 = logged$logged[row], converged_100 = mean(d$conv100), converged_125 = mean(d$conv125),
             converged_5000 = mean(d$conv5000), better_fit_exists = mean(d$ll - d$ll_2023 > 0.01), better_by_1 = mean(d$ll - d$ll_2023 > 1),
             printed_solver_says_converged = mean(stopped), of_those_short_by_0.1 = mean((d$ll - d$ll_plain > 0.1)[stopped]))
})
save_table(convergence, "rerun_convergence.csv")

# ---- Coverage --------------------------------------------------------------------------------
# coverage: a data set with a failed interval counts as a miss. coverage_failed_left_out: it is left
# out. coverage_2023_rule: also left out are data sets that the 2023 scripts would have redrawn (the
# fit hit the cap) or lost (a refit met an error; the rerun sets such refits aside and carries on).
limits <- load("rerun_intervals"); each <- load("rerun_data_sets")
methods <- c("bca_2023", "bca_1start", "bca_2start", "profile")
theta <- as.vector(rbind(truth[is_shape], truth[!is_shape])); shape <- rep(c(TRUE, FALSE), 5)       # shape 1, scale 1, shape 2, ...
groups <- c(as.list(1:10), list(which(shape), which(!shape))); names(groups) <- c(rbind(paste0("shape.", 1:5), paste0("scale.", 1:5)), "shapes", "scales")
coverage <- by_setting(limits, function(d, s) {
  e <- each[each$setting == s$id, ]; wide <- function(col) matrix(d[[col]], ncol = 10, byrow = TRUE)
  kept_2023 <- e$converged == 1 & e$refit_errors == 0; est <- wide("est")
  do.call(rbind, lapply(methods, function(m) {
    low <- wide(paste0(m, ".low")); high <- wide(paste0(m, ".high")); bad <- rowSums(is.na(low) | is.na(high)) > 0
    hit <- t(t(low) <= theta & theta <= t(high)); hit[bad, ] <- FALSE
    do.call(rbind, lapply(names(groups), function(g) {
      k <- groups[[g]]; h <- rowMeans(hit[, k, drop = FALSE]); old <- if (m == "bca_2023") h[kept_2023 & !bad] else NA
      data.frame(method = m, parameter = g, data_sets = nrow(hit), failed = mean(bad), coverage = mean(h), se = std_error(h),
                 coverage_failed_left_out = mean(h[!bad]), coverage_2023_rule = mean(old), se_2023_rule = std_error(old),
                 no_upper_limit = mean(is.infinite(high[!bad, k])), collapsed = mean((high - low)[!bad, k] < 0.1*est[!bad, k]),
                 median_high_over_low = median((high/low)[!bad, k])) }))
  }))
})
save_table(coverage, "rerun_coverage.csv")

# ---- The 2023 recipe, rerun, against the saved 2023 runs --------------------------------------
old <- read.csv("results/2023_coverage.csv"); new <- subset(coverage, method == "bca_2023"); key <- function(d) paste(d$sweep, d$value, d$parameter)
old <- old[match(key(new), key(old)), ]
# Share of data sets, among those that met the cap, whose interval failed or would have failed in 2023
lost <- sapply(split(each, each$setting), function(e) {
  no_limits <- unique(limits$data_set[limits$setting == e$setting[1] & is.na(limits$bca_2023.low)])
  mean((e$data_set %in% no_limits | e$refit_errors > 0)[e$converged == 1])
})
names(lost) <- with(settings[match(names(lost), settings$id), ], paste(sweep, value))
against <- data.frame(new[c("sweep", "value", "reported", "parameter")], saved_2023 = old$coverage, se_2023 = old$se, rerun = new$coverage_2023_rule, se_rerun = new$se_2023_rule,
                      failed_2023 = old$failed/old$runs, failed_rerun = lost[paste(new$sweep, new$value)], row.names = NULL)
against$z <- with(against, (rerun - saved_2023)/sqrt(se_2023^2 + se_rerun^2)); save_table(against, "rerun_against_2023.csv")

# ---- Print -----------------------------------------------------------------------------------
show <- function(title, d, digits = 3) { num <- sapply(d, is.double); d[num] <- lapply(d[num], round, digits); cat("\n", title, "\n", sep = ""); print(d, row.names = FALSE) }
means <- subset(coverage, parameter %in% c("shapes", "scales"))
side <- reshape(means[c("sweep", "value", "reported", "parameter", "method", "coverage")], idvar = c("sweep", "value", "reported", "parameter"), timevar = "method", direction = "wide")
names(side) <- sub("coverage\\.", "", names(side)); drop <- c("n", "p", "q")
show("Coverage by kind of interval, failed intervals as misses", side)
show("The 2023 recipe rerun, against the saved runs, both with the 2023 rule", subset(against, parameter %in% c("shapes", "scales")))
show("Data sets in which some component has no finite estimate", none[setdiff(names(none), drop)])
show("The same with 40 starts", more[setdiff(names(more), drop)])
show("Convergence", convergence[setdiff(names(convergence), drop)])
inside <- with(limits, !is.na(profile.low) & profile.low <= theta[parameter] & theta[parameter] <= profile.high); accepted <- limits$lr < 2*cutoff
cat("\nProfile intervals that disagree with the likelihood-ratio test at the true value:", sum(inside != accepted & !is.na(limits$profile.low)), "of", nrow(limits), "\n")
cat("Limits that curve following placed too close to the estimate, and that were then corrected:", sum(each$moved), "\n")
