# Recomputes the paper's numbers from the results saved in 2023.
# Writes results/2023_coverage.csv, 2023_intervals.csv, 2023_estimates.csv, 2023_convergence.csv.

source("analysis/common.R"); data <- load_2023()
true_for <- function(m) matrix(truth, nrow(m), 10, byrow = TRUE)

# ---- Coverage --------------------------------------------------------------------------------
# The 2023 figures left out data sets whose interval calculation failed. Here are both versions:
# those data sets left out, and counted as misses. The rows "shapes" and "scales" average over five
# parameters. Their standard error uses the average within each data set, because the five intervals
# from one data set are not independent.
coverage <- each_setting(data, function(s) {
  hit <- s$lower <= true_for(s$est) & true_for(s$est) <= s$upper; bad <- failed(s); hit[bad, ] <- NA
  hit <- cbind(hit, shapes = rowMeans(hit[, is_shape]), scales = rowMeans(hit[, !is_shape])); miss <- replace(hit, is.na(hit), 0)
  cover <- colMeans(hit, na.rm = TRUE); se <- apply(hit, 2, std_error)
  range <- wilson(cover*sum(!bad), sum(!bad)); mean_row <- colnames(hit) %in% c("shapes", "scales")
  range[mean_row, ] <- cbind(cover - 1.96*se, cover + 1.96*se)[mean_row, ]
  data.frame(parameter = colnames(hit), runs = nrow(hit), failed = sum(bad), coverage = cover, se = se, range,
             coverage_failed_as_miss = colMeans(miss), se_failed_as_miss = apply(miss, 2, std_error))
})
save_table(coverage, "2023_coverage.csv")

# ---- Widths of the intervals -----------------------------------------------------------------
# Collapsed: narrower than 10% of the estimate.
intervals <- each_setting(data, function(s) {
  s <- pick(s, !failed(s)); if (!nrow(s$est)) return(NULL)
  one <- function(type) {
    k <- if (type == "shapes") is_shape else !is_shape
    low <- s$lower[, k]; high <- s$upper[, k]; tr <- true_for(s$est)[, k]; hit <- low <= tr & tr <= high
    collapsed <- high - low < 0.1*s$est[, k]; huge <- high > 10*tr
    reach <- (apply(high, 2, median) - tr[1, ])/(tr[1, ] - apply(low, 2, median))       # upper side over lower side
    data.frame(type = type, data_sets = nrow(low), collapsed = mean(collapsed), collapsed_and_covering = sum(collapsed & hit),
      share_of_misses_collapsed = sum(collapsed & !hit)/sum(!hit), wholly_above_truth = mean(low > tr), wholly_below_truth = mean(high < tr),
      upper_over_10x = mean(huge), data_sets_with_one = mean(rowSums(huge) > 0),
      shape_interval_contains_1 = if (type == "shapes") mean(low <= 1 & 1 <= high) else NA,
      upper_to_lower_distance_min = min(reach), upper_to_lower_distance_max = max(reach))
  }
  rbind(one("shapes"), one("scales"))
})
save_table(intervals, "2023_intervals.csv")

# ---- Estimates -------------------------------------------------------------------------------
# mean_plotted repeats original/plot_utils.py: before taking the mean it dropped values more than
# 100 interquartile ranges outside the quartiles.
estimates <- each_setting(data, function(s) {
  s <- pick(s, !failed(s)); if (!nrow(s$est)) return(NULL)
  do.call(rbind, lapply(names(truth), function(par) {
    x <- s$est[, par]; q <- quantile(x, c(.25, .75)); out <- x <= q[1] - 100*diff(q) | x >= q[2] + 100*diff(q)
    error <- function(v) 100*(v/truth[[par]] - 1)
    data.frame(parameter = par, truth = truth[[par]], data_sets = length(x), mean = mean(x), mean_plotted = mean(x[!out]),
      dropped_from_mean = sum(out), median = median(x), mean_error_pct = error(mean(x)), plotted_error_pct = error(mean(x[!out])),
      median_error_pct = error(median(x)), q025 = quantile(x, .025), q975 = quantile(x, .975)) }))
})
save_table(estimates, "2023_estimates.csv")

# ---- Convergence -----------------------------------------------------------------------------
# The rates logged by the 2023 runs (1,000 fits each), and the values typed into the plotting script
# original/convergence/figs.py, which then moved each value below 1 by between -0.003 and 0.005.
log <- unlist(lapply(1:3, function(i) readLines(sprintf("data/2023/convergence-%d.md", i))))
field <- function(key) as.numeric(sub(paste0(".*", key, " = *([0-9.]+).*"), "\\1", log))
logged <- data.frame(n = field("n"), p = field("p"), q = field("q"), rate = field("convergence rate"))
code <- readLines("original/convergence/figs.py")
typed <- function(name) as.numeric(strsplit(gsub(".*\\[|\\].*", "", grep(paste0("^", name), code, value = TRUE)), ",")[[1]])
panel <- do.call(rbind, lapply(names(sweeps), function(w) {
  v <- sweeps[[w]]; at <- typed(paste0(v, "_values")); setting <- data.frame(n = 90, p = .215, q = .825)[rep(1, length(at)), ]; setting[[v]] <- at
  row <- match(do.call(paste, setting), do.call(paste, logged[c("n", "p", "q")]))
  data.frame(sweep = w, value = at, typed = typed(paste0(v, "_convergence")), logged = logged$rate[row])
}))
panel$typed_minus_logged <- panel$typed - panel$logged; panel$logged_se <- sqrt(panel$logged*(1 - panel$logged)/1000)
save_table(panel, "2023_convergence.csv")

cat("Coverage of the saved 2023 intervals (failed left out, and failed as misses)\n")
means <- subset(coverage, parameter %in% c("shapes", "scales"))
print(cbind(means[c("sweep", "value", "reported", "parameter", "runs", "failed")], round(means[c("coverage", "se", "coverage_failed_as_miss")], 3)), row.names = FALSE)
cat("\nConvergence rates, as typed for the figure and as logged\n"); print(panel, row.names = FALSE)
