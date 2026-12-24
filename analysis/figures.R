# Draws the four figures, each as SVG and PNG, 700 px wide. Base graphics only.
# The font is Inter if the machine has it; otherwise the system picks a sans serif.

source("analysis/common.R")
ink <- "#191919"; soft <- "#666666"; grid_col <- "#e7e7e7"; axis_col <- "#c2c2c2"; quiet <- "#9a9a9a"
blue <- "#257de0"; orange <- "#f47230"                                       # shapes, scales
method_col <- c(bca_2023 = "#6a4ce2", bca_2start = "#f2a600", profile = "#00b894")
pct <- function(x) paste0(round(100*x), "%")
big <- function(x, digits = 0) formatC(x, format = "f", digits = digits, big.mark = ",")

# ---- Pieces ----------------------------------------------------------------------------------

draw <- function(name, height, code) for (type in c("svg", "png")) {
  file <- file.path("figures", paste0(name, ".", type)); size <- c(700, height)
  if (type == "svg") svg(file, size[1]/96, size[2]/96, pointsize = 10.5, family = "Inter", bg = "white")
  else png(file, 2*size[1], 2*size[2], res = 192, pointsize = 10.5, family = "Inter", bg = "white", type = "cairo")
  par(mgp = c(2.2, .5, 0), tcl = 0, las = 1, col.axis = soft, col.lab = soft, fg = axis_col, xpd = NA)
  code(); invisible(dev.off())
}

# An empty panel with a light horizontal grid and one baseline
frame <- function(xlim, ylim, xat, yat, xlab = "", ylabels = yat, xlabels = xat, log = "", xcex = 1) {
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "", log = log, xaxs = "i", yaxs = "i")
  if (length(yat)) segments(xlim[1], yat, xlim[2], yat, col = grid_col)
  segments(xlim[1], ylim[1], xlim[2], ylim[1], col = axis_col)
  if (length(xat)) axis(1, at = xat, labels = xlabels, lwd = 0, line = -.1, cex.axis = xcex, gap.axis = 0)
  if (length(ylabels)) axis(2, at = yat, labels = ylabels, lwd = 0, line = -.2)
  mtext(xlab, 1, line = 1.7, col = soft)
}
reference <- function(xlim, y) segments(xlim[1], y, xlim[2], y, col = soft, lty = "64", lwd = 1.5)
dots <- function(x, y, col, open = FALSE, cex = 1.25) {
  points(x, y, pch = 21, bg = "white", col = "white", cex = 1.45*cex)        # white ring
  points(x, y, pch = 21, bg = ifelse(open, "white", col), col = col, lwd = 1.8, cex = cex)
}
bars <- function(x, low, high, col) segments(x, low, x, high, col = col, lwd = 1.5)

# Title, subtitle and an optional key, placed in pixels from the top left. Call last.
heading <- function(height, title, sub, key = NULL, col = NULL, open = FALSE, at = NULL, line = TRUE) {
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot(NA, xlim = c(0, 700), ylim = c(height, 0), axes = FALSE, xaxs = "i", yaxs = "i", xlab = "", ylab = "")
  text(14, 26, title, adj = c(0, .5), font = 2, cex = 1.25, col = ink); text(14, 50, sub, adj = c(0, .5), col = soft)
  if (length(key)) { open <- rep_len(open, length(key)); line <- rep_len(line, length(key))
    for (i in seq_along(key)) { if (line[i]) segments(at[i], 76, at[i] + 24, 76, col = col[i], lwd = 2)
      dots(at[i] + 12, 76, col[i], open[i]); text(at[i] + if (line[i]) 30 else 24, 76, key[i], adj = c(0, .5), col = ink) } }
}
panel_title <- c(masking = "Masking p", censoring = "Censoring quantile q", samplesize = "Sample size n")
short_title <- c(masking = "masking p", censoring = "censoring q", samplesize = "sample size n")

# ---- (a) Coverage against masking, with the settings that were run but not reported ------------

draw("coverage-masking", 440, function() {
  par(mar = c(3.4, 3.4, 5.6, 7.6)); d <- subset(read.csv("results/2023_coverage.csv"), sweep == "masking"); xl <- c(-.05, .9)
  frame(xl, c(.7, 1), sort(unique(d$value)), seq(.7, 1, .05), "Masking probability p", pct(seq(.7, 1, .05)))
  for (band in list(c(-.05, .05), c(.79, .9))) {
    rect(band[1], .7, band[2], 1, col = "#f3f3f3", border = NA); segments(band[1], seq(.75, 1, .05), band[2], seq(.75, 1, .05), col = grid_col)
    segments(band[1], .7, band[2], .7, col = axis_col); text(mean(band), .98, "not\nreported", col = soft) }
  reference(xl, .95); text(xl[2], .95, "95% target", col = soft, pos = 4, offset = .35)
  for (k in c("scales", "shapes")) { s <- subset(d, parameter == k); col <- if (k == "shapes") blue else orange; end <- tail(s$coverage, 1)
    lines(s$value, s$coverage, col = col, lwd = 2); bars(s$value, s$low, s$high, col); dots(s$value, s$coverage, col, open = !s$reported)
    text(xl[2], end, sprintf("%s, %s", k, pct(end)), col = ink, pos = 4, offset = .35) }
  heading(440, "Coverage falls with masking; two settings were not reported",
          "Share of 95% intervals that contain the truth, 2023 runs, failed intervals left out. Bars: 95% error.")
})

# ---- (b) The convergence panel as published and as logged --------------------------------------

draw("convergence", 380, function() {
  par(mfrow = c(1, 3), mar = c(2.4, .8, 9, 1), oma = c(0, 3, 0, .4), cex = 1)
  d <- read.csv("results/2023_convergence.csv"); published <- read.csv("data/2023/convergence-published.csv"); yt <- seq(.8, 1, .05)
  for (w in names(sweeps)) { s <- d[d$sweep == w, ]; g <- published[published$sweep == w, ]; x <- seq_len(nrow(s)); xl <- c(.6, nrow(s) + .4); e <- wilson(1000*s$logged, 1000)
    frame(xl, c(.78, 1.004), x, yt, "", if (w == "masking") pct(yt), s$value); mtext(panel_title[[w]], 3, line = .8, adj = 0, col = ink, font = 2)
    reference(xl, .95); if (w == "samplesize") text(xl[2], .95, "95%", col = soft, adj = c(1, 1.5))
    lines(x, g$plotted, col = quiet, lwd = 2); lines(x, s$logged, col = blue, lwd = 2); bars(x, e[, "low"], e[, "high"], blue)
    dots(x, g$plotted, quiet, open = TRUE); dots(x, s$logged, blue) }
  heading(380, "The convergence panel did not plot the logged rates", "Share of 1,000 fits that converged before the iteration cap. Bars: 95% Monte Carlo error.",
          c("as published", "as logged by the 2023 runs"), c(quiet, blue), c(TRUE, FALSE), c(14, 146))
})

# ---- (c) One data set where the bootstrap interval collapses -----------------------------------

draw("collapsed-interval", 540, function() {
  p <- read.csv("results/example_profile.csv"); r <- read.csv("results/example_refits.csv"); e <- read.csv("results/example_info.csv")
  xl <- c(200, 1e6); cut <- -qchisq(.95, 1)/2; layout(matrix(1:2, 2), heights = c(1.12, 1)); par(cex = 1)
  marks <- function(top, bottom) { segments(e$truth, bottom, e$truth, top, col = soft, lwd = 1.5); segments(e$estimate, bottom, e$estimate, top, col = axis_col, lwd = 1.5) }

  par(mar = c(.4, 10.6, 5.2, 2.8)); frame(xl, c(-6, .6), NULL, c(-6, -4, -2, 0), "", c("-6", "-4", "-2", "0"), NULL, log = "x")
  marks(.6, -6); reference(xl, cut); text(xl[2], cut, "95% cutoff", col = soft, adj = c(1, 1.5))
  keep <- p$loglik_minus_max > -6 & p$scale > xl[1]; low <- c(e$profile_low, -6)
  lines(p$scale[keep], p$loglik_minus_max[keep], col = ink, lwd = 2); segments(min(p$scale[keep]), min(p$loglik_minus_max[keep]), min(p$scale[keep]), -6, col = ink, lwd = 2)
  text(125, -3, "Log-likelihood\nat each scale,\nbest fit = 0", adj = 1, col = ink)
  text(e$truth*1.08, -5.2, paste("truth", big(e$truth)), adj = 0, col = ink); text(e$estimate*1.08, -5.2, paste("estimate", big(e$estimate)), adj = 0, col = ink)
  text(9e5, -.35, "flat: no scale is too large to fit", col = ink, adj = c(1, 1))

  par(mar = c(3.4, 10.6, .4, 2.8)); frame(xl, c(0, 5.4), 10^(3:6), NULL, sprintf("Scale of component %d (log axis)", e$component), NULL, c("1,000", "10,000", "100,000", "1,000,000"), log = "x")
  marks(5.4, 0); set.seed(1)
  strip <- function(x, y, col) { at <- unique(data.frame(x = round(log(pmin(x, xl[2])), 2), y = round(runif(length(x), -.3, .3), 2))); points(exp(at$x), y + at$y, pch = 16, cex = .5, col = adjustcolor(col, .5)) }
  bar <- function(low, high, y, col) if (is.infinite(high)) arrows(low, y, xl[2], y, col = col, lwd = 5, length = .1, lend = 1) else segments(low, y, high, y, col = col, lwd = 5, lend = 1)
  strip(r$refit_2023, 4.8, method_col[1]); strip(r$refit_2start, 3.8, method_col[2])
  points(e$estimate, 2.6, pch = "|", col = method_col[1], cex = 1.4); bar(e$bca_2start_low, e$bca_2start_high, 1.6, method_col[2]); bar(e$profile_low, e$profile_high, .6, method_col[3])
  say <- function(y, s) text(9e5, y, s, col = ink, adj = c(1, .5))
  say(4.8, sprintf("%s within 1%% of the estimate", big(1000*e$refits_2023_within_1pct))); say(2.6, sprintf("%s to %s", big(e$bca_2023_low, 1), big(e$bca_2023_high, 1)))
  say(1.6, sprintf("%s to %s", big(e$bca_2start_low), big(e$bca_2start_high))); say(1.05, sprintf("%s to no upper limit", big(e$profile_low)))
  text(125, c(4.8, 3.8, 2.6, 1.6, .6), c("1,000 refits, 2023", "with a second start", "BCa interval, 2023", "BCa, second start", "Profile likelihood"), adj = 1, col = ink)
  heading(540, "The refits stayed at the estimate, so the interval collapsed", "One simulated data set, p = 0.7, n = 90. No failure can be pinned on this component alone.")
})

# ---- (d) Coverage of the three kinds of interval in the rerun ----------------------------------

draw("three-intervals", 590, function() {
  par(mfrow = c(2, 3), oma = c(0, 3, 6.6, 2.4), cex = 1); d <- read.csv("results/rerun_coverage.csv"); yt <- seq(.6, 1, .1)
  for (k in c("shapes", "scales")) for (w in names(sweeps)) {
    at <- subset(d, sweep == w & parameter == k); v <- sort(unique(at$value)); x <- seq_along(v); xl <- c(.5, length(v) + .5)
    par(mar = c(2.4, .8, 2.2, .8)); frame(xl, c(.55, 1), x, yt, "", if (w == "masking") pct(yt), sub("^0\\.", ".", v), xcex = .9)
    mtext(paste0(if (k == "shapes") "Shapes, " else "Scales, ", short_title[[w]]), 3, line = .8, adj = 0, col = ink, font = 2)
    reference(xl, .95); if (w == "samplesize") text(xl[2], .95, "95%", col = soft, pos = 4, offset = .3)
    for (i in 1:3) { s <- at[at$method == names(method_col)[i], ]; s <- s[order(s$value), ]; at_x <- x + c(-.09, 0, .09)[i]; col <- method_col[[i]]
      lines(at_x, s$coverage, col = col, lwd = 2); bars(at_x, s$coverage - 1.96*s$se, s$coverage + 1.96*s$se, col); dots(at_x, s$coverage, col, open = !s$reported, cex = 1.05) }
  }
  heading(590, "Likelihood intervals reach 95%, but many have no upper limit", "Share of 95% intervals that contain the truth. Rerun; a failed interval counts as a miss.",
          c("BCa as in 2023", "BCa, second start", "Profile likelihood", "not reported in 2023"), c(method_col, soft), c(FALSE, FALSE, FALSE, TRUE), c(14, 160, 320, 490), c(TRUE, TRUE, TRUE, FALSE))
})
