# Shared by the analysis scripts. Run them from the top folder. Base R only.
options(width = 160)

truth <- c(shape.1 = 1.2576, shape.2 = 1.1635, shape.3 = 1.1308, shape.4 = 1.1802, shape.5 = 1.2034,
           scale.1 = 994.3661, scale.2 = 908.9458, scale.3 = 840.1141, scale.4 = 940.1342, scale.5 = 923.1631)
is_shape <- grepl("shape", names(truth))
sweeps <- list(masking = "p", censoring = "q", samplesize = "n")           # the setting varied in each study
reported <- list(masking = c(.1, .25, .4, .55, .7), censoring = c(.6, .7125, .9, 1), samplesize = c(50, 100, 250, 500))

# ---- The saved 2023 runs ---------------------------------------------------------------------

# One study: a data frame of settings and three matrices, one row per data set. The files name the
# estimates shapes.1 or shape.mle.1, and the limits shapes.lower.1 or shape.lower.1.
read_2023 <- function(files) {
  one <- function(f) {
    x <- read.csv(f)
    names(x) <- sub("^(shape|scale)s\\.([1-5])$", "\\1.mle.\\2", sub("^(shape|scale)s\\.(lower|upper)", "\\1.\\2", names(x)))
    x[c("n", "p", "q", "B", outer(1:5, outer(c("shape.", "scale."), c("mle.", "lower.", "upper."), paste0), function(j, s) paste0(s, j)))]
  }
  d <- do.call(rbind, lapply(Sys.glob(files), one))
  part <- function(what) { m <- as.matrix(d[sub("\\.", paste0(".", what, "."), names(truth))]); colnames(m) <- names(truth); m }
  list(at = d[c("n", "p", "q", "B")], est = part("mle"), lower = part("lower"), upper = part("upper"))
}
load_2023 <- function() {
  out <- lapply(names(sweeps), function(w) read_2023(sprintf("data/2023/%s-*.csv.gz", w))); names(out) <- names(sweeps)
  out$masking <- Map(rbind, out$masking, read_2023("data/2023/no-masking.csv.gz")); out
}
pick <- function(s, rows) lapply(s, function(x) x[rows, , drop = FALSE])
failed <- function(s) rowSums(is.na(s$lower) | is.na(s$upper)) > 0         # the interval calculation failed

# Apply f to the data sets of each setting and stack the results
each_setting <- function(data, f) do.call(rbind, lapply(names(sweeps), function(w) {
  x <- data[[w]]$at[[sweeps[[w]]]]
  do.call(rbind, lapply(sort(unique(x)), function(v) {
    r <- f(pick(data[[w]], x == v)); if (!is.null(r)) cbind(sweep = w, value = v, reported = v %in% reported[[w]], r) }))
}))

# ---- Small tools -----------------------------------------------------------------------------

std_error <- function(x) sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))
wilson <- function(hits, n, z = qnorm(.975)) {                             # 95% interval for a proportion
  p <- hits/n; mid <- (p + z^2/(2*n))/(1 + z^2/n); half <- z*sqrt(p*(1 - p)/n + z^2/(4*n^2))/(1 + z^2/n)
  cbind(low = mid - half, high = mid + half)
}
save_table <- function(x, name) {
  num <- sapply(x, is.numeric); x[num] <- lapply(x[num], signif, 6)
  write.csv(x, file.path("results", name), row.names = FALSE); invisible(x)
}
