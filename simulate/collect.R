# Turns the raw output in work/ into the compact files in results/ that analysis/rerun.R reads.

load_raw <- function(what, id) {
  files <- Sys.glob(sprintf("work/%s_%02d_*.rds", what, id)); out <- lapply(files, readRDS)
  first <- as.integer(sub(".*_(\\d+)\\.rds", "\\1", files))                 # a name ends in the number of its first data set
  number <- unlist(Map(function(x, from) seq(from, length.out = length(x)), out, first))
  if (anyDuplicated(number)) stop("two files in work/ hold the same data sets: ", what, ", setting ", id)
  out <- do.call(c, out); names(out) <- number; bad <- sapply(out, is.character)
  if (any(bad)) warning(sum(bad), " data sets failed in setting ", id); out[!bad]
}
# One block of rows per data set; f turns one result into a matrix (or a vector, for a single row)
stack <- function(what, f) {
  ids <- sort(unique(as.integer(sub(".*_(\\d+)_\\d+\\.rds", "\\1", Sys.glob(sprintf("work/%s_*.rds", what))))))
  do.call(rbind, lapply(ids, function(i) { r <- load_raw(what, i); m <- lapply(r, f); rows <- NROW(if (is.matrix(m[[1]])) m[[1]] else 1)
    data.frame(setting = i, data_set = rep(as.integer(names(r)), each = rows), do.call(rbind, m), row.names = NULL) }))
}
save <- function(x, name, digits) write.csv(signif(x, digits), xzfile(file.path("results", name), compression = -9), row.names = FALSE, quote = FALSE)

save(stack("fits", identity), "rerun_fits.csv.xz", 8)
save(stack("starts", identity), "rerun_starts.csv.xz", 8)
save(stack("intervals", function(z) z$row), "rerun_data_sets.csv.xz", 8)
limits <- c("est", outer(c("low", "high"), c("bca_2023", "bca_1start", "bca_2start", "profile"), function(a, b) paste(b, a, sep = ".")), "lr")
save(stack("intervals", function(z) cbind(parameter = 1:10, `colnames<-`(z$par, limits))), "rerun_intervals.csv.xz", 4)
