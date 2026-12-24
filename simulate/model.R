# The model, the simulator, the fits and the three kinds of interval.
#
# A parameter vector is theta = c(shape1, scale1, shape2, scale2, ...).
# A data set is a list: t (time seen), delta (TRUE if the system failed at t, FALSE if it was
# still running), cand (n x m logical matrix, the candidate set of each failure).

dyn.load(file.path("simulate", paste0("weibull_series", .Platform$dynlib.ext)))

theta_2023 <- c(shape1 = 1.2576, scale1 = 994.3661, shape2 = 1.1635, scale2 = 908.9458,
                shape3 = 1.1308, scale3 = 840.1141, shape4 = 1.1802, scale4 = 940.1342,
                shape5 = 1.2034, scale5 = 923.1631)
shapes <- function(theta) theta[seq(1, length(theta), 2)]
scales <- function(theta) theta[seq(2, length(theta), 2)]

# ---- Simulator -------------------------------------------------------------------------------

# time by which a share q of the systems has failed
system_quantile <- function(q, theta) if (q >= 1) Inf else
  uniroot(function(t) sum((t/scales(theta))^shapes(theta)) + log1p(-q), c(1e-6, 1e6), tol = 1e-10)$root

# Bernoulli masking: the failed component is always a candidate, every other one with chance p
simulate_masked <- function(n, p, tau, theta) {
  m <- length(theta)/2
  life <- matrix(rweibull(n*m, rep(shapes(theta), each = n), rep(scales(theta), each = n)), n)
  cause <- max.col(-life, "first"); t <- life[cbind(1:n, cause)]
  cand <- matrix(runif(n*m) < p, n); cand[cbind(1:n, cause)] <- TRUE; cand[t >= tau, ] <- FALSE
  list(t = pmin(t, tau), delta = t < tau, cand = cand)
}

# ---- Likelihood ------------------------------------------------------------------------------

# Written to be read. The fits use the same formulas in weibull_series.c; `make check` compares them.
loglik <- function(theta, D) {
  H <- t(outer(scales(theta), D$t, function(l, t) t/l)^shapes(theta))   # cumulative hazards, n x m
  h <- t(t(H)*shapes(theta))/D$t                                        # hazards
  sum(log(rowSums(h*D$cand))[D$delta]) - sum(H)
}
score <- function(theta, D) {
  k <- rep(shapes(theta), each = length(D$t)); l <- rep(scales(theta), each = length(D$t))
  z <- log(D$t/l); H <- exp(k*z); h <- k*H/D$t
  r <- h*D$cand/pmax(rowSums(h*D$cand), .Machine$double.xmin)           # chance each candidate did it
  as.vector(rbind(colSums(r*(1/k + z) - H*z), colSums((H - r)*k/l)))
}
loglik_c <- function(theta, D) .Call("C_loglik", D$t, D$delta, D$cand, rep(1, length(D$t)), as.double(theta))

# ---- Fits ------------------------------------------------------------------------------------

# One fit per column of `starts` or per column of `W` (weights). scale = NULL works on log
# parameters. Each column of the result: parameters, loglik, code (0 converged, 1 cap), error.
fits <- function(D, starts, W = matrix(1, length(D$t), 1), scale = NULL, maxit = 2000, factr = 10,
                 free = rep(TRUE, nrow(as.matrix(starts)))) {
  starts <- as.matrix(starts); storage.mode(starts) <- storage.mode(W) <- "double"
  out <- .Call("C_fit", D$t, D$delta, D$cand, W, starts, if (!is.null(scale)) as.double(scale), free,
               as.integer(maxit), as.double(factr))
  p <- nrow(starts); list(par = out[1:p, , drop = FALSE], ll = out[p+1, ], code = out[p+2, ], error = out[p+3, ] > 0)
}
best <- function(f) { ll <- ifelse(is.finite(f$ll), f$ll, -Inf); b <- which.max(ll); list(par = f$par[, b], ll = ll[b]) }

# The 2023 fit: raw parameters, each scaled by its starting value, a cap on iterations
fit_2023 <- function(D, start, cap) {
  f <- fits(D, start, scale = start, maxit = cap, factr = 1e7)
  list(par = f$par[, 1], ll = f$ll, converged = f$code == 0 && !f$error)
}

# A start that uses only the data. Fit one Weibull(k, l) to the system lifetimes, split each
# failure equally over its candidate set to get a share w_j per component, and give component j
# the scale l*w_j^(-1/k). The starting series system then has the fitted system lifetime.
start_from_data <- function(D) {
  t <- D$t; d <- D$delta; lt <- log(t); a <- max(lt)
  f <- function(k) { z <- exp(k*(lt - a)); sum(z*lt)/sum(z) - 1/k - mean(lt[d]) }
  k <- uniroot(f, c(0.01, 200))$root; l <- exp(a)*(sum(exp(k*(lt - a)))/sum(d))^(1/k)
  w <- colSums(D$cand[d, , drop = FALSE]/rowSums(D$cand[d, , drop = FALSE])); w <- pmax(w, 0.5)/sum(pmax(w, 0.5))
  as.vector(rbind(k, l*w^(-1/k)))
}
jitter_starts <- function(start, n) start*exp(matrix(rnorm(n*length(start), 0, c(.4, .6)), length(start)))

drop_component <- function(D, j) { D$cand <- D$cand[, -j, drop = FALSE]; D }
can_drop <- function(D, j) !any(rowSums(D$cand) == 1 & D$cand[, j])     # no failure is known to be j's
pair <- function(j) c(2*j - 1, 2*j)

# Best fit found from many starts, and the loss in log-likelihood when each component is removed.
# Removing component j is the limit of the full model as its hazard goes to zero, so a loss of
# (nearly) zero means the likelihood keeps its height out to an infinite scale: component j has no
# finite estimate. loss = Inf if some failure can only be component j's.
fit_global <- function(D, nstart = 12, extra = NULL) {
  m <- ncol(D$cand); s0 <- start_from_data(D); late <- max(D$t[D$delta])
  spikes <- sapply(1:m, function(j) { s0[pair(j)] <- c(20, 1.03*late); s0 })           # one component wears out late
  full <- best(fits(D, cbind(s0, jitter_starts(s0, nstart - 1), spikes, extra)))
  less <- lapply(1:m, function(j) if (!can_drop(D, j)) list(par = NULL, ll = -Inf) else {
    Dj <- drop_component(D, j); s <- start_from_data(Dj)
    best(fits(Dj, cbind(s, jitter_starts(s, nstart - 1), full$par[-pair(j)]))) })
  back <- lifted(less, late, m)                                                        # refit from each smaller model
  if (!is.null(back)) { b <- best(fits(D, back)); if (b$ll > full$ll) full <- b }
  ll_less <- sapply(less, `[[`, "ll"); ll <- max(full$ll, ll_less)
  list(par = full$par, ll = ll, loss = ll - ll_less, less = less, starts = cbind(s0, full$par, back), unbounded = unbounded(D))
}
lifted <- function(less, late, m) { ok <- which(sapply(less, function(z) !is.null(z$par))); if (!length(ok)) return(NULL)
  sapply(ok, function(j) { u <- numeric(2*m); u[pair(j)] <- c(3, 4*late); u[-pair(j)] <- less[[j]]$par; u }) }

# With no censored system the likelihood is infinite when the longest-lived system could have
# been killed by a component that no other failure needs: put a spike of hazard at its failure time.
unbounded <- function(D) { last <- which.max(D$t); D$delta[last] &&
  any(sapply(which(D$cand[last, ]), function(j) can_drop(list(cand = D$cand[-last, , drop = FALSE]), j))) }

# ---- Bootstrap intervals ---------------------------------------------------------------------

resample_counts <- function(n, B) matrix(replicate(B, tabulate(sample.int(n, n, TRUE), n)), n)

# BCa interval for each row of `tstar` (parameters x resamples), as boot::boot.ci(type = "bca")
# computes it: acceleration from a regression of the refits on the resampling frequencies.
# A row is NA when the bias correction or the acceleration is not finite, which boot reports as an error.
bca_intervals <- function(tstar, t0, W, level = 0.95) {
  X <- t(W)/nrow(W); X[, 1] <- 1; cf <- as.matrix(qr.coef(qr(X, tol = 1e-11), t(tstar)))
  L <- rbind(0, cf[-1, , drop = FALSE]); L <- sweep(L, 2, colMeans(L)); accel <- colSums(L^3)/(6*colSums(L^2)^1.5)
  z0 <- qnorm(rowMeans(tstar < t0)); za <- qnorm(c(1 - level, 1 + level)/2)
  t(sapply(seq_along(t0), function(i) if (!is.finite(z0[i]) || !is.finite(accel[i])) c(NA, NA) else
    order_statistic(tstar[i, ], pnorm(z0[i] + (z0[i] + za)/(1 - accel[i]*(z0[i] + za))))))
}
order_statistic <- function(x, alpha) {            # interpolated on the normal scale, as boot does
  x <- sort(x); R <- length(x); k <- trunc((R + 1)*alpha); inside <- k > 0 & k < R; out <- x[pmin(pmax(k, 1), R)]
  a <- qnorm(k[inside]/(R + 1)); b <- qnorm((k[inside] + 1)/(R + 1))
  out[inside] <- x[k[inside]] + (qnorm(alpha[inside]) - a)/(b - a)*(x[k[inside] + 1] - x[k[inside]]); out
}

# Three BCa intervals from the same resamples.
#   bca_2023   the 2023 recipe: raw parameters, at most 125 iterations, refits started at the estimate
#   bca_1start fits on log parameters run to convergence, refits still started only at the estimate
#   bca_2start the same, and every fit (of the data and of each resample) also starts from
#              start_from_data(D); the higher of the two likelihoods is kept
bootstrap_intervals <- function(D, est, B) {
  W <- resample_counts(length(D$t), B); s2 <- start_from_data(D)
  old <- fits(D, est$par, W, scale = est$par, maxit = 125, factr = 1e7); ok <- !old$error
  t0 <- fit_2023(D, est$par, 125)$par                                              # boot() refits the data too
  fit <- best(fits(D, cbind(est$par, s2))); one <- fits(D, fit$par, W, factr = 1e7); alt <- fits(D, s2, W, factr = 1e7)
  two <- one$par; higher <- alt$ll > one$ll; two[, higher] <- alt$par[, higher]
  list(bca_2023 = bca_intervals(old$par[, ok, drop = FALSE], t0, W[, ok, drop = FALSE]),
       bca_1start = exp(bca_intervals(log(one$par), log(fit$par), W)), bca_2start = exp(bca_intervals(log(two), log(fit$par), W)),
       refit_errors = sum(!ok), missed_2023 = mean(!ok | pmax(one$ll, alt$ll) > old$ll + 0.01), fit = fit, refits_2023 = old$par, refits_2start = two)
}

# ---- Profile-likelihood intervals ------------------------------------------------------------

# Highest log-likelihood with log parameter i held at x, over all the starts
profile_at <- function(D, i, x, starts) {
  starts <- as.matrix(starts); starts[i, ] <- exp(x); best(fits(D, starts, free = seq_len(nrow(starts)) != i, factr = 1e5))
}

# Values of each parameter that a likelihood-ratio test does not reject. If component j can be
# removed at a loss below the cutoff, then no upper limit exists for its scale, and none of
# either kind for its shape: this is decided by the refit without j, not by following a curve.
# Every other limit is found by following the profile out from the estimate, then challenged:
# beyond it, fits from fresh starts must stay below the cutoff, or the search goes on from there.
profile_intervals <- function(D, g, level = 0.95) {
  p <- length(g$par); cut <- qchisq(level, 1)/2; out <- matrix(NA_real_, p, 2); moved <- 0; higher <- 0; top <- g$par
  if (g$unbounded) return(list(ci = out, moved = 0, higher = 0))
  note <- function(f) if (f$ll - g$ll > higher) { higher <<- f$ll - g$ll; top <<- f$par }
  target <- g$ll - cut; beyond <- list(c(1.02, 1.5, 4, 30, 1000), c(1.02, 1.5, 3, 10, 50))
  for (i in 1:p) for (side in 1:2) {
    shape <- i %% 2 == 1; j <- (i + 1) %/% 2; sg <- c(-1, 1)[side]
    if (g$loss[j] < cut && (side == 2 || shape)) { out[i, side] <- if (side == 2) Inf else 0; next }
    a <- log(g$par[i]); at <- g$par
    for (round in 1:6) {
      step <- 0.1; open <- FALSE; fa <- cut
      repeat { b <- a + sg*step; f <- profile_at(D, i, b, at); note(f)
        if (f$ll < target) break
        a <- b; fa <- f$ll - target; at <- f$par; step <- 1.6*step; if (abs(b) > 40) { open <- TRUE; break } }
      if (open) { a <- sg*Inf; break }
      fb <- f$ll - target
      while (abs(b - a) > 1e-3) { w <- min(max(fa/(fa - fb), .1), .9); x <- a + w*(b - a); f <- profile_at(D, i, x, at)
        if (f$ll < target) { b <- x; fb <- f$ll - target } else { a <- x; fa <- f$ll - target; at <- f$par } }
      found <- FALSE
      for (r in rev(beyond[[1 + shape]])) { f <- profile_at(D, i, a + sg*log(r), g$starts); note(f)
        if (f$ll >= target) { a <- a + sg*log(r); at <- f$par; found <- TRUE; break } }
      if (!found) break
      moved <- moved + 1
    }
    out[i, side] <- exp(a)
  }
  list(ci = out, moved = moved, higher = higher, top = top)
}
# If the search meets a higher point than the best fit, start again from there.
fit_and_profile <- function(D, level = 0.95) { extra <- NULL
  for (round in 1:4) { g <- fit_global(D, extra = extra); pr <- profile_intervals(D, g, level); if (pr$higher < 1e-3) break; extra <- cbind(extra, pr$top) }
  list(fit = g, profile = pr, rounds = round) }

# Twice the loss of log-likelihood when parameter i is held at its true value. The interval should
# contain the truth exactly when this is below qchisq(level, 1); used to cross-check the limits.
lr_at_truth <- function(D, g, theta) sapply(seq_along(theta), function(i)
  2*(g$ll - profile_at(D, i, log(theta[i]), cbind(g$starts, theta))$ll))
