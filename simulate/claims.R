# Small checks behind single items in ERRATA.md. Writes results/claims.csv. Takes about 15 seconds.

source("simulate/model.R"); theta <- theta_2023; k0 <- shapes(theta); l0 <- scales(theta); rows <- list()
add <- function(what, value, se = NA) { rows[[length(rows) + 1]] <<- data.frame(quantity = what, value = signif(value, 5), se = signif(se, 2)); cat(sprintf("%-95s %s %s\n", what, signif(value, 5), if (is.na(se)) "" else paste0("(se ", signif(se, 2), ")"))) }

# The circuit-board example: components 1 and 2 are always suspects together. Swapping them changes nothing.
set.seed(1); th <- c(1.26, 994, 1.60, 700, 1.13, 840); tau <- system_quantile(.825, th); D <- simulate_masked(400, 0, tau, th)
both <- D$cand[, 1] | D$cand[, 2]; D$cand[, 1:2] <- both
add("circuit board example: log-likelihood", loglik(th, D)); add("circuit board example: log-likelihood with components 1 and 2 swapped", loglik(th[c(3, 4, 1, 2, 5, 6)], D))

# The quantile function as printed in the appendix: the parentheses around the numerator are missing.
step <- function(t0, p = .825) t0 - sum((t0/l0)^k0) + log(1 - p)/sum(k0*t0^(k0 - 1)/l0^k0)
add("printed qwei_series: value after the first step from t = 1", step(1)); add("printed qwei_series: value after the second step", suppressWarnings(step(step(1))))

# Small-sample bias of the shapes with no masking and no censoring
for (n in c(90, 360)) { e <- t(sapply(1:1000, function(r) { set.seed(n*1e4 + r); fits(simulate_masked(n, 0, Inf, theta), theta)$par[, 1] })); rel <- rowMeans(t(t(e)/theta - 1)[, c(TRUE, FALSE)])
  add(sprintf("no masking, no censoring, n = %d: mean error of the shapes, percent", n), 100*mean(rel), 100*sd(rel)/sqrt(1000)) }

# Do censored systems push the estimates up? At the truth their average pull on log shape 1 is
# cancelled by that of the failed systems, as it must be for any likelihood.
set.seed(2); n <- 4e5; D <- simulate_masked(n, .215, system_quantile(.825, theta), theta); part <- function(i) list(t = D$t[i], delta = D$delta[i], cand = D$cand[i, ])
z <- sapply(list(!D$delta, D$delta), function(i) loglik_c(theta, part(i))[2]*k0[1]/n)
add("score for log shape 1 at the truth, per system: from censored systems", z[1]); add("score for log shape 1 at the truth, per system: from failed systems", z[2])

# Without censoring the likelihood can be infinite. Put a spike in the hazard of one component at the last failure time.
rate <- function(n, p, R) { set.seed(3); u <- replicate(R, unbounded(simulate_masked(n, p, Inf, theta))); c(mean(u), sd(u)/sqrt(R)) }
for (g in list(c(90, .215, 20000), c(30, .215, 4000), c(90, .4, 4000), c(90, .7, 4000))) { u <- rate(g[1], g[2], g[3]); add(sprintf("no censoring, n = %d, p = %g: share of data sets with an infinite likelihood", g[1], g[2]), u[1], u[2]) }
r <- 0; repeat { r <- r + 1; set.seed(r); D <- simulate_masked(90, .7, Inf, theta); if (unbounded(D)) break }
last <- which.max(D$t); j <- which(D$cand[last, ] & sapply(1:5, function(j) can_drop(list(cand = D$cand[-last, ]), j)))[1]
for (k in c(1e2, 1e4, 1e6)) { th <- theta; th[pair(j)] <- c(k, max(D$t)); add(sprintf("the same, one data set: log-likelihood with one shape set to %.0e", k), loglik_c(th, D)[1]) }

# Equal reliability does not mean equal shapes: shapes 1.2, 1.5, 2.0 with the scales balanced
spread <- function(k, l) { life <- l*gamma(1 + 1/k); h <- function(t, j) k[j]/t*(t/l[j])^k[j]*exp(-colSums(outer(1/l, t)^k)); share <- sapply(seq_along(k), function(j) integrate(h, 0, Inf, j = j)$value); c(max(life)/min(life), max(share)/min(share)) }
o <- optim(c(0, 0), function(z) max(log(spread(c(1.2, 1.5, 2), 900*exp(c(0, z))))))
b <- spread(k0, l0); s <- spread(c(1.2, 1.5, 2), 900*exp(c(0, o$par)))
add("base system: largest over smallest mean life", b[1]); add("base system: largest over smallest chance of being the cause", b[2])
add("shapes 1.2, 1.5, 2.0, balanced: largest over smallest mean life", s[1]); add("shapes 1.2, 1.5, 2.0, balanced: largest over smallest chance of being the cause", s[2])

# Masking that depends on which component failed breaks condition 2. Component 1 brings in 2 with
# chance 0.6 and 2 brings in 1 with chance 0.1; the same for 3 and 4; other pairs 0.215.
P <- matrix(.215, 5, 5); P[1, 2] <- P[3, 4] <- .6; P[2, 1] <- P[4, 3] <- .1; tau <- system_quantile(.825, theta)
e <- t(sapply(1:400, function(r) { set.seed(5e6 + r); n <- 500; life <- sapply(1:5, function(j) rweibull(n, k0[j], l0[j])); cause <- max.col(-life, "first"); t <- life[cbind(1:n, cause)]
  cand <- matrix(runif(5*n), n) < P[cause, ]; cand[cbind(1:n, cause)] <- TRUE; cand[t >= tau, ] <- FALSE; fits(list(t = pmin(t, tau), delta = t < tau, cand = cand), theta)$par[, 1] }))
ratio <- apply(e, 2, median)/theta
for (j in 1:4) add(sprintf("condition 2 broken, n = 500: median estimate of scale %d over the truth", j), ratio[2*j])
add("condition 2 broken, n = 500: largest departure of a median shape from the truth, percent", 100*max(abs(ratio[c(TRUE, FALSE)] - 1)))
write.csv(do.call(rbind, rows), "results/claims.csv", row.names = FALSE)
