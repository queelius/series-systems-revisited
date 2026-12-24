/* Log-likelihood, score and fits for a series system of Weibull components with
 * right-censored lifetimes and masked causes of failure.
 *
 * System i is seen for time t[i]. If delta[i] is 1 it failed then, and the failed
 * component is one of those with cand[i, j] = 1. With u = (log k1, log l1, log k2, ...)
 *
 *   loglik = sum_i w[i] * { -sum_j H_ij + delta[i] * log( sum_{j in cand_i} k_j H_ij / t[i] ) },
 *   H_ij   = (t[i] / l_j)^k_j,
 *
 * and w[i] is a weight (1 for the data, a resampling count for a bootstrap refit).
 *
 * Fits call lbfgsb() from the R API, the routine behind optim(method = "L-BFGS-B").
 *   scale == NULL : fit on the log parameters u, inside a wide box.
 *   scale != NULL : fit on the raw parameters divided by `scale`, with lower bound 0.001.
 *                   This is what the 2023 code did through optim's `parscale`, and it
 *                   gives the same iterates. A value that is not finite ends the fit with
 *                   an error, as it does in optim().
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Applic.h>
#include <math.h>
#include <string.h>

#define MAXP 32                      /* at most 16 components */
#define GUARD 40.0                   /* beyond exp(40) the hazard is continued as a line */

typedef struct {
  int n, m;                          /* rows in use, components */
  double *lt, *w, *cand;             /* log t, weight, cand[j + m*i] as 0/1 */
  int *delta;
  const double *scale;               /* NULL for log parameters */
  const int *freepar; double u[MAXP];/* parameters held fixed stay at u */
  double g[MAXP];                    /* score at the last point tried */
  int failed;                        /* a value was not finite (raw scale only) */
} problem;

static double loglik(const problem *P, const double *u, double *g) {
  int m = P->m, guard = P->scale == NULL; double s = 0, k[MAXP], lk[MAXP], ll[MAXP];
  for (int j = 0; j < m; j++) { lk[j] = u[2*j]; ll[j] = u[2*j+1]; k[j] = exp(lk[j]); }
  if (g) memset(g, 0, 2*m*sizeof(double));
  for (int i = 0; i < P->n; i++) {
    double w = P->w[i], a[MAXP], H[MAXP], dH[MAXP], sumH = 0, S = 0; const double *c = P->cand + m*i;
    for (int j = 0; j < m; j++) {
      a[j] = k[j]*(P->lt[i] - ll[j]);                                   /* log H */
      if (guard && a[j] > GUARD) { dH[j] = exp(GUARD); H[j] = dH[j]*(1 + a[j] - GUARD); }
      else dH[j] = H[j] = exp(a[j]);
      sumH += H[j]; S += c[j]*k[j]*H[j];
    }
    s -= w*sumH;
    if (g) for (int j = 0; j < m; j++) { g[2*j] -= w*dH[j]*a[j]; g[2*j+1] += w*dH[j]*k[j]; }
    if (!P->delta[i]) continue;
    double r[MAXP];                                                     /* share of the hazard */
    if (S > 1e-280 || !guard) { s += w*(log(S) - P->lt[i]); for (int j = 0; j < m; j++) r[j] = c[j]*k[j]*H[j]/S; }
    else {                                                              /* underflow: work in logs */
      double top = -INFINITY, T = 0;
      for (int j = 0; j < m; j++) if (c[j] > 0 && lk[j] + a[j] > top) top = lk[j] + a[j];
      for (int j = 0; j < m; j++) { r[j] = c[j] > 0 ? exp(lk[j] + a[j] - top) : 0; T += r[j]; }
      for (int j = 0; j < m; j++) r[j] /= T;
      s += w*(top + log(T) - P->lt[i]);
    }
    if (g) for (int j = 0; j < m; j++) { g[2*j] += w*r[j]*(1 + a[j]); g[2*j+1] -= w*r[j]*k[j]; }
  }
  return s;
}

static void to_u(const problem *P, const double *x, double *u) {
  for (int i = 0, c = 0; i < 2*P->m; i++)
    u[i] = !P->freepar[i] ? P->u[i] : P->scale ? log(x[c++]*P->scale[i]) : x[c++];
}
static double negll(int n, double *x, void *ex) {
  problem *P = ex; double u[MAXP]; to_u(P, x, u);
  double s = loglik(P, u, P->g);
  if (!R_FINITE(s)) { P->failed = 1; return 1e300; }
  return -s;
}
/* lbfgsb() always asks for the gradient at the point where it just asked for the value */
static void neggr(int n, double *x, double *df, void *ex) {
  problem *P = ex;
  for (int i = 0, c = 0; i < 2*P->m; i++) if (P->freepar[i]) {
    df[c] = -P->g[i]*(P->scale ? 1/x[c] : 1); if (!R_FINITE(df[c])) df[c] = 0; c++; }
}

/* starts: raw parameters, one column per fit. W: weights, one column per fit (or one column
 * for all). Returns raw parameters, log-likelihood, optim's code (0 = converged, 1 = iteration
 * cap) and 1 if the fit met a value that is not finite. */
SEXP C_fit(SEXP t, SEXP delta, SEXP cand, SEXP W, SEXP starts, SEXP scale, SEXP freepar, SEXP maxit, SEXP factr) {
  int n = LENGTH(t), m = ncols(cand), p = 2*m, B = ncols(W), S = ncols(starts), R = B > S ? B : S;
  problem P; P.m = m; P.scale = isNull(scale) ? NULL : REAL(scale); P.freepar = LOGICAL(freepar);
  P.lt = (double*) R_alloc(n, sizeof(double)); P.w = (double*) R_alloc(n, sizeof(double));
  P.cand = (double*) R_alloc(n*m, sizeof(double)); P.delta = (int*) R_alloc(n, sizeof(int));
  SEXP out = PROTECT(allocMatrix(REALSXP, p + 3, R));
  for (int b = 0; b < R; b++) {
    R_CheckUserInterrupt();
    const double *w = REAL(W) + (R_xlen_t)(b % B)*n, *st = REAL(starts) + (R_xlen_t)(b % S)*p; double *o = REAL(out) + (R_xlen_t)b*(p + 3);
    P.n = 0;                                                            /* keep rows with weight */
    for (int i = 0; i < n; i++) if (w[i] > 0) { int r = P.n++; P.w[r] = w[i]; P.lt[r] = log(REAL(t)[i]);
      P.delta[r] = LOGICAL(delta)[i]; for (int j = 0; j < m; j++) P.cand[j + m*r] = P.delta[r] && LOGICAL(cand)[i + n*j]; }
    double x[MAXP], lo[MAXP], up[MAXP], u[MAXP], f = 0; int nbd[MAXP], q = 0, fail = 0, nf = 0, ng = 0; char msg[60];
    for (int i = 0; i < p; i++) { P.u[i] = log(st[i]); if (!P.freepar[i]) continue;
      if (P.scale) { x[q] = st[i]/P.scale[i]; lo[q] = 0.001/P.scale[i]; up[q] = 0; nbd[q] = 1; }
      else { lo[q] = log(1e-3); up[q] = i % 2 ? log(1e15) : log(1e3); nbd[q] = 2;
             x[q] = fmin(fmax(P.u[i], lo[q]), up[q]); }
      q++; }
    P.failed = 0;
    lbfgsb(q, 5, x, lo, up, nbd, &f, negll, neggr, &fail, &P, asReal(factr), 0.0, &nf, &ng, asInteger(maxit), msg, 0, 10);
    to_u(&P, x, u); for (int i = 0; i < p; i++) o[i] = exp(u[i]);
    o[p] = -f; o[p+1] = fail; o[p+2] = P.failed;
  }
  UNPROTECT(1); return out;
}

/* log-likelihood and score at theta = (k1, l1, k2, l2, ...), score in the raw parameters */
SEXP C_loglik(SEXP t, SEXP delta, SEXP cand, SEXP w, SEXP theta) {
  int n = LENGTH(t), m = ncols(cand); problem P; P.n = n; P.m = m; P.scale = REAL(theta); /* no guard */
  P.lt = (double*) R_alloc(n, sizeof(double)); P.w = REAL(w); P.cand = (double*) R_alloc(n*m, sizeof(double));
  P.delta = LOGICAL(delta); double u[MAXP], g[MAXP];
  for (int i = 0; i < n; i++) { P.lt[i] = log(REAL(t)[i]); for (int j = 0; j < m; j++) P.cand[j + m*i] = LOGICAL(delta)[i] && LOGICAL(cand)[i + n*j]; }
  for (int i = 0; i < 2*m; i++) u[i] = log(REAL(theta)[i]);
  SEXP out = PROTECT(allocVector(REALSXP, 1 + 2*m)); REAL(out)[0] = loglik(&P, u, g);
  for (int i = 0; i < 2*m; i++) REAL(out)[i+1] = g[i]/REAL(theta)[i];
  UNPROTECT(1); return out;
}
