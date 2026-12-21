/* fmle_fast.c -- the FMLE search of dose_sim_v2.R in C.
 *
 * The objective is .make_npll() line by line (same operations in the same
 * order, R's own distribution functions, long double accumulation as in R's
 * sum()), and the search is R's own Nelder-Mead (nmmin, the routine optim()
 * calls), so that the answer is the one estimate_fmle() gives.
 * Efficacy links: 1 logistic, 2 probit, 3 Cauchy, 4 complementary log-log;
 * toxicity links: the same four codes.  Anything else stays in R.
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Applic.h>
#include <math.h>
#include <stdlib.h>

#define MAXK 64
#define EPS 1e-12
#define TOP (1 - 1e-12)

typedef struct {
  int link, tox, K, k, same, np;
  const double *xd, *n1, *n2, *n3, *xk, *nk;
  int I[MAXK * MAXK], J[MAXK * MAXK];
  double D2[MAXK * MAXK];
  long evals;
} Prob;

static double effG(int link, double z) {
  switch (link) {
  case 1: return plogis(z, 0, 1, 1, 0);
  case 2: return pnorm(z, 0, 1, 1, 0);
  case 3: return pcauchy(z, 0, 1, 1, 0);
  default: return 1 - exp(-exp(z));
  }
}
static double effg(int link, double z) {
  switch (link) {
  case 1: { double p = plogis(z, 0, 1, 1, 0); return p * (1 - p); }
  case 2: return dnorm(z, 0, 1, 0);
  case 3: return dcauchy(z, 0, 1, 0);
  default: return z > 700 ? 0 : exp(z) * exp(-exp(z));
  }
}
static double effLogG(int link, double z) {
  switch (link) {
  case 1: return plogis(z, 0, 1, 1, 1);
  case 2: return pnorm(z, 0, 1, 1, 1);
  case 3: return pcauchy(z, 0, 1, 1, 1);
  default: return z < -30 ? z : log(-expm1(-exp(z)));
  }
}
static double effLogGc(int link, double z) {
  switch (link) {
  case 1: return plogis(z, 0, 1, 0, 1);
  case 2: return pnorm(z, 0, 1, 0, 1);
  case 3: return pcauchy(z, 0, 1, 0, 1);
  default: return -exp(z);
  }
}
static double effWinfo(int link, double z) {
  switch (link) {
  case 1: return plogis(z, 0, 1, 1, 0) * plogis(-z, 0, 1, 1, 0);
  case 2: return exp(2 * dnorm(z, 0, 1, 1) - pnorm(z, 0, 1, 1, 1) -
                     pnorm(z, 0, 1, 0, 1));
  case 3: return exp(2 * dcauchy(z, 0, 1, 1) - pcauchy(z, 0, 1, 1, 1) -
                     pcauchy(z, 0, 1, 0, 1));
  default: {
    double zz = z > 700 ? 700 : z;
    return exp(2 * zz - exp(zz) - (zz < -30 ? zz : log(-expm1(-exp(zz)))));
  }
  }
}

/* The toxicity links: the same expressions as TOX_LINKS in R */
static double toxF(int tox, double z) {
  switch (tox) {
  case 1: return plogis(z, 0, 1, 1, 0);
  case 2: return pnorm(z, 0, 1, 1, 0);
  case 3: return pcauchy(z, 0, 1, 1, 0);
  default: return -expm1(-exp(z));
  }
}
static double toxLogF(int tox, double z) {
  switch (tox) {
  case 1: return plogis(z, 0, 1, 1, 1);
  case 2: return pnorm(z, 0, 1, 1, 1);
  case 3: return pcauchy(z, 0, 1, 1, 1);
  default: return z < -30 ? z : log(-expm1(-exp(z)));
  }
}
static double toxLogFc(int tox, double z) {
  switch (tox) {
  case 1: return plogis(z, 0, 1, 0, 1);
  case 2: return pnorm(z, 0, 1, 0, 1);
  case 3: return pcauchy(z, 0, 1, 0, 1);
  default: return -exp(z > 700 ? 700 : z);
  }
}
static double toxf(int tox, double z, int lg) {       /* links 2, 3, 4 */
  if (tox == 2) return dnorm(z, 0, 1, lg);
  if (tox == 3) return dcauchy(z, 0, 1, lg);
  double zz = z > 700 ? 700 : z;
  return lg ? zz - exp(zz) : exp(zz - exp(zz));
}
/* .tox_weight() for a non-logistic link: f^2 / (F (1 - F)), exact in the tails */
static double toxWeight(int tox, double raw, double z) {
  double Fz = raw < EPS ? EPS : (raw > TOP ? TOP : raw);
  double f = toxf(tox, z, 0);
  if (raw < EPS || raw > TOP)
    return exp(2 * toxf(tox, z, 1) - toxLogF(tox, z) - toxLogFc(tox, z));
  return (f * f) / (Fz * (1 - Fz));
}

static double objective(int n, double *theta, void *ex) {
  Prob *P = (Prob *) ex;
  const int K = P->K, link = P->link;
  double z1[MAXK], z2[MAXK], Gr[MAXK], Fr[MAXK], G1[MAXK], Fz[MAXK];
  double lG[MAXK], l1G[MAXK], lH[MAXK], l1H[MAXK];
  int iG[MAXK], iF[MAXK];
  int nG = 0, nF = 0;
  P->evals++;
  for (int i = 0; i < K; i++) {
    z1[i] = theta[0] + theta[1] * P->xd[i];
    z2[i] = theta[2] + theta[3] * P->xd[i];
    Gr[i] = effG(link, z1[i]);
    Fr[i] = toxF(P->tox, z2[i]);
    G1[i] = Gr[i];
    if (Gr[i] < EPS) { G1[i] = EPS; iG[nG++] = i; }
    else if (Gr[i] > TOP) { G1[i] = TOP; iG[nG++] = i; }
    Fz[i] = Fr[i];
    if (Fr[i] < EPS) { Fz[i] = EPS; iF[nF++] = i; }
    else if (Fr[i] > TOP) { Fz[i] = TOP; iF[nF++] = i; }
    lG[i] = log(G1[i]); l1G[i] = log(1 - G1[i]);
    lH[i] = log(Fz[i]); l1H[i] = log(1 - Fz[i]);
  }
  for (int m = 0; m < nG; m++) {
    int i = iG[m]; lG[i] = effLogG(link, z1[i]); l1G[i] = effLogGc(link, z1[i]);
  }
  for (int m = 0; m < nF; m++) {
    int i = iF[m];
    lH[i] = toxLogF(P->tox, z2[i]); l1H[i] = toxLogFc(P->tox, z2[i]);
  }
  long double s = 0.0;
  for (int i = 0; i < K; i++) {
    if (P->n1[i] == 0) l1G[i] = 0;
    if (P->n2[i] == 0) lG[i] = 0;
    if (P->n1[i] + P->n2[i] == 0) l1H[i] = 0;
    if (P->n3[i] == 0) lH[i] = 0;
    double t = P->n1[i] * (l1G[i] + l1H[i]) + P->n2[i] * (lG[i] + l1H[i]) +
               P->n3[i] * lH[i];
    s += t;
  }
  double ll = (double) s;

  double *a1 = z1, *g1 = Gr;               /* penalty: at the design doses */
  const int k = P->k;
  double we[MAXK], wt[MAXK], a[MAXK], b[MAXK];
  int jG[MAXK], nJ = 0;
  double *Fp = Fr, *G1p = G1;
  double zz1[MAXK], zz2[MAXK], Gq[MAXK], Fq[MAXK], Gc[MAXK];
  (void) a1; (void) g1;
  if (!P->same) {
    for (int i = 0; i < k; i++) {
      zz1[i] = theta[0] + theta[1] * P->xk[i];
      zz2[i] = theta[2] + theta[3] * P->xk[i];
      Gq[i] = effG(link, zz1[i]);
      Fq[i] = toxF(P->tox, zz2[i]);
      double v = Gq[i];
      v = v < EPS ? EPS : v; v = v > TOP ? TOP : v;
      Gc[i] = v;
      if (Gq[i] < EPS || Gq[i] > TOP) jG[nJ++] = i;
    }
    Fp = Fq; G1p = Gc;
  } else {
    for (int m = 0; m < nG; m++) jG[nJ++] = iG[m];
  }
  const double *zd = P->same ? z1 : zz1;
  for (int i = 0; i < k; i++) {
    double gg = effg(link, zd[i]);
    we[i] = (1 - Fp[i]) * ((gg * gg) / (G1p[i] * (1 - G1p[i])));
  }
  for (int m = 0; m < nJ; m++) {
    int i = jG[m];
    we[i] = (1 - Fp[i]) * effWinfo(link, zd[i]);
  }
  const double *zt = P->same ? z2 : zz2;
  for (int i = 0; i < k; i++) {
    wt[i] = P->tox == 1 ? Fp[i] * (1 - Fp[i]) : toxWeight(P->tox, Fp[i], zt[i]);
    a[i] = P->nk[i] * we[i];
    b[i] = P->nk[i] * wt[i];
  }
  long double sa = 0.0, sb = 0.0;
  for (int p = 0; p < P->np; p++) {
    int I = P->I[p], J = P->J[p];
    sa += a[I] * a[J] * P->D2[p];
    sb += b[I] * b[J] * P->D2[p];
  }
  double v = -(ll + 0.5 * (log((double) sa) + log((double) sb)));
  return R_FINITE(v) ? v : 1e10;
}

typedef struct { double par[4]; double value; int conv; } Fit;

static Fit search(Prob *P, const double *start, int maxit, double reltol) {
  Fit f; double X[4], B[4]; int fail = 0, fncount = 0;
  for (int i = 0; i < 4; i++) B[i] = start[i];
  nmmin(4, B, X, &f.value, objective, &fail, R_NegInf, reltol, P,
        1.0, 0.5, 2.0, 0, &fncount, maxit);
  for (int i = 0; i < 4; i++) f.par[i] = X[i];
  f.conv = fail;
  return f;
}

/* fmle_fit(link, tox, xd, n1, n2, n3, xk, nk, init, starts (4 x S), maxit, reltol)
 * -> c(par[1:4], value, convergence, objective calls) */
SEXP fmle_fit(SEXP link, SEXP tox, SEXP xd, SEXP n1, SEXP n2, SEXP n3, SEXP xk, SEXP nk,
              SEXP init, SEXP starts, SEXP maxit, SEXP reltol) {
  Prob *P = (Prob *) malloc(sizeof(Prob));
  if (!P) error("out of memory");
  P->link = asInteger(link); P->tox = asInteger(tox); P->K = length(xd); P->k = length(xk);
  if (P->K > MAXK || P->k > MAXK) { free(P); error("too many doses"); }
  P->xd = REAL(xd); P->n1 = REAL(n1); P->n2 = REAL(n2); P->n3 = REAL(n3);
  P->xk = REAL(xk); P->nk = REAL(nk); P->evals = 0;
  P->same = (P->K == P->k);
  for (int i = 0; P->same && i < P->k; i++)
    if (P->xd[i] != P->xk[i]) P->same = 0;
  P->np = 0;
  for (int j = 0; j < P->k; j++)
    for (int i = 0; i < j; i++) {
      P->I[P->np] = i; P->J[P->np] = j;
      double d = P->xk[i] - P->xk[j];
      P->D2[P->np] = d * d; P->np++;
    }
  int mi = asInteger(maxit); double rt = asReal(reltol);
  int S = ncols(starts);
  Fit fit = search(P, REAL(init), mi, rt);
  for (int s = 0; s < S; s++) {
    const double *st = REAL(starts) + 4 * s;
    if (objective(4, (double *) st, P) >= 1e10) continue;
    Fit alt = search(P, st, mi, rt);
    if (alt.value < fit.value - 1e-5) fit = alt;
  }
  if (fit.conv != 0) {
    Fit again = search(P, fit.par, mi, rt);
    if (again.value <= fit.value) fit = again;
  }
  SEXP out = PROTECT(allocVector(REALSXP, 7));
  for (int i = 0; i < 4; i++) REAL(out)[i] = fit.par[i];
  REAL(out)[4] = fit.value; REAL(out)[5] = fit.conv; REAL(out)[6] = (double) P->evals;
  free(P);
  UNPROTECT(1);
  return out;
}
