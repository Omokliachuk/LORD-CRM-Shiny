# =============================================================================
# dose_sim_v2.R
# Unified MLE / FMLE Simulation Study for Phase I-II Dose-Finding
# =============================================================================
# Both estimators share:
#   - identical data-generation
#   - identical biological filter  (theta2 > 0, theta4 > 0)
#   - identical target-dose plug-in (MTD, OBD, MinED)
#   - identical OC summary & plots
#
# They differ only in the *estimation step*, isolated in two thin
# estimator functions: estimate_mle() and estimate_fmle().
# Pass method = "MLE" or method = "FMLE" to run_simulation().
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(doParallel)
  library(foreach)
  # Not used by the engine any more — .is_separated() replaced it. Kept
  # attached because it is the oracle _sep_check.R validates that function
  # against, and because dropping a dependency is a decision about what a
  # reader has to install to reproduce the paper, not a performance one.
  library(detectseparation)
})


# =============================================================================
# CONFIG — What counts as an estimate (paper Figure 3)
# =============================================================================
# ONE acceptance rule, applied identically to MLE and FMLE. A replicate is
# ASCERTAINED when all three of these hold:
#
#   1. the estimator returned a finite theta-hat
#      MLE : neither sub-model is separated (.is_separated(); equivalent to
#            detect_separation, which it replaced for speed)
#      FMLE: optim() converged to a finite maximiser
#   2. the estimate is biologically admissible: theta2 > 0 and theta4 > 0
#      (the sign constraints implied by the location-scale CR model)
#   3. all three plug-in target doses exist and every |target| <= the
#      stability limit
#
# The count of such replicates is N_Ascertained. It is the numerator of
# Figure 3's Pr(acceptable estimate), the denominator of every Mean / SD /
# Rel_Bias / RMSE, and the only such count the app reports — there is
# deliberately no second, looser definition to confuse it with.
#
# WHY ONE RULE. The author's scripts in Prev/ applied test 3 to MLE only: the
# equivalent block in Prev/FMLE-v1.1.R:98-100 is commented out, and carries a
# different threshold (40) from the active MLE one (30, Prev/MLE-v1.1.R:82).
# The earliest script has no such test at all. Both are introduced by the
# authors' own comment as a "stability check for outliers", never as an
# existence criterion — it became one only because it sits inside the function
# that writes the flag. An asymmetric screen also biases the headline
# comparison: the same flag conditions Figures 4 and 5, so screening one arm's
# tail and not the other's flatters that arm's RMSE. See outliers.md.
#
# WHAT TEST 3 ACTUALLY DOES. get_target_doses() solves MinED and OBD by
# uniroot() on fixed intervals, so both are structurally confined to [-15, 20]
# (or NA); MTD is the closed form (logit(Gamma) - theta3)/theta4 and is
# unbounded. Measured over 98,962 accepted replicates, MinED and OBD never once
# exceeded 30 and MTD reached 25,951 — so the cap fires on MTD alone, and 86%
# of what it removes has theta4 < 0.05. It is an indirect bound keeping the
# toxicity slope away from zero, where the plug-in MTD stops meaning anything.
#
# Default cap for the app's "Stability limit" input. The value actually applied
# is whatever run_simulation() is passed; this only seeds the box.
DEFAULT_STABILITY_LIM <- 30

# =============================================================================
# SECTION 0 — Link Functions & Contingent-Response Model Registry
# =============================================================================
# The toxicity probability is ALWAYS modelled with the logistic link
#   F(z) = e^z / (1 + e^z).
# The conditional efficacy probability G(z) is one of four links (paper M1-M4):
#   M1  Logistic                G(z) = e^z/(1+e^z)
#   M2  Probit                  G(z) = Phi(z)
#   M3  Exponential             G(z) = 1 - e^{-z},  z > 0   (else 0)
#   M4  Negative extreme value  G(z) = 1 - exp(-e^z)        (complementary log-log)
#   M3C Cauchy                  G(z) = 1/2 + atan(z)/pi     (a candidate to take
#                                                            the place of M3)
#
# Each registry entry supplies:
#   label     human-readable name
#   G, g      efficacy CDF and its density (g = dG/dz), needed for the score,
#             Firth penalty, and target-dose equations
#   glm_link  binomial() link name for the MLE efficacy fit, or NA when the
#             link is not a standard GLM family (M3) and optim must be used
#   z_lower   lower bound of the support of z for G (finite only for M3),
#             used to keep root-finding inside the valid domain

# --- Toxicity link (fixed: logistic) ----------------------------------------
F_tox <- function(z) plogis(z)                    # 1 / (1 + e^{-z})
f_tox <- function(z) { p <- plogis(z); p * (1 - p) }

# --- Efficacy model registry (M1-M4) ----------------------------------------
CR_MODELS <- list(
  M1 = list(
    label    = "Logistic",
    G        = function(z) plogis(z),
    g        = function(z) { p <- plogis(z); p * (1 - p) },
    glm_link = "logit",
    z_lower  = -Inf,
    logG     = function(z) plogis(z, log.p = TRUE),
    logGc    = function(z) plogis(z, lower.tail = FALSE, log.p = TRUE),
    winfo    = function(z) plogis(z) * plogis(-z)      # g^2 / (G (1 - G))
  ),
  M2 = list(
    label    = "Probit",
    G        = function(z) pnorm(z),
    g        = function(z) dnorm(z),
    glm_link = "probit",
    z_lower  = -Inf,
    logG     = function(z) pnorm(z, log.p = TRUE),
    logGc    = function(z) pnorm(z, lower.tail = FALSE, log.p = TRUE),
    winfo    = function(z) exp(2 * dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE) -
                                 pnorm(z, lower.tail = FALSE, log.p = TRUE))
  ),
  M3 = list(
    label    = "Exponential",
    G        = function(z) ifelse(z > 0, 1 - exp(-z), 0),
    g        = function(z) ifelse(z > 0, exp(-z),     0),
    glm_link = NA_character_,          # not a standard GLM family
    z_lower  = 0
  ),
  M4 = list(
    # Shortened from "Negative extreme value": this label is the facet strip in
    # every four-panel figure, and in a four-across grid the full name is wider
    # than the panel.
    label    = "Negative Extreme",
    G        = function(z) 1 - exp(-exp(z)),
    g        = function(z) ifelse(z > 700, 0, exp(z) * exp(-exp(z))),
    glm_link = "cloglog",
    z_lower  = -Inf,
    logG     = function(z) ifelse(z < -30, z, log(-expm1(-exp(z)))),
    logGc    = function(z) -exp(z),
    winfo    = function(z) {
      z <- pmin(z, 700)
      exp(2 * z - exp(z) - ifelse(z < -30, z, log(-expm1(-exp(z)))))
    }
  ),
  # The Cauchy distribution function. Its tails are polynomial, not
  # exponential: 1 - G(z) ~ 1/(pi z), so the neutrality probability falls, and
  # the efficacy probability rises, slowly with dose. R's binomial() calls the
  # matching link "cauchit". pcauchy() and dcauchy() are in stats, which a
  # parallel worker has.
  M3C = list(
    label    = "Cauchy",
    code     = "M3",           # what the paper calls it, on plots and in lists
    G        = function(z) stats::pcauchy(z),
    g        = function(z) stats::dcauchy(z),
    glm_link = "cauchit",
    z_lower  = -Inf,
    logG     = function(z) stats::pcauchy(z, log.p = TRUE),
    logGc    = function(z) stats::pcauchy(z, lower.tail = FALSE, log.p = TRUE),
    winfo    = function(z)                               # g^2 / (G (1 - G))
      exp(2 * stats::dcauchy(z, log = TRUE) - stats::pcauchy(z, log.p = TRUE) -
            stats::pcauchy(z, lower.tail = FALSE, log.p = TRUE))
  )
)

# --- The smoothed exponential link --------------------------------------------
# G(z) = 1 - (1 + e^{30z})^{-1/30}, a smooth version of M3 without its kink at
# z = 0. It is NOT the paper's M3: it is what the draft of Sections 5-7 computes
# with, and is passed as a model in its own right (model = M3_SMOOTH).
# Below z_search the curve is numerically zero, so no optimum is looked for
# there.
# G and the rest spell out log(1 + e^{30z}) themselves: they must run on a
# parallel worker that has nothing but base packages. logG, logGc and winfo are
# the exact tails, as for M1, M2 and M4: without them the likelihood floors
# probabilities at 1e-12, which G passes already at z = -0.82.
M3_SMOOTH <- list(
  label    = "Exponential",
  G        = function(z)
    -expm1(-(pmax.int(30 * z, 0) + log1p(exp(-abs(30 * z)))) / 30),
  g        = function(z)
    exp(30 * z - 31 / 30 * (pmax.int(30 * z, 0) + log1p(exp(-abs(30 * z))))),
  logG     = function(z) {
    u <- 30 * z
    ifelse(u < -30, u - log(30),          # G is e^u / 30 there
           log(-expm1(-(pmax.int(u, 0) + log1p(exp(-abs(u)))) / 30)))
  },
  logGc    = function(z) -(pmax.int(30 * z, 0) + log1p(exp(-abs(30 * z)))) / 30,
  winfo    = function(z) {                # g^2 / (G (1 - G))
    u  <- 30 * z
    L  <- pmax.int(u, 0) + log1p(exp(-abs(u)))
    lG <- ifelse(u < -30, u - log(30), log(-expm1(-L / 30)))
    exp(2 * (u - 31 / 30 * L) - lG + L / 30)
  },
  glm_link = NA_character_,
  z_lower  = -Inf,
  # the OBD can lie far down this tail when the efficacy slope is shallow
  z_search = -20
)

# The four links of the paper; the grids and plots default to these, not to
# every entry of the registry.
PAPER_MODEL_KEYS <- c("M1", "M2", "M3", "M4")

#' Resolve a model argument (registry key "M1".."M4", a label, or an already
#' resolved list) to a CR_MODELS entry. Defaults to M1 (logistic).
resolve_model <- function(model = "M1") {
  if (is.list(model) && !is.null(model$G)) return(model)
  if (is.character(model)) {
    if (model %in% names(CR_MODELS)) return(CR_MODELS[[model]])
    hit <- vapply(CR_MODELS, function(m) identical(m$label, model), logical(1))
    if (any(hit)) return(CR_MODELS[[which(hit)[1]]])
  }
  CR_MODELS[["M1"]]
}

#' A working model whose toxicity link is not the logistic one
#'
#' The entry carries the link in `tox`; without it every function below uses
#' F_tox, so "M1".."M4" mean what they always did.
with_tox_link <- function(model = "M1",
                          link = c("logit", "probit", "cauchit", "cloglog")) {
  link <- match.arg(link)
  m <- resolve_model(model)
  m$tox <- if (link != "logit") TOX_LINKS[[link]]
  m
}

# The toxicity links other than the logistic, named as in binomial(). The
# complementary log-log functions have no environment of their own, so that they
# travel to a parallel worker as they are.
TOX_LINKS <- list(
  probit  = list(link = "probit", F = stats::pnorm, f = stats::dnorm,
                 q = stats::qnorm),
  cauchit = list(link = "cauchit", F = stats::pcauchy, f = stats::dcauchy,
                 q = stats::qcauchy),
  cloglog = list(
    link = "cloglog",
    F = function(z, lower.tail = TRUE, log.p = FALSE) {
      if (!log.p) return(if (lower.tail) -expm1(-exp(z)) else exp(-exp(z)))
      if (!lower.tail) return(-exp(pmin.int(z, 700)))
      ifelse(z < -30, z, log(-expm1(-exp(z))))
    },
    f = function(z, log = FALSE) {
      z <- pmin.int(z, 700)
      if (log) z - exp(z) else exp(z - exp(z))
    },
    q = function(p) base::log(-log1p(-p))))
environment(TOX_LINKS$cloglog$F) <- baseenv()
environment(TOX_LINKS$cloglog$f) <- baseenv()
environment(TOX_LINKS$cloglog$q) <- baseenv()

# Toxicity probability, quantile, hazard f/(1-F) and per-observation
# information f^2/(F(1-F)) of a resolved model entry. The logistic branches
# keep the arithmetic the engine has always used.
.tox_p <- function(m, z) if (is.null(m$tox)) F_tox(z) else m$tox$F(z)
.tox_q <- function(m, p) if (is.null(m$tox)) log(p / (1 - p)) else m$tox$q(p)
.tox_h <- function(m, z) {
  if (is.null(m$tox)) return(F_tox(z))
  # cloglog: log f - log(1 - F) is z - e^z + e^z, which cancels to 0 from
  # z = 37 on; the hazard itself is e^z (capped before it overflows)
  if (identical(m$tox$link, "cloglog")) return(exp(pmin.int(z, 500)))
  exp(m$tox$f(z, log = TRUE) - m$tox$F(z, lower.tail = FALSE, log.p = TRUE))
}
.tox_weight <- function(m, z) {
  if (is.null(m$tox)) { Fz <- F_tox(z); return(Fz * (1 - Fz)) }
  raw <- m$tox$F(z)
  Fz  <- pmin.int(pmax.int(raw, 1e-12), 1 - 1e-12)
  w   <- m$tox$f(z)^2 / (Fz * (1 - Fz))
  i   <- which(raw < 1e-12 | raw > 1 - 1e-12)          # the floor would bias these
  w[i] <- exp(2 * m$tox$f(z[i], log = TRUE) - m$tox$F(z[i], log.p = TRUE) -
                m$tox$F(z[i], lower.tail = FALSE, log.p = TRUE))
  w
}


# =============================================================================
# SECTION 1 — Shared Analytical Helpers
# =============================================================================

#' Compute MTD, OBD, and MinED from a theta vector
#'
#' Toxicity is logistic; efficacy uses the link G supplied by `model`.
#'
#' @param theta  Numeric(4): (theta1, theta2, theta3, theta4)
#' @param Gamma  Toxicity threshold for MTD  (default 0.2)
#' @param Delta  Neutrality threshold for MinED (default 0.2)
#' @param model  CR efficacy model: "M1".."M4", a label, or a registry entry
#' @return Named numeric(3): MinED, OBD, MTD
get_target_doses <- function(theta, Gamma = 0.2, Delta = 0.2, model = "M1") {
  m  <- resolve_model(model)
  G  <- m$G; g <- m$g
  t1 <- theta[1]; t2 <- theta[2]; t3 <- theta[3]; t4 <- theta[4]

  # MTD: closed form of F^-1(Gamma) = t3 + t4*d
  mtd <- (.tox_q(m, Gamma) - t3) / t4

  # OBD: root of d/dd pi2(d) = 0.  The first-order condition is
  # g(z1)*t2 - G(z1)*h(z2)*t4 = 0 with h the toxicity hazard, which for the
  # logistic link is F itself.
  # For links with bounded support (M3) restrict the lower search bound to the
  # valid domain (z1 > z_lower) to avoid the flat g==0 region.
  lo <- -15
  z_floor <- if (is.null(m$z_search)) m$z_lower else m$z_search
  if (is.finite(z_floor) && t2 > 0) lo <- max(lo, (z_floor - t1) / t2 + 1e-6)
  slope <- function(d) {
    z1 <- t1 + t2 * d; z2 <- t3 + t4 * d
    g(z1) * t2 - G(z1) * .tox_h(m, z2) * t4
  }
  # A steep efficacy curve underflows at the lower bound: g and G are both 0
  # there, which is not a root. Start where they are still representable.
  if (isTRUE(t2 > 0) && isTRUE(slope(lo) == 0)) lo <- max(lo, (-35 - t1) / t2)
  obd <- tryCatch(uniroot(slope, interval = c(lo, 20))$root,
                  error = function(e) NA_real_)
  # pi2 can have two peaks (Cauchy tails), and then the root found above may be
  # the lower one or the trough between them, or there is no sign change to
  # find. The root is kept, to the last bit, whenever no dose on a grid beats it.
  # A highest value at either end of the range means no OBD inside it, as in
  # targets_from_truth().
  pi2 <- function(d) G(t1 + t2 * d) * (1 - .tox_p(m, t3 + t4 * d))
  if (all(is.finite(c(t1, t2, t3, t4))) && lo < 20) {
    xs <- seq(lo, 20, length.out = 1751)
    v  <- pi2(xs)
    i  <- which.max(v)
    if (length(i) == 1 && v[i] > 0 && !isTRUE(pi2(obd) >= v[i] - 1e-6))
      obd <- if (i == 1L || i == length(xs)) NA_real_ else
        stats::optimize(pi2, c(xs[i - 1L], xs[i + 1L]), maximum = TRUE,
                        tol = 1e-8)$maximum
  }

  # MinED: pi1(d) = (1 - G(z1)) * (1 - F(z2)) = Delta
  mined <- tryCatch(
    uniroot(function(d) {
      z1 <- t1 + t2 * d; z2 <- t3 + t4 * d
      (1 - G(z1)) * (1 - .tox_p(m, z2)) - Delta
    }, interval = c(-15, 20))$root,
    error = function(e) NA_real_
  )

  c(MinED = mined, OBD = obd, MTD = mtd)
}

#' Generate one replicate of trinomial dose-response data (vectorised)
#'
#' @param theta_true  True parameter vector length-4
#' @param x_k         Dose levels
#' @param n_k         Per-dose sample sizes
#' @param model       CR efficacy model: "M1".."M4", a label, or a registry entry
#' @param truth       Optional "cr_truth" (robustness.R). When given, the data
#'   are drawn from truth$probs(x_k) and theta_true and model are ignored.
#' @return data.frame with columns x, n1, n2, n3
generate_data <- function(theta_true, x_k, n_k, model = "M1", truth = NULL) {
  if (!is.null(truth)) {
    P      <- unname(truth$probs(x_k))
    counts <- mapply(function(i, n) rmultinom(1, n, P[i, ]), seq_along(x_k), n_k)
    return(data.frame(x = x_k, n1 = counts[1,], n2 = counts[2,], n3 = counts[3,]))
  }
  m  <- resolve_model(model)
  z1 <- theta_true[1] + theta_true[2] * x_k
  z2 <- theta_true[3] + theta_true[4] * x_k
  G  <- m$G(z1)                       # efficacy link (model-specific)
  H  <- .tox_p(m, z2)                 # toxicity link

  counts <- mapply(
    function(g, h, n) rmultinom(1, n, c((1-g)*(1-h), g*(1-h), h)),
    G, H, n_k
  )
  data.frame(x = x_k, n1 = counts[1,], n2 = counts[2,], n3 = counts[3,])
}

#' The acceptance rule, applied after estimation
#'
#' Tests 2 and 3 of the rule; the caller has already established test 1
#' (finiteness, via est$valid). Identical for MLE and FMLE — see the CONFIG
#' block at the top of this file for why the asymmetry was removed.
#'
#' @param theta_est  Estimated parameter vector
#' @param targets    Named numeric(3) from get_target_doses()
#' @param stability_limit  Absolute cap on target dose values. Inf disables the
#'   cap but NOT the missing-target test: a replicate whose MED or OBD could not
#'   be solved for has no plug-in estimate to contribute and is rejected either
#'   way, which is what keeps N_Ascertained a single number across all seven
#'   estimands.
#' @return TRUE if the replicate is ascertained
passes_filter <- function(theta_est, targets, stability_limit = Inf,
                          window = NULL) {
  filter_reason(theta_est, targets, stability_limit, window) == 0L
}

#' Which test of the acceptance rule a replicate failed
#'
#' Same arguments as passes_filter(). Code 1 (no finite estimate, or FMLE not
#' converged) is decided by the estimator, so it is never returned here.
#'
#' @return integer: 0 accepted, 2 a slope <= 0, 3 a target missing or beyond
#'   the stability limit. Slopes are tested first.
filter_reason <- function(theta_est, targets, stability_limit = Inf,
                          window = NULL) {
  if (theta_est[2] <= 0 || theta_est[4] <= 0)            return(2L)
  if (any(is.na(targets)))                               return(3L)
  # window = c(lower, upper): the log-dose range a target must fall in
  if (!is.null(window) &&
      any(targets < window[1] | targets > window[2]))     return(3L)
  if (is.finite(stability_limit) &&
      any(abs(targets) > stability_limit))               return(3L)
  0L
}


# =============================================================================
# SECTION 2 — Estimator-Specific Functions
# =============================================================================

# --- 2a. Firth penalty (FMLE only) ------------------------------------------

#' Log-determinant Firth penalty: 0.5 * log|I_eff| + 0.5 * log|I_tox|
#'
#' Efficacy information weight  w_e = (1 - F(z2)) * g(z1)^2 / (G(z1)(1-G(z1))),
#' toxicity information weight  w_t = f(z2) = F(z2)(1 - F(z2)).
#' For the logistic efficacy link this reduces to the original expression.
#' NOTE on pmin.int / pmax.int, here and in neg_penalized_ll() below.
#'
#' These two functions are the FMLE inner loop: Nelder-Mead makes ~285
#' objective evaluations per replicate, each of which clamps two or three
#' probability vectors away from 0 and 1. Base `pmin`/`pmax` open with
#' `list(...)` and a `vapply` over the arguments to decide whether the fast
#' internal applies; profiling put that preamble at ~44% of FMLE's total time,
#' more than the likelihood itself. `pmin.int`/`pmax.int` are the same
#' `.Internal` with the check skipped — identical results bit for bit, not an
#' approximation — and are safe here because every argument is a plain numeric
#' vector. Do not "simplify" them back.
# log determinant of the 2 x 2 information matrix sum_k a_k (1, x_k)(1, x_k)'.
# By Cauchy-Binet it is a sum of positive terms, so it stays right when the
# matrix is nearly singular. LU (determinant()) subtracts two nearly equal
# numbers there and returns rounding noise, which can be larger than the truth
# by hundreds of units on the log scale.
.logdet_info <- function(a, x) {
  k <- length(x)
  i <- rep.int(seq_len(k), k); j <- rep(seq_len(k), each = k)
  p <- i < j
  log(sum(a[i[p]] * a[j[p]] * (x[i[p]] - x[j[p]])^2))
}

calc_firth_penalty <- function(theta, x_k, n_k, model = "M1") {
  m   <- resolve_model(model)
  z1  <- theta[1] + theta[2] * x_k
  z2  <- theta[3] + theta[4] * x_k
  G1  <- pmin.int(pmax.int(m$G(z1), 1e-12), 1 - 1e-12)
  g1  <- m$g(z1)
  Fz  <- .tox_p(m, z2)
  w_e <- (1 - Fz) * (g1^2 / (G1 * (1 - G1)))
  if (!is.null(m$winfo)) {                             # exact where G was floored
    raw <- m$G(z1)
    i   <- which(raw < 1e-12 | raw > 1 - 1e-12)
    w_e[i] <- (1 - Fz[i]) * m$winfo(z1[i])
  }
  w_t <- .tox_weight(m, z2)
  0.5 * (.logdet_info(n_k * w_e, x_k) + .logdet_info(n_k * w_t, x_k))
}

#' Negative penalised log-likelihood (minimised by optim)
neg_penalized_ll <- function(theta, sim_data, x_k, n_k, model = "M1") {
  m       <- resolve_model(model)
  z1      <- theta[1] + theta[2] * sim_data$x
  z2      <- theta[3] + theta[4] * sim_data$x
  eps     <- 1e-12
  G1      <- pmin.int(pmax.int(m$G(z1), eps), 1 - eps)   # efficacy link (model-specific)
  Fz      <- pmin.int(pmax.int(.tox_p(m, z2), eps), 1 - eps) # toxicity link
  log_G   <- log(G1);   log_1_G <- log(1 - G1)
  log_H   <- log(Fz);   log_1_H <- log(1 - Fz)
  if (!is.null(m$logG)) {
    # The floor on G and F is replaced by their exact logs wherever it binds.
    # M3 has no logG: its likelihood keeps the floor.
    raw <- m$G(z1)
    i   <- which(raw < eps | raw > 1 - eps)
    log_G[i] <- m$logG(z1[i]); log_1_G[i] <- m$logGc(z1[i])
    raw <- .tox_p(m, z2)
    j   <- which(raw < eps | raw > 1 - eps)
    lF  <- if (is.null(m$tox)) stats::plogis else m$tox$F
    log_H[j]   <- lF(z2[j], log.p = TRUE)
    log_1_H[j] <- lF(z2[j], lower.tail = FALSE, log.p = TRUE)
    # 0 patients x log(0) contributes nothing
    log_1_G[sim_data$n1 == 0] <- 0; log_G[sim_data$n2 == 0] <- 0
    log_1_H[sim_data$n1 + sim_data$n2 == 0] <- 0; log_H[sim_data$n3 == 0] <- 0
  }
  ll <- sum(sim_data$n1 * (log_1_G + log_1_H) +
              sim_data$n2 * (log_G   + log_1_H) +
              sim_data$n3 *  log_H)
  v <- -(ll + calc_firth_penalty(theta, x_k, n_k, model))
  # a point where the data carry no information is the worst there is, but
  # optim() cannot start at an infinite value
  if (is.finite(v)) v else 1e10
}

#' neg_penalized_ll() for one dataset, as a function of theta alone
#'
#' Same numbers, value for value (a test holds the two together), a few times
#' faster: everything that does not depend on theta is worked out once, and G
#' and F are evaluated once per call instead of once for the likelihood and
#' once for the penalty. The search calls this thousands of times per trial.
.make_npll <- function(sim_data, x_k, n_k, model = "M1") {
  m    <- resolve_model(model)
  xd   <- sim_data$x
  n1   <- sim_data$n1; n2 <- sim_data$n2; n3 <- sim_data$n3
  same <- identical(as.numeric(xd), as.numeric(x_k))
  k    <- length(x_k)
  i    <- rep.int(seq_len(k), k); j <- rep(seq_len(k), each = k)
  I    <- i[i < j]; J <- j[i < j]
  D2   <- (x_k[I] - x_k[J])^2
  z1_0 <- n1 == 0; z2_0 <- n2 == 0; z3_0 <- n3 == 0; z12_0 <- n1 + n2 == 0
  G <- m$G; g <- m$g; logG <- m$logG; logGc <- m$logGc; winfo <- m$winfo
  logistic <- is.null(m$tox)
  pF   <- if (logistic) F_tox else m$tox$F
  lF   <- if (logistic) stats::plogis else m$tox$F
  eps  <- 1e-12; top <- 1 - 1e-12
  function(theta) {
    z1 <- theta[1] + theta[2] * xd
    z2 <- theta[3] + theta[4] * xd
    Gr <- G(z1); Fr <- pF(z2)
    G1 <- Gr; lo <- Gr < eps; hi <- Gr > top
    iG <- which(lo | hi)
    if (length(iG)) { G1[which(lo)] <- eps; G1[which(hi)] <- top }
    Fz <- Fr; lo <- Fr < eps; hi <- Fr > top
    iF <- which(lo | hi)
    if (length(iF)) { Fz[which(lo)] <- eps; Fz[which(hi)] <- top }
    log_G <- log(G1); log_1_G <- log(1 - G1)
    log_H <- log(Fz); log_1_H <- log(1 - Fz)
    if (!is.null(logG)) {
      if (length(iG)) { log_G[iG] <- logG(z1[iG]); log_1_G[iG] <- logGc(z1[iG]) }
      if (length(iF)) {
        log_H[iF]   <- lF(z2[iF], log.p = TRUE)
        log_1_H[iF] <- lF(z2[iF], lower.tail = FALSE, log.p = TRUE)
      }
      log_1_G[z1_0] <- 0; log_G[z2_0] <- 0
      log_1_H[z12_0] <- 0; log_H[z3_0] <- 0
    }
    ll <- sum(n1 * (log_1_G + log_1_H) + n2 * (log_G + log_1_H) + n3 * log_H)

    if (!same) {                                   # information at the design
      z1 <- theta[1] + theta[2] * x_k
      z2 <- theta[3] + theta[4] * x_k
      Gr <- G(z1); Fr <- pF(z2)
      G1 <- pmin.int(pmax.int(Gr, eps), top)
      iG <- which(Gr < eps | Gr > top)
    }
    g1  <- g(z1)
    w_e <- (1 - Fr) * (g1^2 / (G1 * (1 - G1)))
    if (!is.null(winfo) && length(iG)) w_e[iG] <- (1 - Fr[iG]) * winfo(z1[iG])
    w_t <- if (logistic) Fr * (1 - Fr) else .tox_weight(m, z2)
    a <- n_k * w_e; b <- n_k * w_t
    v <- -(ll + 0.5 * (log(sum(a[I] * a[J] * D2)) + log(sum(b[I] * b[J] * D2))))
    if (is.finite(v)) v else 1e10
  }
}

# --- 2b. Single-replicate estimator functions --------------------------------

#' Exact maximum likelihood for the M3 exponential efficacy link, the one link
#' that is not a standard GLM family.
#'
#' G(z) = 0 for z <= 0, so a dose with a responder needs z > 0: those theta have
#' likelihood zero and are returned as Inf. Flooring G at a small number instead
#' prices each such responder at a constant, and the search can then write off
#' every responder at the lowest dose. The exact log-likelihood is concave, so
#' the only job is to stay in the feasible set and not stall on a kink: start at
#' the constant fit (G = mean(y) at every dose, always feasible) and restart
#' Nelder-Mead until it stops improving.
fit_eff_optim <- function(y, x, G) {
  nll <- function(b) {
    p <- G(b[1] + b[2] * x)
    if (any(p[y == 1] <= 0)) return(Inf)
    p <- pmin.int(p, 1 - 1e-12)
    -sum(log(p[y == 1])) - sum(log1p(-p[y == 0]))
  }
  search <- function(start)
    optim(start, nll, method = "Nelder-Mead",
          control = list(maxit = 5000, reltol = 1e-12))

  best <- search(c(-log1p(-mean(y)), 0))
  for (i in 1:10) {
    again <- search(best$par)
    if (again$value > best$value - 1e-10) break
    best <- again
  }
  unname(best$par)
}

#' Is a one-covariate binary regression separated?
#'
#' TRUE means the logistic MLE has an infinite component, so it does not exist.
#' Takes the AGGREGATED counts rather than expanded individual observations:
#' `x` the distinct dose levels, `n0`/`n1` the number of 0- and 1-responses at
#' each.
#'
#' This replaces `glm(method = "detect_separation")`, which solves a general
#' p-dimensional linear-programming feasibility problem. Here p = 1 — a single
#' continuous covariate plus an intercept — and in one dimension separability
#' is just a threshold question:
#'
#'   infinite MLE  <=>  max{x : y = 0} <= min{x : y = 1}
#'                 or   max{x : y = 1} <= min{x : y = 0}
#'
#' A strict inequality is complete separation; equality is quasi-complete
#' (the two classes overlap at a single dose), which still sends the slope to
#' infinity and which `detect_separation` also flags. A degenerate all-0 or
#' all-1 response falls out of the same expression without a special case,
#' since one set is then empty and `max`/`min` return -Inf/+Inf.
#'
#' The LP is not wrong, only enormously oversized for this problem: it costs
#' ~6.4 ms against a few microseconds here, and it ran twice per replicate,
#' which was ~90% of estimate_mle()'s total time. `_sep_check.R` asserts the
#' two agree; at the time of writing it reports 0 mismatches in 48,000
#' comparisons spanning all four models and all four sample sizes, 34% of them
#' separated. Re-run it if the design, the dose grid, or the generating
#' mechanism changes — the closed form is exact for one covariate, but it is
#' only *equivalent to the oracle* as long as the model stays one-covariate.
.is_separated <- function(x, n0, n1) {
  x0 <- x[n0 > 0]
  x1 <- x[n1 > 0]
  if (!length(x0) || !length(x1)) return(TRUE)   # only one class observed
  max(x0) <= min(x1) || max(x1) <= min(x0)
}

#' MLE estimator for one replicate
#'
#' Fits two independent binary sub-models with a complete-separation pre-check.
#' Toxicity is logistic; efficacy uses the link implied by `model` (a GLM
#' family for M1/M2/M4, direct optim for M3). Separation is link-agnostic —
#' it implies non-existence of the MLE for any monotone link — so the logit
#' separation check is a valid existence oracle for all models.
#' Returns list(theta_est, valid); valid = FALSE means the replicate is
#' discarded before biological filtering.
estimate_mle <- function(sim_data, x_k, n_k, model = "M1") {
  m <- resolve_model(model)

  # Separation first, on the aggregated counts. Roughly a third of replicates
  # stop here, and they never pay for the expansion to individual observations
  # below — which is why this precedes it rather than reusing y_tox/x_tox.
  if (.is_separated(sim_data$x, sim_data$n1 + sim_data$n2, sim_data$n3) ||
      .is_separated(sim_data$x, sim_data$n1, sim_data$n2))
    return(list(theta_est = NULL, valid = FALSE))

  # Expand aggregated counts to individual observations
  y_tox <- rep(c(0L, 1L), c(sum(sim_data$n1 + sim_data$n2), sum(sim_data$n3)))
  x_tox <- c(rep(sim_data$x, sim_data$n1 + sim_data$n2),
             rep(sim_data$x, sim_data$n3))

  y_eff <- rep(c(0L, 1L), c(sum(sim_data$n1), sum(sim_data$n2)))
  x_eff <- c(rep(sim_data$x, sim_data$n1),
             rep(sim_data$x, sim_data$n2))

  # Toxicity sub-model: logistic unless the model says otherwise
  tox_link <- if (is.null(m$tox)) "logit" else m$tox$link
  est_tox <- .fit_binary(y_tox, x_tox, tox_link)

  # Efficacy sub-model: link-specific
  est_eff <- if (!is.na(m$glm_link)) {
    .fit_binary(y_eff, x_eff, m$glm_link)
  } else {
    fit_eff_optim(y_eff, x_eff, m$G)          # M3 exponential
  }

  if (is.null(est_tox) || is.null(est_eff))
    return(list(theta_est = NULL, valid = FALSE))

  list(theta_est = c(est_eff[1], est_eff[2], est_tox[1], est_tox[2]),
       valid = TRUE)
}

# Coefficients of one binary regression. The Cauchy likelihood is not
# log-concave: glm can end without converging, or report convergence on a lower
# peak. So a Cauchy fit is always checked by maximising the likelihood directly
# from several starts, and so is any other fit that did not converge. A converged
# glm fit that nothing beats is returned as it is. NULL when there is neither such
# a fit nor a stationary point, so there is no estimate.
.fit_binary <- function(y, x, link) {
  fit <- suppressWarnings(glm(y ~ x, family = binomial(link)))
  if (fit$converged && link != "cauchit") return(unname(coef(fit)))
  logp <- function(e, up) switch(link,
    logit   = plogis(e, lower.tail = !up, log.p = TRUE),
    probit  = pnorm(e,  lower.tail = !up, log.p = TRUE),
    cauchit = pcauchy(e, lower.tail = !up, log.p = TRUE),
    cloglog = if (up) -exp(e) else log(-expm1(-exp(e))))
  nll <- function(b) {
    v <- -sum(logp(b[1] + b[2] * x[y == 1], FALSE)) -
          sum(logp(b[1] + b[2] * x[y == 0], TRUE))
    if (is.finite(v)) v else 1e10
  }
  best <- NULL
  for (start in list(unname(coef(fit)), c(0, 0), c(0, 0.5), c(-1, 1),
                     c(-6, 2), c(-2, 3), c(1, -0.5))) {
    if (!all(is.finite(start)) || nll(start) >= 1e10) next
    o <- optim(start, nll, control = list(maxit = 2000, reltol = 1e-8))
    if (is.null(best) || o$value < best$value) best <- o
  }
  if (fit$converged && all(is.finite(coef(fit))) &&
      (is.null(best) || best$value > nll(unname(coef(fit))) - 1e-6))
    return(unname(coef(fit)))
  if (is.null(best)) return(NULL)
  for (i in 1:2)
    best <- optim(best$par, nll, control = list(maxit = 5000, reltol = 1e-14))
  slope <- vapply(1:2, function(k) {
    h <- 1e-6 * max(1, abs(best$par[k]))
    u <- replace(c(0, 0), k, h)
    (nll(best$par + u) - nll(best$par - u)) / (2 * h)
  }, numeric(1))
  if (max(abs(slope)) > 1e-2) return(NULL)
  best$par
}

# --- starting points for the FMLE ---------------------------------------------
#
# The penalised likelihood of the four parameters can have several maxima, and
# a local search finds the one near its start. Besides the nominal value and two
# flat curves, the search therefore starts from a regression fit to the data and
# from the best points of two fixed lattices of curves. Neither lattice knows
# the nominal value.

# the linear predictor at which a working efficacy curve equals p
.eff_q <- function(m, p) switch(if (is.na(m$glm_link)) "exp" else m$glm_link,
  exp = -log1p(-p), logit = stats::qlogis(p), probit = stats::qnorm(p),
  cloglog = log(-log1p(-p)), cauchit = stats::qcauchy(p))

# Two sets of candidate (theta1..theta4), one row each:
#   slope  efficacy anchored at the lowest dose, toxicity at the highest, over
#          a range of slopes, so that flat and very steep curves are both in it
#   level  both curves through two probabilities, at the two end doses
.search_lattices <- function(x, m) {
  a <- min(x); b <- max(x)
  cross <- function(E, Tx) cbind(E[rep(seq_len(nrow(E)), nrow(Tx)), ],
                                 Tx[rep(seq_len(nrow(Tx)), each = nrow(E)), ])
  e  <- expand.grid(z = .eff_q(m, c(.05, .2, .4, .6, .8)),
                    s = c(-.3, .1, .25, .5, 1, 2))
  tx <- expand.grid(z = .tox_q(m, c(.03, .1, .25, .45, .75)),
                    s = c(-.3, .15, .4, .9, 1.4, 2.2, 3.5))
  slope <- cross(cbind(e$z - e$s * a, e$s), cbind(tx$z - tx$s * b, tx$s))
  line <- function(q1, q2) cbind((q1 * b - q2 * a) / (b - a), (q2 - q1) / (b - a))
  e  <- expand.grid(p1 = c(.03, .15, .35, .6), p2 = c(.5, .75, .9, .99))
  tx <- expand.grid(p1 = c(.002, .02, .08), p2 = c(.05, .15, .35, .65, .93))
  level <- cross(line(.eff_q(m, e$p1), .eff_q(m, e$p2)),
                 line(.tox_q(m, tx$p1), .tox_q(m, tx$p2)))
  list(slope = unname(slope), level = unname(level))
}

# neg_penalized_ll() of every row of P at once, with probabilities floored.
# Only used to rank starting points.
.screen_values <- function(P, sim_data, x_k, n_k, m) {
  inside <- function(p) { p[p < 1e-12] <- 1e-12; p[p > 1 - 1e-12] <- 1 - 1e-12; p }
  eta <- function(i, x) P[, i] + outer(P[, i + 1], x)
  dim_as <- function(v, like) { dim(v) <- dim(like); v }
  z1 <- eta(1, sim_data$x); z2 <- eta(3, sim_data$x)
  G  <- inside(dim_as(m$G(z1), z1))
  Fz <- inside(dim_as(.tox_p(m, z2), z2))
  ll <- drop(log(1 - G) %*% sim_data$n1 + log(G) %*% sim_data$n2 +
               log(1 - Fz) %*% (sim_data$n1 + sim_data$n2) +
               log(Fz) %*% sim_data$n3)
  z1 <- eta(1, x_k); z2 <- eta(3, x_k)
  G  <- inside(dim_as(m$G(z1), z1))
  g  <- dim_as(m$g(z1), z1)
  Fz <- dim_as(.tox_p(m, z2), z2)
  we <- (1 - Fz) * g^2 / (G * (1 - G))
  wt <- dim_as(.tox_weight(m, z2), z2)
  k  <- length(x_k); de <- 0; dt <- 0
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    d  <- n_k[i] * n_k[j] * (x_k[i] - x_k[j])^2
    de <- de + d * we[, i] * we[, j]
    dt <- dt + d * wt[, i] * wt[, j]
  }
  v <- -(ll + 0.5 * (log(de) + log(dt)))
  v[!is.finite(v)] <- 1e10
  v
}

# The starting points tried after theta_init
.search_starts <- function(sim_data, x_k, n_k, theta_init, m) {
  # flat curve through the observed toxicity rate, and flat in both curves
  qt <- .tox_q(m, (sum(sim_data$n3) + 0.5) / (sum(n_k) + 1))
  re <- (sum(sim_data$n2) + 0.5) / (sum(sim_data$n1 + sim_data$n2) + 1)
  starts <- list(c(theta_init[1:2], qt, 0), c(.eff_q(m, re), 0, qt, 0))
  # a binary regression for each curve, half a patient added to every cell
  fit <- function(yes, no, link) {
    b <- suppressWarnings(stats::glm.fit(
      cbind(1, sim_data$x), cbind(yes + 0.5, no + 0.5),
      family = stats::binomial(link))$coefficients)
    b <- unname(b); b[!is.finite(b)] <- 0; b
  }
  starts <- c(starts, list(c(
    fit(sim_data$n2, sim_data$n1,
        if (is.na(m$glm_link)) "cloglog" else m$glm_link),
    fit(sim_data$n3, sim_data$n1 + sim_data$n2,
        if (is.null(m$tox)) "logit" else m$tox$link))))
  L <- .search_lattices(x_k, m)
  take <- c(slope = 6L, level = 3L)
  for (name in names(take)) {
    best <- order(.screen_values(L[[name]], sim_data, x_k, n_k, m))
    starts <- c(starts, lapply(best[seq_len(take[[name]])],
                               function(i) L[[name]][i, ]))
  }
  starts
}

# --- the search in C -------------------------------------------------------------
# native/fmle_fast.c is the objective of .make_npll() and the search of
# estimate_fmle() in C, with R's own Nelder-Mead (nmmin) and distribution
# functions: the answer is the one the R code gives, value for value, about
# ten times faster. It is built with R CMD SHLIB when first needed. Where it
# cannot be built, or for a link it does not know (the exact exponential, a
# probit toxicity link), estimate_fmle() searches in R as before.
# options(lord.native = <folder of fmle_fast.c>); options(lord.fast = FALSE) or
# the environment variable LORD_FAST=0 turns it off.
.FAST <- new.env()
.FAST_LINKS <- c("logit", "probit", "cauchit", "cloglog")   # codes 1-4 in C

# Builds and loads the library. TRUE if the C search can be used; otherwise says
# why, once, and the R search is used.
fast_load <- function(dir = getOption("lord.native", "native")) {
  if (isFALSE(getOption("lord.fast")) || identical(Sys.getenv("LORD_FAST"), "0"))
    return(FALSE)
  if (is.loaded("fmle_fit", PACKAGE = "fmle_fast")) return(TRUE)
  no <- function(why) {
    if (is.null(.FAST$said)) {
      .FAST$said <- TRUE
      message("The C search is not used (", why, "); the R search gives the ",
              "same numbers, more slowly.")
    }
    FALSE
  }
  src <- file.path(dir, "fmle_fast.c")
  if (!file.exists(src)) return(no(paste("no", src)))
  lib <- file.path(dir, paste0("fmle_fast", .Platform$dynlib.ext))
  if (!file.exists(lib) || file.mtime(lib) < file.mtime(src)) {
    old <- setwd(dir); on.exit(setwd(old), add = TRUE)
    status <- tryCatch(suppressWarnings(
      tools::Rcmd(c("SHLIB", "fmle_fast.c"), stdout = FALSE, stderr = FALSE)),
      error = function(e) -1L)
    setwd(old)
    if (!identical(status, 0L) || !file.exists(lib))
      return(no("it could not be built: is a C compiler installed?"))
  }
  ok <- tryCatch({ dyn.load(normalizePath(lib)); TRUE }, error = function(e) FALSE)
  if (!ok) return(no("it could not be loaded"))
  .FAST$lib <- normalizePath(lib)
  TRUE
}

.fast_link <- function(m)
  if (is.na(m$glm_link) || is.null(m$logG) || isTRUE(is.finite(m$z_lower)) ||
      is.na(.fast_tox(m)))
    NA_integer_ else match(m$glm_link, .FAST_LINKS)

# the toxicity link, coded as the efficacy links are; NA anything else
.fast_tox <- function(m) {
  if (is.null(m$tox)) return(1L)
  match(m$tox$link, .FAST_LINKS)
}

# estimate_fmle() with the search in C: same starting points, same search
.estimate_fmle_native <- function(sim_data, x_k, n_k, theta_init, m, link) {
  starts <- do.call(cbind, .search_starts_fast(sim_data, x_k, n_k, theta_init, m))
  r <- .Call("fmle_fit", as.integer(link), .fast_tox(m), as.numeric(sim_data$x),
             as.numeric(sim_data$n1), as.numeric(sim_data$n2),
             as.numeric(sim_data$n3), as.numeric(x_k), as.numeric(n_k),
             as.numeric(theta_init), starts, 2000L, 1e-8, PACKAGE = "fmle_fast")
  list(theta_est = r[1:4],
       valid = all(is.finite(r[1:4])) && r[6] == 0 && r[5] < 1e10)
}

# --- starting points, with what does not depend on the data kept ----------------
# .screen_values() evaluates the two lattices of curves at the design doses for
# every dataset. The curves and the design do not change between datasets, so
# their link values, logs and information weights are worked out once per
# (link, design); what is left per dataset is the same sums, in the same order,
# over the same numbers: the result is the one .screen_values() gives.
.LATTICE_CACHE <- new.env()

.lattice_cache <- function(x_k, m) {
  key <- paste(m$label, m$glm_link, if (is.null(m$tox)) "logit" else m$tox$link,
               paste(format(x_k, digits = 17), collapse = ","))
  hit <- .LATTICE_CACHE[[key]]
  if (!is.null(hit)) return(hit)
  inside <- function(p) { p[p < 1e-12] <- 1e-12; p[p > 1 - 1e-12] <- 1 - 1e-12; p }
  dim_as <- function(v, like) { dim(v) <- dim(like); v }
  L <- .search_lattices(x_k, m)
  k <- length(x_k)
  prep <- function(P) {
    eta <- function(i, x) P[, i] + outer(P[, i + 1], x)
    z1 <- eta(1, x_k); z2 <- eta(3, x_k)
    G  <- inside(dim_as(m$G(z1), z1)); Fz <- inside(dim_as(.tox_p(m, z2), z2))
    z1 <- eta(1, x_k); z2 <- eta(3, x_k)
    G2 <- inside(dim_as(m$G(z1), z1)); g <- dim_as(m$g(z1), z1)
    F2 <- dim_as(.tox_p(m, z2), z2)
    list(P = P, lA = log(1 - G), lB = log(G), lC = log(1 - Fz), lD = log(Fz),
         we = (1 - F2) * g^2 / (G2 * (1 - G2)),
         wt = dim_as(.tox_weight(m, z2), z2))
  }
  out <- lapply(L, prep)
  .LATTICE_CACHE[[key]] <- out
  out
}

.screen_values_cached <- function(C, sim_data, n_k, x_k) {
  ll <- drop(C$lA %*% sim_data$n1 + C$lB %*% sim_data$n2 +
               C$lC %*% (sim_data$n1 + sim_data$n2) + C$lD %*% sim_data$n3)
  k <- length(x_k); de <- 0; dt <- 0
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    d  <- n_k[i] * n_k[j] * (x_k[i] - x_k[j])^2
    de <- de + d * C$we[, i] * C$we[, j]
    dt <- dt + d * C$wt[, i] * C$wt[, j]
  }
  v <- -(ll + 0.5 * (log(de) + log(dt)))
  v[!is.finite(v)] <- 1e10
  v
}

# .search_starts() with the cached screening; the same list, value for value
.search_starts_fast <- function(sim_data, x_k, n_k, theta_init, m) {
  if (!identical(as.numeric(sim_data$x), as.numeric(x_k)))
    return(.search_starts(sim_data, x_k, n_k, theta_init, m))
  qt <- .tox_q(m, (sum(sim_data$n3) + 0.5) / (sum(n_k) + 1))
  re <- (sum(sim_data$n2) + 0.5) / (sum(sim_data$n1 + sim_data$n2) + 1)
  starts <- list(c(theta_init[1:2], qt, 0), c(.eff_q(m, re), 0, qt, 0))
  fit <- function(yes, no, link) {
    b <- suppressWarnings(stats::glm.fit(
      cbind(1, sim_data$x), cbind(yes + 0.5, no + 0.5),
      family = stats::binomial(link))$coefficients)
    b <- unname(b); b[!is.finite(b)] <- 0; b
  }
  starts <- c(starts, list(c(
    fit(sim_data$n2, sim_data$n1,
        if (is.na(m$glm_link)) "cloglog" else m$glm_link),
    fit(sim_data$n3, sim_data$n1 + sim_data$n2,
        if (is.null(m$tox)) "logit" else m$tox$link))))
  L <- .lattice_cache(x_k, m)
  take <- c(slope = 6L, level = 3L)
  for (name in names(take)) {
    best <- order(.screen_values_cached(L[[name]], sim_data, n_k, x_k))
    starts <- c(starts, lapply(best[seq_len(take[[name]])],
                               function(i) L[[name]]$P[i, ]))
  }
  starts
}

#' FMLE estimator for one replicate
#'
#' Jointly optimises the Firth-penalised log-likelihood over all four
#' parameters using Nelder-Mead, under the efficacy link implied by `model`.
#'
#' The penalised likelihood can have several maxima (the negative extreme value
#' link, and a probit toxicity link, whose maximum can be a very steep curve),
#' so the search is run from theta_init and from the points of .search_starts()
#' and the highest is returned. theta_init wins ties.
#'
#' The exception is the exact exponential link (a threshold model): when nobody
#' responds at the lowest dose its penalised likelihood has no finite maximum,
#' so it is searched from theta_init alone, as before. M3_SMOOTH is bounded and
#' is searched like the others.
#'
#' Returns list(theta_est, valid). `valid` is a real test, not a constant:
#' Firth's penalty is usually described as guaranteeing a finite maximiser, but
#' that is a theorem about logistic regression (Heinze & Schemper, 2002), while
#' this is a joint four-parameter penalised likelihood and Nelder-Mead is a
#' local search with a finite iteration cap.
estimate_fmle <- function(sim_data, x_k, n_k, theta_init, model = "M1",
                          native = TRUE) {
  m   <- resolve_model(model)
  if (native && is.loaded("fmle_fit", PACKAGE = "fmle_fast") &&
      !is.na(link <- .fast_link(m)))
    return(.estimate_fmle_native(sim_data, x_k, n_k, theta_init, m, link))
  nll <- .make_npll(sim_data, x_k, n_k, m)
  search <- function(start) optim(
    par = start, fn = nll, method = "Nelder-Mead",
    control = list(maxit = 2000, reltol = 1e-8))
  fit <- search(theta_init)
  threshold <- isTRUE(is.finite(m$z_lower))
  if (!threshold) {
    # another maximum counts only if it is higher by more than search noise
    for (s in .search_starts(sim_data, x_k, n_k, theta_init, m)) {
      if (nll(s) >= 1e10) next                    # optim() cannot start there
      alt <- search(s)
      if (alt$value < fit$value - 1e-5) fit <- alt
    }
    if (fit$convergence != 0) {                   # ran out of iterations
      again <- search(fit$par)
      if (again$value <= fit$value) fit <- again
    }
  } else if (!is.null(m$tox)) {
    qt  <- .tox_q(m, (sum(sim_data$n3) + 0.5) / (sum(n_k) + 1))
    alt <- search(c(theta_init[1:2], qt, 0))
    if (alt$value < fit$value - 1e-5) fit <- alt
  }
  list(theta_est = fit$par,
       # 1e10 marks "no finite value": a simplex that only saw it has not moved
      valid     = all(is.finite(fit$par)) && fit$convergence == 0 &&
                  fit$value < 1e10)
}


# =============================================================================
# SECTION 3 — Unified Simulation Engine
# =============================================================================

#' Pre-generate all Monte Carlo replicate datasets for a simulation study
#'
#' All randomness in this engine is confined to this one step (the
#' estimators themselves — glm() and Nelder-Mead optim() — are deterministic
#' given the data). Generating every replicate's data up front, sequentially,
#' in the calling (master) process under a single `set.seed(seed)` call makes
#' the simulation fully reproducible *independent of the parallel backend*:
#' the result no longer depends on the number of workers, chunk size, or
#' `%dopar%` scheduling, because no randomness is drawn on the workers.
#'
#' It also enables a *paired* comparison between estimation methods: calling
#' this once and passing the same result to run_simulation() for both "MLE"
#' and "FMLE" guarantees both methods see byte-identical simulated datasets
#' at every replicate and every n, so any difference in results reflects only
#' the estimator, not sampling variability in the underlying data.
#'
#' @param N_sim       Number of replicates per n
#' @param n_sizes     Vector of total sample sizes to evaluate
#' @param x_k         Dose levels
#' @param rho_k       Allocation proportions (must sum to 1)
#' @param theta_true  True parameter vector length-4
#' @param model       CR efficacy model: "M1".."M4" (default "M1" logistic)
#' @param seed        RNG seed. With a seed the caller's random state is left as
#'   it was; NULL draws from, and advances, the caller's own stream.
#' @param progress_callback Optional function(n_done, n_val) called every
#'   `progress_chunk` replicates with the count just generated and the sample
#'   size being generated for. Mirrors run_simulation()'s callback so a caller
#'   can drive one bar across both phases; generation happens here in the
#'   master process, so without it a large N_sim looks like a hang.
#' @param progress_chunk Replicates per callback (default 100). Does not affect
#'   results — only how often progress is reported.
#' @param stream Optional whole number. Sets of trials with the same seed and
#'   different stream numbers use separate L'Ecuyer-CMRG streams; NULL (the
#'   default) keeps the Mersenne-Twister stream of the seed.
#' @param truth Optional "cr_truth"; passed to generate_data(), where it
#'   replaces theta_true and model as the data-generating mechanism.
#' @return A list, one element per n_sizes value (named by n as character),
#'         each a list of N_sim data.frames as returned by generate_data();
#'         each element carries an "n_k" attribute (the per-dose sample sizes
#'         used to generate it).
pregenerate_datasets <- function(N_sim, n_sizes, x_k, rho_k, theta_true,
                                 model = "M1", seed = NULL,
                                 progress_callback = NULL,
                                 progress_chunk = 100, truth = NULL,
                                 allocation = c("fixed", "random"),
                                 stream = NULL) {
  allocation <- match.arg(allocation)
  if (!is.null(stream) && is.null(seed)) stop("a stream number needs a seed")
  # The generator is named, so the seed alone fixes the data; the caller's
  # random state is restored on exit. One stream per call, drawn in sequence:
  # no two trials, and no two sample sizes, share a draw.
  if (!is.null(seed)) {
    restore <- .seed_rng(seed, stream)
    on.exit(restore(), add = TRUE)
  }
  if (allocation == "random") {
    probs <- if (!is.null(truth)) unname(truth$probs(x_k)) else {
      m <- resolve_model(model)
      G <- m$G(theta_true[1] + theta_true[2] * x_k)
      H <- .tox_p(m, theta_true[3] + theta_true[4] * x_k)
      cbind((1 - G) * (1 - H), G * (1 - H), H)
    }
  }

  out <- vector("list", length(n_sizes))
  names(out) <- as.character(n_sizes)

  for (idx in seq_along(n_sizes)) {
    n_val <- n_sizes[idx]
    if (allocation == "random") {
      out[[idx]] <- lapply(seq_len(N_sim), function(s)
        .random_dataset(x_k, rho_k, probs, n_val))
      if (!is.null(progress_callback)) progress_callback(N_sim, n_val)
      next
    }
    # Correct rounding so sum(n_k) == n_val exactly
    n_k <- round(n_val * rho_k)
    n_k[length(n_k)] <- n_val - sum(n_k[-length(n_k)])
    if (any(n_k < 0))
      stop(sprintf("n = %s is too small for a design with %d doses.",
                   n_val, length(n_k)))

    # Chunked purely so progress_callback can fire while this runs. Generation
    # is sequential in the CALLING process (that is the whole point — see the
    # reproducibility note above), so with a big N_sim it is a visible stretch
    # of wall time during which nothing else reports. Chunking does not touch
    # the RNG: generate_data() is called for s = 1..N_sim in the same order
    # either way, so the stream — and therefore every result — is unchanged.
    datasets <- vector("list", N_sim)
    for (lo in seq(1, N_sim, by = progress_chunk)) {
      hi <- min(lo + progress_chunk - 1, N_sim)
      datasets[lo:hi] <- lapply(lo:hi, function(s) {
        generate_data(theta_true, x_k, n_k, model = model, truth = truth)
      })
      if (!is.null(progress_callback)) progress_callback(hi - lo + 1, n_val)
    }
    attr(datasets, "n_k") <- n_k
    out[[idx]] <- datasets
  }
  out
}

#' Seed a named generator and return the function that puts the caller's
#' generator and random state back
.seed_rng <- function(seed, stream = NULL) {
  if (!is.null(stream) &&
      !(length(stream) == 1 && isTRUE(stream >= 0 && stream == round(stream))))
    stop("a stream number must be a whole number, 0 or more")
  old  <- globalenv()$.Random.seed
  kind <- RNGkind()
  set.seed(seed, normal.kind = "Inversion", sample.kind = "Rejection",
           kind = if (is.null(stream)) "Mersenne-Twister" else "L'Ecuyer-CMRG")
  # stream i starts i blocks of 2^127 numbers on, so streams cannot overlap
  for (i in seq_len(if (is.null(stream)) 0L else stream)) {
    assign(".Random.seed", parallel::nextRNGStream(globalenv()$.Random.seed),
           envir = globalenv())
  }
  function() {
    suppressWarnings(RNGkind(kind[1], kind[2], kind[3]))
    if (is.null(old)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  }
}

#' Starting points of the D-Optimal button's allocation search: equal weights,
#' then random restarts that are the same on every call
allocation_starts <- function(k, n_starts = 12L) {
  restore <- .seed_rng(1L)
  on.exit(restore())
  c(list(rep(0, k - 1)),
    replicate(n_starts - 1L, stats::rnorm(k - 1, 0, 1.5), simplify = FALSE))
}

#' One trial with each patient randomised to dose k with probability rho_k
#'
#' The dose and the outcome each come from one uniform per patient, whatever the
#' design or the truth, so equal seeds give common random numbers across them.
#' The result keeps every dose of the design, empty ones included.
.random_dataset <- function(x_k, rho_k, probs, n) {
  K    <- length(x_k)
  dose <- pmin.int(findInterval(stats::runif(n), cumsum(rho_k)) + 1L, K)
  u    <- stats::runif(n)
  y    <- 1L + (u > probs[dose, 1]) + (u > probs[dose, 1] + probs[dose, 2])
  data.frame(x = x_k, n1 = tabulate(dose[y == 1L], K),
             n2 = tabulate(dose[y == 2L], K), n3 = tabulate(dose[y == 3L], K))
}

#' Default worker count when `n_cores` is left unspecified (the UI's "0 = auto")
#'
#' LOGICAL cores — detectCores()'s default — so a hyperthreaded machine is used
#' to its full width.
#'
#' This was the physical count until the per-replicate cost came down, and the
#' reason it was is worth recording, because the evidence for it was an
#' artefact. At ~14 ms a replicate the per-call broadcast dominated, and the
#' same study took 20.7 s on 8 workers against 20.9 s on 15: the extra workers
#' bought nothing, so the physical count looked like the honest ceiling. It was
#' not the hardware saturating, it was the dispatch. Once .is_separated() and
#' the pmin.int change cut per-replicate cost by ~11x on the MLE side and 1.6x
#' on the FMLE side, and .progress_chunk_for() stopped paying a barrier every
#' 100 replicates, the hyperthreads started earning: re-measured on the same
#' 16-logical / 8-physical machine, a four-model comparison run takes 60.4 s on
#' 8 workers and 48.1 s on 16, and all 16 are visibly busy rather than eight
#' busy and eight idle.
#'
#' The cost of being wrong here is bounded and visible: each worker is a full R
#' process, so a machine short of RAM rather than of cores can want fewer. The
#' Simulation tab's "Worker cores" input takes any value from 1 up, which is
#' the escape hatch.
#'
#' Single source of truth for "auto" — run_simulation() and the Simulation tab's
#' help text both defer to this, so the UI can never disagree with the cluster
#' that actually gets spawned.
default_worker_cores <- function() {
  n <- parallel::detectCores()                       # logical (hyperthreaded)
  if (is.na(n)) n <- parallel::detectCores(logical = FALSE)
  if (is.na(n)) n <- 1L
  max(1L, as.integer(n))
}

#' Rebind engine objects into a compact environment for parallel export
#'
#' foreach/doParallel broadcasts the exported objects to EVERY worker on EVERY
#' `%dopar%` call. It shrinks an exported function down to its own small export
#' environment only when the function's closure environment is `.GlobalEnv` or
#' the calling frame (see doParallel:::doParallelSNOW). Shiny's runApp()
#' evaluates app.R in a private environment, so when this file is sourced from
#' the app the engine functions close over THAT environment — which also holds
#' the UI object and every app-level helper. The closure is then left intact
#' and the whole app environment is serialised to each worker on each call:
#' measured at 1.4 MB per worker per foreach call, versus 14 KB when the same
#' functions live in the global environment.
#'
#' Because that cost is paid per WORKER, it grows with the worker count and
#' cancels out the compute the extra workers buy — which is why raising the
#' core count stopped making the app faster (measured: 4 cores 14.4 s, 8 cores
#' 19.8 s, 15 cores 24.8 s for the same MLE study). Rebinding into an
#' environment whose parent is globalenv() cuts the payload to ~0.1 MB and
#' restores scaling (4 cores 8.6 s, 8 cores 6.4 s).
#'
#' Nested functions are rebound too — CR_MODELS is a plain list holding G/g
#' closures, so it drags the app environment along just as a bare function does.
#'
#' @param nms Character vector of object names to pack
#' @param src Environment to read them from (normally the caller's frame,
#'   which inherits from wherever this file was sourced)
#' @return A new environment, parented to globalenv(), holding the rebound
#'   copies. Every packed function closes over it, so callers only need to make
#'   the entry-point functions visible to foreach — their dependencies travel
#'   inside this environment rather than as separate exports.
.pack_for_workers <- function(nms, src) {
  e <- new.env(parent = globalenv())
  rebind <- function(v) {
    if (is.function(v)) { environment(v) <- e; return(v) }
    if (is.list(v)) { for (i in seq_along(v)) v[[i]] <- rebind(v[[i]]); return(v) }
    v
  }
  for (nm in nms) assign(nm, rebind(get(nm, envir = src, inherits = TRUE)), envir = e)
  e
}

#' Chunk size for the progress callback, given the replicate count
#'
#' Each chunk is one `%dopar%` call, and every `%dopar%` call is a barrier: it
#' re-broadcasts the exported environment, dispatches, and then waits for the
#' slowest worker before the master can report progress and start the next one.
#' That cost is per CHUNK, so it is the chunk COUNT that has to stay small, not
#' the chunk size.
#'
#' The old fixed 100 was chosen when a replicate cost ~14 ms and 100 of them
#' were a second of real work — comfortably more than the overhead. After
#' .is_separated() and the pmin.int change an MLE replicate costs ~1.3 ms, so a
#' 100-chunk is ~16 ms of work per worker against a barrier of comparable size,
#' and the run spent more time synchronising than estimating. Measured at
#' N_sim = 2000 over four n on 8 workers: MLE 5.53 s at chunk 100 against
#' 3.61 s at 1000; FMLE 22.38 s against 18.54 s.
#'
#' Quarter of the run, floor 250, so a study still reports four times per
#' (model, design, method, n) block — with sixteen such blocks in a comparison
#' run the bar advances often enough to show it is alive, which is the only
#' thing chunking was ever for. Small runs collapse to a single chunk, where
#' the whole question is moot.
.progress_chunk_for <- function(n_reps) max(250L, as.integer(ceiling(n_reps / 4)))

#' Run a full Monte Carlo simulation study (estimation only)
#'
#' Consumes pre-generated datasets from pregenerate_datasets() — data
#' generation is deliberately *not* performed here, so that "MLE" and "FMLE"
#' calls sharing the same `sim_data` argument are directly paired (see
#' pregenerate_datasets() for why).
#'
#' @param method         "MLE" or "FMLE"
#' @param sim_data       Output of pregenerate_datasets()
#' @param x_k            Dose levels (must match those used to build sim_data)
#' @param theta_start    Numeric(4): where the FMLE optimiser starts, and nothing
#'   else. It is what the analyst assumes (the design's nominal theta), which
#'   need not be the theta that generated sim_data. MLE ignores it.
#' @param Gamma          Toxicity threshold (default 0.2)
#' @param Delta          Efficacy/neutrality threshold (default 0.2)
#' @param stability_lim  Discard replicates where |target| > this (default Inf)
#' @param n_cores        Worker cores; NULL = default_worker_cores() (logical)
#' @param model          CR efficacy model: "M1".."M4" (default "M1" logistic)
#' @return data.frame with columns:
#'         exists, fail, theta1-4, MinED, OBD, MTD, n, method, model
#'         `fail` is 0 for an accepted replicate, 1 if no finite estimate came
#'         back, otherwise filter_reason()'s 2 or 3; exists == (fail == 0).
#'         Rejected rows are NA in theta and the targets, unless keep_rejected,
#'         which keeps what a rejected (2 or 3) estimate was.
#' @param progress_callback Optional function(n_done); called after every
#'   `progress_chunk` replicates complete (across all n_sizes), with the
#'   count just finished, so a caller can drive a progress bar smoothly
#'   instead of only once per method. Runs on the master process between
#'   chunks, never on a %dopar% worker.
#' @param progress_chunk    Replicates per chunk for progress_callback. NULL
#'   (default) sizes it from the replicate count — see .progress_chunk_for().
#'   Does not affect results, only how often the parallel backend is paused to
#'   report progress.
run_simulation <- function(
    method,
    sim_data,
    x_k,
    theta_start,
    Gamma          = 0.2,
    Delta          = 0.2,
    stability_lim  = Inf,
    n_cores        = NULL,
    model          = "M1",
    progress_callback = NULL,
    progress_chunk     = NULL,
    window             = NULL,
    keep_rejected      = FALSE
) {
  method <- match.arg(toupper(method), c("MLE", "FMLE"))

  # Normalise the model to a registry code ("M1".."M4") for the output column
  m_entry <- resolve_model(model)
  m_code  <- if (is.character(model) && model %in% names(CR_MODELS)) {
    model
  } else {
    hit <- vapply(CR_MODELS, function(mm) identical(mm$label, m_entry$label),
                  logical(1))
    names(CR_MODELS)[which(hit)[1]]
  }

  cores <- if (is.null(n_cores)) default_worker_cores() else n_cores
  cl    <- makeCluster(cores)
  registerDoParallel(cl)
  on.exit(stopCluster(cl), add = TRUE)   # always clean up, even on error
  if (method == "FMLE" && fast_load())   # the C search, loaded on every worker
    parallel::clusterCall(cl, function(p) { dyn.load(p); NULL }, .FAST$lib)

  # Functions / objects that workers need (data generation is NOT among them —
  # workers only ever estimate already-generated data). Packed into a compact
  # environment and rebound into this frame so foreach picks up the packed
  # copies: see .pack_for_workers() for why the un-packed originals make the
  # broadcast ~100x bigger under Shiny. The four entry points named in the
  # %dopar% body below are all foreach needs to discover — their dependencies
  # (fit_eff_optim, CR_MODELS, F_tox, ...) ride along inside the packed
  # environment, so no .export argument is required.
  exports <- c(
    "get_target_doses", "filter_reason",
    "estimate_mle", "estimate_fmle", "fit_eff_optim", ".is_separated",
    ".fit_binary",
    "calc_firth_penalty", ".logdet_info", "neg_penalized_ll",
    ".make_npll", ".eff_q", ".search_lattices", ".screen_values",
    ".search_starts", ".estimate_fmle_native", ".search_starts_fast",
    ".lattice_cache", ".screen_values_cached", ".LATTICE_CACHE", ".fast_link",
    ".fast_tox",
    ".FAST_LINKS",
    "resolve_model", "CR_MODELS", "F_tox", "f_tox",
    ".tox_p", ".tox_q", ".tox_h", ".tox_weight"
  )
  list2env(mget(exports, envir = .pack_for_workers(exports, environment())),
           envir = environment())
  # No packages to attach on the workers: the MLE path used to need
  # detectseparation, but .is_separated() replaced it with base arithmetic.
  # doParallel re-runs .packages on EVERY %dopar% call, so an entry here is a
  # library() per worker per chunk, not a one-off.
  pkgs <- character(0)

  n_sizes      <- as.numeric(names(sim_data))
  results_list <- vector("list", length(n_sizes))

  for (idx in seq_along(n_sizes)) {
    n_val    <- n_sizes[idx]
    datasets <- sim_data[[idx]]
    n_k      <- attr(datasets, "n_k")
    message(sprintf("[%s | %s] Processing n = %d (N_sim = %d, pre-generated)",
                    method, m_code, n_val, length(datasets)))

    # Chunked so progress_callback can fire every `chunk` replicates instead of
    # only once per n_val. Each chunk is a separate %dopar% call and therefore a
    # separate broadcast-and-barrier, which is NOT free — see
    # .progress_chunk_for() for the measurements and for why the size is
    # derived from the replicate count rather than fixed.
    n_d           <- length(datasets)
    # Without a progress callback nothing needs the master between chunks, so
    # the whole n is one chunk (one barrier instead of four).
    chunk         <- if (!is.null(progress_chunk)) as.integer(progress_chunk)
                     else if (is.null(progress_callback)) n_d
                     else .progress_chunk_for(n_d)
    chunk_starts  <- seq(1, n_d, by = chunk)
    chunk_results <- vector("list", length(chunk_starts))
    for (ci in seq_along(chunk_starts)) {
      lo <- chunk_starts[ci]; hi <- min(lo + chunk - 1, n_d)
      # Replicates go to the workers in blocks (about six per worker, in order),
      # not one message each: a fit takes milliseconds, a message about as long.
      # Rows come back in replicate order, as with one replicate per task.
      rows   <- lo:hi
      blocks <- unname(split(datasets[rows],
                             ceiling(seq_along(rows) / ceiling(length(rows) / (6 * cores)))))
      chunk_results[[ci]] <- foreach(
        db        = blocks,
        .combine  = rbind,
        .packages = pkgs
      ) %dopar% {
       do.call(rbind, lapply(db, function(d) {

        # --- Estimation (method-specific) on already-generated data ---
        # Randomly allocated datasets carry their own per-dose sizes.
        nk  <- if (is.null(n_k)) d$n1 + d$n2 + d$n3 else n_k
        est <- if (method == "MLE") {
          estimate_mle(d, x_k, nk, model = model)
        } else {
          estimate_fmle(d, x_k, nk, theta_init = theta_start, model = model)
        }

        # Test 1 of the acceptance rule: a finite theta-hat came back.
        if (!est$valid)
          return(c(exists = 0L, fail = 1L, rep(NA_real_, 7)))

        # --- Shared post-estimation steps ---
        targets <- get_target_doses(est$theta_est, Gamma = Gamma, Delta = Delta,
                                    model = model)

        # Tests 2 and 3: monotone slopes, and every target present and within
        # the stability limit. One rule, both methods, one flag.
        why <- filter_reason(est$theta_est, targets, stability_lim, window)
        if (why != 0L)
          return(c(exists = 0L, fail = why,
                   if (keep_rejected) c(est$theta_est, targets)
                   else rep(NA_real_, 7)))

        c(exists = 1L, fail = 0L, est$theta_est, targets)
       }))
      }
      if (!is.null(progress_callback)) progress_callback(hi - lo + 1)
    }
    sim_mat <- do.call(rbind, chunk_results)
    rownames(sim_mat) <- NULL   # match the un-chunked single-rbind convention

    colnames(sim_mat) <- c("exists", "fail", paste0("theta", 1:4),
                           "MinED", "OBD", "MTD")
    results_list[[idx]] <- as.data.frame(sim_mat) |>
      mutate(n = n_val, method = method, model = m_code)
  }

  bind_rows(results_list)
}


# =============================================================================
# SECTION 3.5 — D-LORD: Restricted D-optimal Design & GET Sensitivity
# =============================================================================
# Locally Optimal Restricted Design (D-LORD): the restricted D-optimal design
# for theta, subject to the safety restriction that design doses not exceed
# the MTD (paper Section 3.1). Verified against the General Equivalence
# Theorem (GET) via the sensitivity function phi(d;xi) = tr[M(xi)^-1 mu(d)] - p
# (Kiefer & Wolfowitz, 1960), which must be <= 0 throughout the restricted
# domain [x_L, MTD], with equality exactly at xi's support points.
#
# Because the elemental FIM mu(d,theta) is block-diagonal (efficacy block +
# toxicity block; see get eFIM, paper Section 2.2) and each block is a rank-1
# outer product w(d)*x*x^T, the trace collapses to:
#   phi(d;xi) = w_E(d)*x(d)'M_E(xi)^-1*x(d) + w_T(d)*x(d)'M_T(xi)^-1*x(d) - 4
# where x(d) = (1,d)', and M_E/M_T are the (rho-weighted) 2x2 efficacy/
# toxicity FIM blocks of the candidate design xi. These weights are the same
# w_e/w_t used by calc_firth_penalty() (elemental, i.e. per-observation,
# rather than per-cohort-n_k).

#' Elemental (per-observation) efficacy information weight at a single dose
eff_info_weight <- function(d, theta, model = "M1") {
  m  <- resolve_model(model)
  z1 <- theta[1] + theta[2] * d
  z2 <- theta[3] + theta[4] * d
  G1 <- pmin.int(pmax.int(m$G(z1), 1e-12), 1 - 1e-12)  # see calc_firth_penalty
  g1 <- m$g(z1)
  Fz <- .tox_p(m, z2)
  w  <- (1 - Fz) * g1^2 / (G1 * (1 - G1))
  if (!is.null(m$winfo)) {                             # see calc_firth_penalty
    raw <- m$G(z1)
    i   <- which(raw < 1e-12 | raw > 1 - 1e-12)
    w[i] <- (1 - Fz[i]) * m$winfo(z1[i])
  }
  w
}

#' Elemental (per-observation) toxicity information weight at a single dose
tox_info_weight <- function(d, theta, model = "M1") {
  .tox_weight(resolve_model(model), theta[3] + theta[4] * d)
}

#' 2x2 efficacy/toxicity FIM blocks for a design {x_k, rho_k}
design_fim_blocks <- function(x_k, rho_k, theta, model = "M1") {
  ME <- matrix(0, 2, 2); MT <- matrix(0, 2, 2)
  for (i in seq_along(x_k)) {
    xv <- c(1, x_k[i])
    ME <- ME + rho_k[i] * eff_info_weight(x_k[i], theta, model) * outer(xv, xv)
    MT <- MT + rho_k[i] * tox_info_weight(x_k[i], theta, model) * outer(xv, xv)
  }
  list(ME = ME, MT = MT)
}

#' Vectorised log|M_E| + log|M_T| for a design {x, rho}
#'
#' Same quantity as design_fim_blocks() + determinant(), but building each 2x2
#' block as crossprod(X, w*X) instead of looping over support points — the
#' first-order solver below evaluates this on a fine grid many times over.
dlord_logdet <- function(x, rho, theta, model = "M1") {
  dE <- .logdet_info(rho * eff_info_weight(x, theta, model), x)
  dT <- .logdet_info(rho * tox_info_weight(x, theta, model), x)
  if (!is.finite(dE) || !is.finite(dT)) return(NA_real_)
  dE + dT
}

#' Solve for the restricted D-optimal design (D-LORD)
#'
#' Maximises log|M_E| + log|M_T| (D-optimality on theta; the block-diagonal FIM
#' makes the log-determinant additive across the efficacy/toxicity sub-problems,
#' though both blocks share the same support points and weights, so the two
#' remain coupled through the design) over ALL designs on the restricted domain
#' [x_L, MTD] — the number of support points, their locations, and the weights
#' are all free, exactly as the paper defines the design problem (Sec 2.3) and
#' the D-LORD restriction (Sec 3.1: "subject to the restriction that design
#' doses do not exceed the MTD").
#'
#' This deliberately does NOT pin x1 = x_L and x_K = MTD. The paper's remark
#' that all four models' D-LORDs share those two boundary doses (Sec 3.1) is an
#' OBSERVATION about the solutions at its nominal theta, not part of the
#' definition — and it does not generalise. Wong et al. (2025, Clinical Trials
#' 22(4), Table 1) report a restricted D-optimal design for this same CR model
#' class whose lowest support point is 2.33 on a design space starting at 0.
#' Pinning the endpoints returned designs that failed the General Equivalence
#' Theorem outright (max phi ~ +103 and +30 on two of the shipped scenarios),
#' which surfaced as a sensitivity curve running off the top of the plot.
#'
#' Method: the multiplicative first-order algorithm on a fine grid — the
#' classical approach the paper cites (Fedorov 1972; Fedorov & Leonov 2014,
#' Ch. 3). Weights are updated by w <- w * (phi + p) / p, which increases
#' |M| monotonically for the D-criterion, then near-zero-weight points are
#' pruned, near-coincident points merged, and the surviving support polished
#' by a local search. Deterministic by construction: no RNG is touched, so
#' calling this cannot perturb the seeded simulation stream.
#'
#' @param theta_true True parameter vector length-4
#' @param x_L        Lower bound of the full design space (dose_min)
#' @param Gamma      Toxicity threshold defining MTD (default 0.2)
#' @param model      CR efficacy model: "M1".."M4" (default "M1")
#' @param n_grid     Grid resolution for the first-order pass
#' @param max_iter   Iteration cap for the multiplicative updates
#' @param w_tol      Weights below this are pruned from the support
#' @param merge_tol  Support points closer than this (in x) are merged
#' Dose at which a bounded-support efficacy link starts carrying information
#'
#' M3's G(z) = 1 - e^{-z} is defined only for z > 0, and the per-observation
#' efficacy information g^2 / (G(1-G)) diverges like 1/(z - z_lower) as z falls
#' to that boundary. This returns the dose where z hits it — the location of
#' that pole — or NA when the link's support is unbounded (M1, M2, M4) or
#' theta2 <= 0 makes the dose-to-z map non-increasing.
#'
#' Shared by solve_dlord(), which refuses to return a design when the pole lies
#' inside the restricted domain, and by plot_sensitivity_grid(), which reaches
#' the same theta with designs supplied by the caller and so never runs the
#' solver's check. Keep them on this one definition: a panel drawn through the
#' pole is not a wrong-looking design, it is an undefined quantity.
#'
#' @param theta Parameter vector length-4
#' @param model CR efficacy model: "M1".."M4"
#' @return the dose, or NA_real_ when no such boundary exists
.link_support_dose <- function(theta, model = "M1") {
  m <- resolve_model(model)
  if (!is.finite(m$z_lower) || !isTRUE(theta[2] > 0)) return(NA_real_)
  (m$z_lower - theta[1]) / theta[2]
}

#' @return list(x, rho, logdet, mtd, max_phi) — max_phi is the GET residual,
#'         which is ~0 for a verified-optimal design and > 0 if the solver
#'         failed to converge (callers should surface that rather than trust it)
solve_dlord <- function(theta_true, x_L, Gamma = 0.2, model = "M1",
                        n_grid = 801, max_iter = 8000,
                        w_tol = 1e-4, merge_tol = 5e-2, x_U = Inf,
                        get_tol = 1e-5, max_add = 15) {
  mtd <- (.tox_q(resolve_model(model), Gamma) - theta_true[3]) / theta_true[4]
  # Design doses also stay inside the dose range under study.
  upper <- min(mtd, x_U)
  if (!is.finite(mtd) || upper <= x_L)
    stop("MTD is not finite or does not exceed x_L; no restricted domain exists.")

  # ---- Well-posedness check for links with bounded z-support (M3) ----------
  # M3 has G(z) = 1 - e^{-z} on z > 0, so at the boundary g(0+) = 1 while
  # G(0+) = 0 and the per-observation efficacy information g^2/(G(1-G))
  # diverges like 1/(z - z_lower). Verified numerically: eff_info goes
  # 8.4e0 -> 8.9e9 as the offset shrinks 1e-1 -> 1e-10, and log|M| rises by
  # log(10) per decade without bound.
  #
  # So if that boundary falls strictly inside [x_L, MTD], sup|M| = +Inf and NO
  # D-optimal design exists — the supremum is not attained. Whatever a solver
  # returns there is an artifact of where it stopped, not a design, and it will
  # fail the equivalence theorem. Refuse rather than return it. (The paper's
  # own nominal theta is unaffected: its boundary sits at d = -1.51, below
  # x_L = -1.20, leaving G >= 0.16 across the whole design space.)
  m_reg <- resolve_model(model)
  d_c   <- .link_support_dose(theta_true, model)
  if (!is.na(d_c)) {
    if (d_c >= upper)
      stop(structure(class = c("dlord_illposed", "error", "condition"), list(
        message = sprintf(paste0(
          "No D-optimal design exists for %s at this theta: the efficacy model ",
          "carries zero information over the whole restricted domain (its ",
          "support starts at d = %.3f, at or above the MTD %.3f), so the ",
          "efficacy information matrix is singular everywhere."),
          m_reg$label, d_c, upper), call = NULL)))
    if (d_c > x_L)
      stop(structure(class = c("dlord_illposed", "error", "condition"), list(
        message = sprintf(paste0(
          "No D-optimal design exists for %s at this theta. Its efficacy ",
          "information diverges at d = %.3f (where the link's support begins), ",
          "which lies inside the restricted domain [%.2f, %.2f]; |M| is ",
          "unbounded above, so the optimum is not attained. Choose a different ",
          "efficacy model, or a theta/dose range that keeps d = %.3f at or ",
          "below d_min."),
          m_reg$label, d_c, x_L, upper, d_c), call = NULL)))
  }

  grid <- seq(x_L, upper, length.out = n_grid)
  we   <- eff_info_weight(grid, theta_true, model)
  wt   <- tox_info_weight(grid, theta_true, model)
  X    <- cbind(1, grid)
  p    <- 4                       # length(theta)

  # Sensitivity on the whole grid at once: phi(d) = we*x'ME^-1 x + wt*x'MT^-1 x - p
  phi_grid <- function(w) {
    ME <- crossprod(X, (w * we) * X)
    MT <- crossprod(X, (w * wt) * X)
    Ei <- tryCatch(solve(ME), error = function(e) NULL)
    Ti <- tryCatch(solve(MT), error = function(e) NULL)
    if (is.null(Ei) || is.null(Ti)) return(NULL)
    we * rowSums((X %*% Ei) * X) + wt * rowSums((X %*% Ti) * X) - p
  }

  no_design <- function(why) stop(structure(
    class = c("dlord_illposed", "error", "condition"), list(message = paste0(
      "No D-optimal design can be computed for ", m_reg$label, " at this theta: ",
      why, " Change the model values or the dose range."), call = NULL)))
  if (is.null(phi_grid(rep(1 / n_grid, n_grid))))
    no_design(paste("the efficacy or toxicity information is numerically zero",
                    "over the doses allowed."))

  # --- First-order pass: multiplicative weight updates on the fixed grid ----
  # The update w <- w (phi + p) / p converges only linearly, and it has to run
  # until max phi is under the break tolerance: a support point whose weight is
  # still climbing gets dropped by w_tol below and the collapsed design then
  # fails the equivalence theorem. 1200 iterations left M3C (Cauchy) at
  # delta 0.2/0.3, id 8, with max phi 0.019 — the missing point carried ~0.8%
  # of the weight. 8000 brings every one of the paper's 204 designs to
  # max phi < 1.6e-6. Cost is negligible: the whole 204-design sweep is ~100 s.
  w <- rep(1 / n_grid, n_grid)
  for (i in seq_len(max_iter)) {
    ph <- phi_grid(w)
    if (is.null(ph)) break
    if (max(ph) < 1e-8) break
    w <- w * (ph + p) / p
    w <- w / sum(w)
  }

  # --- Collapse the grid measure to a discrete design ----------------------
  keep <- which(w > w_tol)
  if (length(keep) < 2) keep <- order(w, decreasing = TRUE)[1:2]
  xs <- grid[keep]; ws <- w[keep]
  # Merge runs of adjacent grid points into one support point at their
  # weight-weighted centroid (the first-order pass spreads mass over the two
  # or three cells straddling each true support point).
  ord <- order(xs); xs <- xs[ord]; ws <- ws[ord]
  grp <- cumsum(c(TRUE, diff(xs) > merge_tol))
  xs  <- vapply(split(seq_along(xs), grp),
                function(ii) sum(xs[ii] * ws[ii]) / sum(ws[ii]), numeric(1))
  ws  <- vapply(split(seq_along(ws), grp), function(ii) sum(ws[ii]), numeric(1))
  ws  <- ws / sum(ws)
  names(xs) <- NULL; names(ws) <- NULL

  # --- Polish support locations and weights on the reduced design ----------
  polish <- function(xs, ws) {
  k <- length(xs)
  if (k >= 2) {
    neg <- function(par) {
      xx <- x_L + (upper - x_L) / (1 + exp(-par[1:k]))
      e  <- exp(par[(k + 1):(2 * k - 1)])
      rr <- c(e, 1) / (sum(e) + 1)
      v  <- dlord_logdet(xx, rr, theta_true, model)
      if (!is.finite(v)) return(1e6)
      -v
    }
    # Deterministic start: logit of the current support, equal-ish weights.
    u   <- pmin(pmax((xs - x_L) / (upper - x_L), 1e-6), 1 - 1e-6)
    par0 <- c(log(u / (1 - u)), log(ws[-k] / ws[k]))
    # Nelder-Mead collapses its simplex and can stall short of the optimum —
    # M4 stopped with max phi ~ 1e-3, above the GET tolerance. Restarting from
    # its own result rebuilds the simplex and is the standard remedy; three
    # passes is comfortably enough for every scenario/model pair tested.
    fit <- NULL
    for (pass in 1:3) {
      nxt <- tryCatch(optim(if (is.null(fit)) par0 else fit$par, neg,
                            method = "Nelder-Mead",
                            control = list(maxit = 20000, reltol = 1e-14)),
                      error = function(e) NULL)
      if (is.null(nxt)) break
      if (!is.null(fit) && nxt$value >= fit$value - 1e-13) { fit <- nxt; break }
      fit <- nxt
    }
    if (!is.null(fit) && fit$value < 1e6) {
      cand_x <- x_L + (upper - x_L) / (1 + exp(-fit$par[1:k]))
      e      <- exp(fit$par[(k + 1):(2 * k - 1)])
      cand_r <- c(e, 1) / (sum(e) + 1)
      o      <- order(cand_x)
      if (isTRUE(dlord_logdet(cand_x, cand_r, theta_true, model) >
                 dlord_logdet(xs, ws, theta_true, model))) {
        xs <- cand_x[o]; ws <- cand_r[o]
      }
    }
  }
    list(x = xs, w = ws)
  }
  out <- polish(xs, ws); xs <- out$x; ws <- out$w
  if (length(xs) < 2) no_design("the doses collapse to a single one.")

  # --- Add any dose still missing ------------------------------------------
  # By the equivalence theorem the design is optimal when the sensitivity
  # function is nowhere above zero; where it is highest is a dose that is
  # missing. The first pass can stop with a dose whose weight is still below
  # w_tol, and polishing cannot create one.
  fine <- seq(x_L, upper, length.out = 4001)
  phi_at <- function(xs, ws)
    sensitivity_function(fine, list(x = xs, rho = ws), theta_true, model)
  for (added in seq_len(max_add)) {
    d <- phi_at(xs, ws)
    if (!any(d > get_tol, na.rm = TRUE)) break
    out <- polish(c(xs, fine[which.max(d)]), c(ws * 0.98, 0.02))
    o   <- order(out$x); nx <- out$x[o]; nw <- out$w[o]
    keep <- nw > w_tol; nx <- nx[keep]; nw <- nw[keep]
    grp <- cumsum(c(TRUE, diff(nx) > merge_tol))
    xs  <- as.vector(tapply(nx * nw, grp, sum) / tapply(nw, grp, sum))
    ws  <- as.vector(tapply(nw, grp, sum)) / sum(nw)
  }

  design  <- list(x = xs, rho = ws)
  max_phi <- max(phi_at(xs, ws))
  # Still not optimal: say so rather than hand back a design that is not. This
  # happens when the information is so small that its determinant underflows.
  # Its own class, so that a runner does not skip the case as it skips a theta
  # that has no design at all.
  if (!isTRUE(max_phi <= get_tol))
    stop(structure(class = c("dlord_uncertified", "error", "condition"), list(
      message = sprintf(paste(
        "The D-optimal design for %s could not be certified at this theta: the",
        "largest sensitivity value is %.1e, above %.0e. Change the model values",
        "or the dose range."), m_reg$label, max_phi, get_tol), call = NULL)))
  list(x = xs, rho = ws,
       logdet  = dlord_logdet(xs, ws, theta_true, model),
       mtd     = mtd,
       upper   = upper,
       max_phi = max_phi)
}

# Number of dose levels in the Uniform comparator design (paper Section 3.3).
UNIFORM_N_DOSES <- 5

#' Uniform comparator design (paper Section 3.3)
#'
#' The paper benchmarks each D-LORD against "a Uniform design that is supported
#' at five equally spaced doses in the range [-1.20, 4.38], with equal
#' allocation proportions at these doses", where -1.20 is x_L and 4.38 is the
#' MTD. So the two designs share their lowest and highest dose and differ in
#' everything between.
#'
#' Note this design does NOT depend on the efficacy model: the MTD comes from
#' the toxicity sub-model, and (theta3, theta4) are held fixed across M1-M4.
#' One call therefore serves all four models — unlike solve_dlord(), which has
#' to be re-solved per model.
#'
#' @param theta_true True parameter vector length-4
#' @param x_L        Lower bound of the design space (the lowest dose)
#' @param Gamma      Toxicity threshold defining the MTD (default 0.2)
#' @param k          Number of equally spaced dose levels (default 5)
#' @return list(x, rho, mtd), shaped like solve_dlord()'s return so callers can
#'   treat the two designs interchangeably
uniform_design <- function(theta_true, x_L, Gamma = 0.2, k = UNIFORM_N_DOSES,
                           x_U = Inf, model = "M1") {
  # only the toxicity link of `model` matters: it sets the MTD
  mtd <- (.tox_q(resolve_model(model), Gamma) - theta_true[3]) / theta_true[4]
  # The restricted range is [x_L, min(MTD, x_U)], as for solve_dlord(); with
  # the default x_U = Inf it is [x_L, MTD].
  top <- min(mtd, x_U)
  # Same failure mode solve_dlord() guards: with no room between x_L and the
  # top there is no restricted domain to spread doses over.
  if (!is.finite(mtd) || !is.finite(top) || top <= x_L)
    stop("MTD is not finite or does not exceed x_L; no Uniform design exists.")
  if (!is.finite(k) || k < 2)
    stop("A Uniform design needs at least 2 dose levels.")
  k <- as.integer(k)
  list(x = seq(x_L, top, length.out = k), rho = rep(1 / k, k), mtd = mtd)
}

#' GET sensitivity function phi(d;xi) = tr[M(xi)^-1 mu(d,theta)] - p for a
#' design xi (list with $x, $rho, as returned by solve_dlord())
sensitivity_function <- function(d_grid, design, theta, model = "M1") {
  fb     <- design_fim_blocks(design$x, design$rho, theta, model)
  ME_inv <- solve(fb$ME); MT_inv <- solve(fb$MT)
  vapply(d_grid, function(d) {
    xv <- c(1, d)
    tE <- eff_info_weight(d, theta, model) * as.numeric(t(xv) %*% ME_inv %*% xv)
    tT <- tox_info_weight(d, theta, model) * as.numeric(t(xv) %*% MT_inv %*% xv)
    tE + tT - 4
  }, numeric(1))
}


# =============================================================================
# SECTION 4 — OC Summary
# =============================================================================

#' Compute operating characteristics from simulation output
#'
#' @param results     data.frame returned by run_simulation()
#' @param theta_true  True parameter vector
#' @param Gamma       Toxicity threshold (default 0.2)
#' @param Delta       Efficacy/neutrality threshold (default 0.2)
#' @param model       CR efficacy model: "M1".."M4" (default "M1" logistic)
#' @return Tidy data.frame with N_Ascertained, Pr_Ascertained, Mean, Rel_Bias,
#'   SD, RMSE
#'
#' ONE count, per (method, n), repeated on each of that cell's seven parameter
#' rows: N_Ascertained. It is Figure 3's numerator and the denominator of every
#' Mean / Rel_Bias / SD / RMSE below.
#'
#' There used to be a second, per-ESTIMAND count here — of the accepted
#' replicates, how many had a finite value for THIS parameter — because the old
#' asymmetric rule let FMLE through with a missing MED or OBD and the na.rm
#' guards silently dropped it later. The acceptance rule now rejects any
#' replicate with a missing target, so every accepted replicate has a finite
#' value for all seven estimands and the per-estimand count is identical to the
#' per-cell one in every row. Carrying both would reintroduce exactly the
#' two-names-one-number confusion this rule exists to remove.
compute_oc <- function(results, theta_true, Gamma = 0.2, Delta = 0.2,
                       model = "M1", true_targets = NULL,
                       theta_comparable = TRUE) {
  # true_targets: c(MinED, OBD, MTD) from targets_from_truth(), for data that
  #   did not come from `model` at theta_true. Default: the model's own.
  # theta_comparable = FALSE: the estimates live in a different model from the
  #   truth, so there is no true theta to score them against. Their Mean and SD
  #   are still reported; Rel_Bias and RMSE are NA.
  if (is.null(true_targets))
    true_targets <- get_target_doses(theta_true, Gamma, Delta, model = model)
  true_theta <- if (theta_comparable) theta_true else rep(NA_real_, 4)
  true_vals_all <- setNames(
    c(true_theta, true_targets[c("MinED", "OBD", "MTD")]),
    c(paste0("theta", 1:4), "MinED", "OBD", "MTD")
  )

  # Counted over ALL replicates, before the exists == 1 filter below — the same
  # source compute_existence() and the Figure 3 plot read, so the table and the
  # plot cannot disagree.
  existence <- compute_existence(results) |>
    dplyr::select(method, n, N_Ascertained, Pr_Ascertained)

  out <- results |>
    filter(exists == 1) |>
    pivot_longer(
      cols      = c(starts_with("theta"), "MinED", "OBD", "MTD"),
      names_to  = "parameter",
      values_to = "estimate"
    ) |>
    mutate(true_val = true_vals_all[parameter]) |>
    group_by(method, n, parameter) |>
    summarise(
      # na.rm is belt-and-braces: the acceptance rule already guarantees every
      # accepted replicate has a finite value for all seven estimands, so
      # nothing should be dropped here. Kept so a frame from an older run still
      # summarises rather than returning NA across the board.
      Mean     = mean(estimate, na.rm = TRUE),
      Rel_Bias = (mean(estimate, na.rm = TRUE) - first(true_val)) / abs(first(true_val)),
      SD       = sd(estimate, na.rm = TRUE),
      # No true value -> NA. Without the guard na.rm would empty the
      # vector and report NaN.
      RMSE     = if (is.na(first(true_val))) NA_real_ else
                   sqrt(mean((estimate - first(true_val))^2, na.rm = TRUE)),
      .groups  = "drop"
    )

  # a method and sample size with no accepted trial keeps its rows, all NA
  none <- dplyr::anti_join(existence, out, by = c("method", "n"))
  if (nrow(none))
    out <- dplyr::bind_rows(out, tidyr::expand_grid(
      none[c("method", "n")], parameter = sort(names(true_vals_all)))) |>
      dplyr::arrange(method, n, parameter)

  out |>
    dplyr::left_join(existence, by = c("method", "n")) |>
    dplyr::relocate(N_Ascertained, Pr_Ascertained, .after = n)
}

#' Aggregate MSE-matrix summaries of theta-hat (paper Section 3.2, Eq. RMSE1/RMSE2)
#'
#' RMSE1 = sqrt(tr M) and RMSE2 = (det M)^(1/8), where M is the empirical MSE
#' matrix of theta-hat over the converged replicates.
#'
#' @param df         data.frame with columns theta1..theta4 and `exists`
#' @param theta_true True parameter vector length-4
#' @return named numeric(2): RMSE1, RMSE2 (NA if fewer than 2 usable rows)
rmse_theta <- function(df, theta_true) {
  conv <- df[df$exists == 1, paste0("theta", 1:4), drop = FALSE]
  conv <- as.matrix(conv[stats::complete.cases(conv), , drop = FALSE])
  if (nrow(conv) < 2) return(c(RMSE1 = NA_real_, RMSE2 = NA_real_))
  diffs <- sweep(conv, 2, theta_true, "-")
  Mhat  <- crossprod(diffs) / nrow(conv)
  # fewer than 4 estimates cannot give a 4 x 4 matrix of full rank
  c(RMSE1 = sqrt(sum(diag(Mhat))),
    RMSE2 = if (nrow(conv) < 4) NA_real_ else det(Mhat)^(1 / 8))
}

#' RMSE1/RMSE2 of theta-hat per (method, n) — feeds plot_rmse_theta()
#'
#' Split/lapply rather than dplyr because rmse_theta() returns two values from
#' one matrix computation; summarising twice would build Mhat twice.
#'
#' @param results    data.frame from run_simulation()
#' @param theta_true True parameter vector length-4
#' @return data.frame(method, n, RMSE1, RMSE2)
compute_rmse_theta <- function(results, theta_true) {
  parts <- split(results, list(results$method, results$n), drop = TRUE)
  rows  <- lapply(parts, function(df) {
    v <- rmse_theta(df, theta_true)
    data.frame(method = df$method[1], n = df$n[1],
               RMSE1  = unname(v["RMSE1"]), RMSE2 = unname(v["RMSE2"]),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$method, out$n), ]
}

#' Ascertained replicates per (method, n)
#'
#' ONE count. N_Ascertained is the number of replicates that passed all three
#' tests of the acceptance rule (see the CONFIG block at the top of this file);
#' Pr_Ascertained is that over N_Total, and is what Figure 3 plots as
#' Pr(acceptable estimate). Both figures and every downstream summary read this,
#' so none of them can disagree about how many replicates there were.
#'
#' @param results data.frame from run_simulation()
#' @return data.frame(method, n, N_Total, N_Ascertained, Pr_Ascertained)
compute_existence <- function(results) {
  results |>
    group_by(method, n) |>
    summarise(
      N_Total        = dplyr::n(),
      N_Ascertained  = sum(exists == 1, na.rm = TRUE),
      Pr_Ascertained = mean(exists == 1, na.rm = TRUE),
      .groups        = "drop"
    ) |>
    as.data.frame()
}


# =============================================================================
# SECTION 5 — Plotting
# =============================================================================

#' Plot histograms of theta-component estimates with true-value reference lines
#'
#' @param results    data.frame from run_simulation()
#' @param oc         data.frame from compute_oc()
#' @param theta_true True parameter vector
plot_theta <- function(results, oc, theta_true) {
  method_label <- unique(results$method)
  model_tag    <- if ("model" %in% names(results))
    sprintf(" (%s)", resolve_model(unique(results$model)[1])$label) else ""

  results |>
    filter(exists == 1) |>
    pivot_longer(starts_with("theta"), names_to = "parameter", values_to = "estimate") |>
    ggplot(aes(x = estimate)) +
    geom_histogram(bins = 30, fill = "steelblue", color = "white") +
    facet_grid(n ~ parameter, scales = "free_x") +
    geom_vline(
      # NA: no true value to draw (the data came from another model).
      data = subset(data.frame(parameter = paste0("theta", 1:4),
                               true_val = theta_true), is.finite(true_val)),
      aes(xintercept = true_val), color = "red", linetype = "dashed"
    ) +
    geom_text(
      data = filter(oc, parameter %in% paste0("theta", 1:4)),
      aes(x = -Inf, y = Inf, label = paste0("N=", N_Ascertained)),
      hjust = -0.1, vjust = 1.5, size = 3, fontface = "italic"
    ) +
    labs(
      title    = paste0(method_label, model_tag, " — Theta Estimates"),
      subtitle = "Filtered: theta2 > 0 & theta4 > 0 | Red dashes = true values",
      x = "Estimate", y = "Count"
    ) +
    theme_bw()
}

#' Plot histograms of plug-in target-dose estimates
#'
#' @param results      data.frame from run_simulation()
#' @param oc           data.frame from compute_oc()
#' @param true_targets Named numeric(3) from get_target_doses()
#' @param xlim_range   x-axis limits (default c(-5, 12))
plot_targets <- function(results, oc, true_targets, xlim_range = c(-5, 12)) {
  method_label <- unique(results$method)
  model_tag    <- if ("model" %in% names(results))
    sprintf(" (%s)", resolve_model(unique(results$model)[1])$label) else ""

  results |>
    filter(exists == 1) |>
    pivot_longer(c("MinED", "OBD", "MTD"), names_to = "parameter", values_to = "estimate") |>
    ggplot(aes(x = estimate)) +
    geom_histogram(binwidth = 0.5, fill = "darkolivegreen4", color = "white") +
    facet_grid(n ~ parameter, scales = "free_y") +
    geom_vline(
      data = data.frame(parameter = names(true_targets), true_val = as.numeric(true_targets)),
      aes(xintercept = true_val), color = "red", linetype = "dashed"
    ) +
    geom_text(
      data = filter(oc, parameter %in% c("MinED", "OBD", "MTD")),
      aes(x = -Inf, y = Inf, label = paste0("N=", N_Ascertained)),
      hjust = -0.1, vjust = 1.5, size = 3, fontface = "italic"
    ) +
    coord_cartesian(xlim = xlim_range) +
    labs(
      title    = paste0(method_label, model_tag, " — Target Dose Plug-in Estimates"),
      subtitle = "Bin width = 0.5 | Red dashes = true values | x-axis capped",
      x = "Log-Dose Estimate", y = "Count"
    ) +
    theme_bw()
}


# --- Section 3.2 sample-size curves (paper Figures 3-5) ----------------------
# All three read data the main run already produced; none triggers a new
# simulation. Each shows the CURRENTLY SELECTED efficacy model only — the
# paper's figures additionally sweep M1-M4, which the app does not do in one
# run. The calling tab carries a note to that effect.

#' Model label suffix for a registry key, or "" when not supplied
.model_tag <- function(model) {
  if (is.null(model) || is.na(model)) "" else
    sprintf(" (%s)", resolve_model(model)$label)
}

# MLE first, as the paper lists them — not the alphabetical order a plain
# character column would give. The colours are pinned rather than left to the
# default hue scale, which assigns by level order: reordering alone would swap
# the two methods' colours in Figure 3 while every other figure kept the
# alphabetical assignment. These two hex values ARE ggplot's defaults for a
# two-level scale, so nothing changes appearance anywhere else.
METHOD_LEVELS <- c("MLE", "FMLE")
METHOD_COLORS <- c(MLE = "#00BFC4", FMLE = "#F8766D")
# Colour alone does not survive greyscale printing or photocopying, so the two
# methods differ in marker shape as well: filled circle for MLE, triangle for
# FMLE.
METHOD_SHAPES <- c(MLE = 16, FMLE = 17)

#' The two contrasts these figures draw, and how each is drawn
#'
#' Figures 3-5 compare the METHODS on one design; Figures 6-8 compare the
#' DESIGNS within one method. Same shapes, same colours, same legend geometry —
#' only the variable changes, so both live here rather than being written twice.
.curve_key <- function(by = c("method", "design")) {
  switch(match.arg(by),
         method = list(levels = METHOD_LEVELS, colours = METHOD_COLORS,
                       shapes = METHOD_SHAPES, name = "Method"),
         design = list(levels = DESIGN_LEVELS, colours = DESIGN_COLORS,
                       shapes = DESIGN_SHAPES, name = "Design"))
}

#' Line-and-marker layers for a two-arm comparison, with ONE merged legend
#'
#' Both colour and shape are mapped to the same variable and both scales are
#' given the same name and breaks. That is what makes ggplot merge them into a
#' single guide whose key draws the line WITH its marker on it — two guides of
#' the same title would otherwise sit side by side, one showing lines and one
#' showing bare points.
#'
#' @param n_vals The sample sizes, for the x-axis breaks.
#' @param by     "method" (Figures 4-5) or "design" (Figures 7-8).
.method_curves <- function(n_vals, by = c("method", "design")) {
  key <- .curve_key(by)
  list(
    geom_line(),
    geom_point(size = 1.8),
    scale_colour_manual(name = key$name, values = key$colours,
                        breaks = key$levels),
    scale_shape_manual(name = key$name, values = key$shapes,
                       breaks = key$levels),
    scale_x_continuous(breaks = sort(unique(n_vals))),
    expand_limits(y = 0),
    theme_bw(),
    theme(legend.position    = "top",
          legend.direction   = "horizontal",
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"),
          legend.box.margin  = margin(0, 0, 2, 0),
          strip.text         = element_text(face = "bold"),
          plot.caption       = element_text(size = 8, hjust = 0,
                                            colour = "#b9770e"))
  )
}

#' The two theta accuracy measures as parsed facet labels
#'
#' "RMSE[1]" is plotmath, drawn by label_parsed as RMSE with a real subscript.
#' The defining formulas used to ride along in the strip (sqrt(tr M) and
#' (det M)^(1/8)); they now live in the paper and the report's Methods section
#' only, since the subtitle that defined M is gone from the figure.
.measure_levels <- function(x)
  factor(x, levels = c("RMSE1", "RMSE2"), labels = c("RMSE[1]", "RMSE[2]"))

#' The facet layout Figures 4/7 and 5/8 share
#'
#' With several models the sub-quantity goes down the rows and the models
#' across; with one model that would be a single tall column, so it transposes
#' to one row. facet_wrap rather than facet_grid in the transposed case,
#' because facet_grid frees the y scale per ROW and side-by-side panels on very
#' different scales need it free per PANEL. See plot_rmse_theta().
.measure_facets <- function(one_model) {
  if (one_model)
    facet_wrap(~ model_lab + measure, nrow = 1, scales = "free_y",
               labeller = labeller(measure = label_parsed))
  else
    facet_grid(measure ~ model_lab, scales = "free_y",
               labeller = labeller(measure = label_parsed))
}
.target_facets <- function(one_model) {
  if (one_model)
    facet_wrap(~ model_lab + parameter, nrow = 1, scales = "free_y")
  else
    facet_grid(parameter ~ model_lab, scales = "free_y")
}

# Figure 4's panels are twice as tall as wide; Figure 5's are square. Note this
# FIXES the panel shape: the device has to be the matching shape, or ggplot
# shrinks the panels to fit and leaves white bands down both sides. The export
# and report sizes in shiny_server.R / the Rmd templates follow from these.
.RMSE_PANEL_ASPECT   <- 2
.TARGET_PANEL_ASPECT <- 1

#' Figure 3's body: Pr(acceptable estimate) as grouped bars, one group per n
#'
#' Shared by the single-model tab and the M1-M4 sweep, which differ only in how
#' many panels the facet has. One builder is what keeps them uniform — before
#' this the single-model form was a line chart, so the two views of the same
#' quantity looked nothing like each other.
#'
#' Figure 6 reuses it too, with the bars grouped by DESIGN instead of by
#' method — same quantity, same shape, one contrast swapped for another.
#'
#' @param df Frame carrying n, Pr_Ascertained and the grouping column; the
#'           caller adds model_lab and facets on it.
#' @param by Which contrast the bars show: "method" (Figure 3) or "design"
#'           (Figure 6).
.existence_bars <- function(df, by = c("method", "design")) {
  by  <- match.arg(by)
  key <- switch(by,
                method = list(levels = METHOD_LEVELS, colours = METHOD_COLORS,
                              name = "Method"),
                design = list(levels = DESIGN_LEVELS, colours = DESIGN_COLORS,
                              name = "Design"))
  df <- df |>
    filter(is.finite(Pr_Ascertained)) |>
    mutate(.grp  = factor(.data[[by]], levels = key$levels),
           n_lab = factor(paste0("n=", n),
                          levels = paste0("n=", sort(unique(n)))))

  ggplot(df, aes(x = n_lab, y = Pr_Ascertained, fill = .grp)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    # Leading zero dropped: the whole column is probabilities, and four panels
    # across leaves no width to spend on a digit that carries nothing.
    geom_text(aes(label = sub("^0\\.", ".", sprintf("%.2f", Pr_Ascertained))),
              position = position_dodge(width = 0.8), vjust = -0.4,
              size = 2.5, fontface = "bold") +
    scale_fill_manual(values = key$colours, breaks = key$levels) +
    # The headroom is only there to hold the value labels, so it is cut to what
    # they need: 1.05 rather than 1.1, and the default 5% padding replaced by
    # 2% at the top and none at the bottom. Bars belong ON the axis line, and
    # the old settings left a visible empty band under the facet strip.
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.1),
                       expand = expansion(mult = c(0, 0.02))) +
    # "Acceptable", not "finite": the bar is Pr_Ascertained, which requires all
    # three tests at the top of this file, and finiteness is only the first of
    # them. The old label named that one test and was outright wrong on the
    # FMLE arm, where Pr(finite) is 1.0000 in all sixteen cells — every point
    # those bars fall short of 1 is the sign constraints or the stability cap.
    # "Exists" is also a term of art here (Albert & Anderson, Silvapulle, cited
    # in the paper for existence of the MLE), so reusing it for the full
    # acceptance rule collided with the paper's own Section 2.4.1.
    # The rule itself belongs in the figure caption, not on the axis: a title
    # long enough to state it clips when the figure is scaled to the text
    # column, which is why .existence_labels() stopped being called.
    labs(x = "Sample size", y = "Pr(acceptable estimate)",
         fill = key$name) +
    theme_bw() +
    # The title stays ON the legend here, unlike Figures 1 and 2: it is what
    # the two colours mean, and a horizontal guide puts it to the left of the
    # keys, so the row reads "Method [ ] MLE [ ] FMLE".
    theme(strip.text         = element_text(face = "bold"),
          legend.position    = "top",
          legend.direction   = "horizontal",
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"),
          legend.box.margin  = margin(0, 0, 2, 0))
}

#' Common x-axis / theme for the sample-size curves
.n_curve_layers <- function(n_vals) {
  list(
    geom_line(),
    geom_point(size = 2),
    scale_x_continuous(breaks = sort(unique(n_vals))),
    theme_bw()
  )
}

#' Title and subtitle for the existence plots
#'
#' Single source of truth so plot_existence(), plot_existence_grid(),
#' plot_existence_designs() and the UI can never drift from what
#' passes_filter() is actually doing.
#'
#' The title keeps the paper's Figure 3 wording. What it counts is
#' N_Ascertained — the same number every table reports — but "Pr(estimate
#' exists)" is what the figure is called in Section 3.2 and changing it would
#' cost more in cross-referencing than it buys in precision.
#'
#' @param stability_lim The |target| cap the run actually used, for the
#'   subtitle. Defaults to DEFAULT_STABILITY_LIM so an analysis script that
#'   does not track it still prints something true of a default run; the app
#'   passes the value its run was given.
#' @return list(title, subtitle)
.existence_labels <- function(stability_lim = DEFAULT_STABILITY_LIM) {
  # Kept short: the subtitle is drawn at a fixed size and a long one is clipped
  # in the report, where the figure is scaled to the text column.
  list(
    title    = "Pr(estimate exists)",
    subtitle = paste0("Both methods: finite estimate & monotone ",
                      "(theta2 > 0, theta4 > 0) & all |targets| <= ",
                      format(stability_lim, trim = TRUE))
  )
}

#' Word for the replicates that survived the `exists` filter
#'
#' Figures 4 and 5 are computed on that same subset, so their subtitles say so
#' in the same language the tables use.
.kept_word <- function() "ascertained"

#' Pr(acceptable estimate) by estimation method, one model (Figure 3)
#'
#' The same grouped bars as the M1-M4 sweep, over a single facet whose strip
#' names the model — the figure carries no title, so without the strip nothing
#' on it would say which model it is.
#'
#' @param exist_df data.frame from compute_existence()
#' @param model    CR efficacy model key, for the facet strip (optional)
#' @param stability_lim Accepted for call-site compatibility with the sweep
#'   form; the acceptance rule is no longer printed on the figure itself.
#' @return ggplot object
plot_existence <- function(exist_df, model = NULL,
                           stability_lim = DEFAULT_STABILITY_LIM) {
  named <- !is.null(model) && !is.na(model)
  if (named) exist_df$model_lab <- .model_facet(model)
  p <- .existence_bars(exist_df)
  if (named) p <- p + facet_wrap(~ model_lab)
  p
}

#' RMSE1 / RMSE2 of theta-hat vs total sample size, one model (Figure 4)
#'
#' The sweep's layout TRANSPOSED: measures side by side rather than stacked.
#' Same panels, same 2:1 shape, same strips — but one model is a single column
#' of the sweep's layout, which at a fixed 2:1 aspect is a tall narrow strip
#' that suits no page. Two across is 6.5 x 6.6 in, the same frame the sweep
#' fills. The model still gets a strip of its own, on the right: the figure has
#' no title, so nothing else on it would say which model this is.
#'
#' @param rmse_df data.frame from compute_rmse_theta()
#' @param model   CR efficacy model key, for the facet strip (optional)
#' @return ggplot object
plot_rmse_theta <- function(rmse_df, model = NULL) {
  long <- rmse_df |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure   = .measure_levels(measure),
           method    = factor(method, levels = METHOD_LEVELS),
           model_lab = if (is.null(model) || is.na(model)) "" else .model_facet(model))

  # A (method, n) cell with too few usable replicates has a singular MSE matrix
  # and yields NA. ggplot would only warn, but app.R runs options(warn = 2), so
  # that warning is fatal — drop such rows explicitly and name them.
  bad  <- long |> filter(!is.finite(value)) |> distinct(method, n)
  long <- long |> filter(is.finite(value))

  ggplot(long, aes(x = n, y = value, colour = method, shape = method,
                   group = method)) +
    .method_curves(rmse_df$n) +
    # facet_wrap over BOTH variables, not facet_grid(model_lab ~ measure):
    # facet_grid frees the y scale per ROW, so with the measures side by side
    # in one row they would share a scale — and RMSE2 (~0.3) flattens to
    # nothing against RMSE1 (~1.4). facet_wrap frees it per panel. The cost is
    # that the model name repeats over both panels, on its own strip line.
    facet_wrap(~ model_lab + measure, nrow = 1, scales = "free_y",
               labeller = labeller(measure = label_parsed)) +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = expression(RMSE(theta))) +
    theme(aspect.ratio = .RMSE_PANEL_ASPECT)
}

#' RMSE of the plug-in target doses vs total sample size, one model (Figure 5)
#'
#' The sweep's layout transposed, as in Figure 4: the three targets side by
#' side rather than stacked, so one model fills a page-shaped frame instead of
#' a narrow column. facet_wrap over both variables, not facet_grid — see
#' plot_rmse_theta() for why the y scale has to be free per PANEL.
#'
#' @param oc    data.frame from compute_oc()
#' @param model CR efficacy model key, for the facet strip (optional)
#' @return ggplot object
plot_rmse_targets <- function(oc, model = NULL) {
  df <- oc |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")),
           method    = factor(method, levels = METHOD_LEVELS),
           model_lab = if (is.null(model) || is.na(model)) "" else .model_facet(model))

  bad <- df |> filter(!is.finite(RMSE)) |> distinct(method, n)
  df  <- df |> filter(is.finite(RMSE))

  ggplot(df, aes(x = n, y = RMSE, colour = method, shape = method,
                 group = method)) +
    .method_curves(df$n) +
    facet_wrap(~ model_lab + parameter, nrow = 1, scales = "free_y") +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = "RMSE (log-dose)") +
    theme(aspect.ratio = .TARGET_PANEL_ASPECT)
}


#' Plot the THEORETICAL trinomial response curves pi1, pi2, pi3 vs log-dose,
#' faceted by contingent-response efficacy model (M1-M4), using theta_true
#' directly. Purely analytic — no simulation is involved, so this can be
#' recomputed instantly whenever theta, Gamma/Delta, or the design change.
#'
#' pi1(d) = (1 - G(z1)) * (1 - F(z2))   -- neutrality
#' pi2(d) = G(z1) * (1 - F(z2))         -- success (efficacy without toxicity)
#' pi3(d) = F(z2)                       -- toxicity  (F is always logistic)
#'
#' @param theta_true True parameter vector length-4
#' @param Gamma      Toxicity threshold (default 0.2)
#' @param Delta      Neutrality threshold (default 0.2)
#' @param x_k        Study design dose levels (e.g. from the Doses tab).
#'                    Drawn as vertical bars labelled with rho_k.
#' @param rho_k      Allocation proportions at x_k (same length as x_k).
#'                    Bar height = rho_k, on the shared 0-1 probability axis.
#' @param x_L        Lower bound of the design space (dose_min), optional.
#'                    When supplied together with x_U, drawn as a solid
#'                    d_min/d_max reference marker (matching the Sensitivity
#'                    function tab's convention) and folded into the
#'                    auto-range anchors so it stays in view — does NOT
#'                    override the dose-grid/axis bounds themselves.
#' @param x_U        Upper bound of the design space (dose_max), optional.
#' @param dose_grid  Numeric vector of log-doses to evaluate, shared across
#'                    all model facets. If NULL, derived from x_k + each
#'                    model's target doses (+ x_L/x_U, if supplied).
#' @param models     Registry keys to facet over (default all of "M1".."M4")
#' @param designs    Optional named list keyed by model key, each
#'                    list(x = doses, rho = weights) — used by Model Comparison
#'                    mode to draw EACH model's own D-LORD in its own facet,
#'                    as the paper's Figure 1 does (its bars and weights differ
#'                    panel to panel). Overrides x_k/rho_k when supplied; a
#'                    NULL entry means that model has no design (ill-posed) and
#'                    its facet simply gets no bars.
#' @return ggplot object
plot_pi_theoretical <- function(theta_true,
                                Gamma     = 0.2,
                                Delta     = 0.2,
                                x_k       = NULL,
                                rho_k     = NULL,
                                x_L       = NULL,
                                x_U       = NULL,
                                dose_grid = NULL,
                                models    = PAPER_MODEL_KEYS,
                                designs   = NULL,
                                truth     = NULL,
                                tox       = "logit") {
  # truth: a "cr_truth" (robustness.R), or a list of them named by model when
  #   the facets have different truths. Adds its curves dashed and its target
  #   doses as hollow circles. NULL draws the figure exactly as before.
  truth_of <- function(mk) {
    if (is.null(truth)) NULL
    else if (inherits(truth, "cr_truth")) truth
    else truth[[mk]]
  }

  comp_colors <- c(pi1 = "#2c7fb8",   # blue   - neutrality
                   pi2 = "#27ae60",   # green  - success
                   pi3 = "#c0392b")   # red    - toxicity

  # --- Target doses per model (closed-form / root-finding; no simulation) --
  targets_all <- do.call(rbind, lapply(models, function(mk) {
    m  <- with_tox_link(mk, tox)
    tt <- get_target_doses(theta_true, Gamma = Gamma, Delta = Delta, model = with_tox_link(mk, tox))
    data.frame(
      model_lab = .model_facet(mk),
      label     = c("MED", "OBD", "MTD"),
      d         = as.numeric(tt[c("MinED", "OBD", "MTD")]),
      color     = c(comp_colors[["pi1"]], comp_colors[["pi2"]], comp_colors[["pi3"]]),
      stringsAsFactors = FALSE
    )
  }))

  # --- The truth's target doses, placed on the curve that defines each ------
  truth_marks <- do.call(rbind, lapply(models, function(mk) {
    tr <- truth_of(mk)
    if (is.null(tr)) return(NULL)
    tt <- targets_from_truth(tr, Gamma = Gamma, Delta = Delta)
    d  <- as.numeric(tt[c("MinED", "OBD", "MTD")])
    ok <- is.finite(d)
    if (!any(ok)) return(NULL)
    data.frame(
      model_lab = .model_facet(mk),
      d     = d[ok],
      y     = vapply(which(ok), function(i)
                     unname(tr$probs(d[i])[1, i]), numeric(1)),
      color = unname(comp_colors[c("pi1", "pi2", "pi3")])[ok],
      stringsAsFactors = FALSE
    )
  }))

  # --- Shared dose grid (same x-range in every facet) -----------------------
  has_bounds <- !is.null(x_L) && !is.null(x_U) && is.finite(x_L) && is.finite(x_U) && x_U > x_L
  # In comparison mode the doses come from the per-model designs, not x_k, so
  # the shared grid has to be anchored on those instead or the bars fall off it.
  anchor_doses <- if (!is.null(designs)) {
    unlist(lapply(designs, function(d) if (is.null(d)) NULL else d$x), use.names = FALSE)
  } else x_k
  if (is.null(dose_grid)) {
    anchors   <- c(anchor_doses, targets_all$d, truth_marks$d,
                   if (has_bounds) c(x_L, x_U))
    anchors   <- anchors[is.finite(anchors)]
    rng       <- if (length(anchors)) range(anchors) else c(-2, 6)
    pad       <- max(0.25 * diff(rng), 1)
    dose_grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 250)
  }

  # --- Curves per model on the shared grid ----------------------------------
  curves_all <- do.call(rbind, lapply(models, function(mk) {
    m  <- with_tox_link(mk, tox)
    z1 <- theta_true[1] + theta_true[2] * dose_grid
    z2 <- theta_true[3] + theta_true[4] * dose_grid
    G  <- m$G(z1)
    Fz <- .tox_p(m, z2)
    data.frame(
      model_lab = .model_facet(mk),
      d   = dose_grid,
      pi1 = (1 - G) * (1 - Fz),
      pi2 = G * (1 - Fz),
      pi3 = Fz
    )
  })) |>
    tidyr::pivot_longer(c(pi1, pi2, pi3), names_to = "component", values_to = "pi_val") |>
    dplyr::mutate(color = unname(comp_colors[component]))

  model_labs <- unique(curves_all$model_lab)

  truth_curves <- do.call(rbind, lapply(models, function(mk) {
    tr <- truth_of(mk)
    if (is.null(tr)) return(NULL)
    P <- tr$probs(dose_grid)
    data.frame(
      model_lab = .model_facet(mk),
      d         = rep(dose_grid, 3),
      pi_val    = as.numeric(P),
      component = rep(c("pi1", "pi2", "pi3"), each = length(dose_grid)),
      color     = rep(unname(comp_colors), each = length(dose_grid)),
      stringsAsFactors = FALSE
    )
  }))

  # --- Design doses (from the Doses tab) — same across all model facets ---
  # Drop blank / half-added rows (a freshly inserted table row has dose = NA
  # until the user types a value); an NA bar would make geom_col emit a
  # "removed rows" warning, fatal under the app's options(warn = 2).
  design_df <- NULL
  if (!is.null(designs)) {
    # Per-model D-LORD: one design per facet, so the bars and their rho labels
    # differ across panels (paper Figure 1). Models with no design (M3 when its
    # information diverges inside the domain) contribute no rows and get no bars.
    rows <- lapply(models, function(mk) {
      d <- designs[[mk]]
      if (is.null(d) || is.null(d$x)) return(NULL)
      keep <- is.finite(d$x) & is.finite(d$rho)
      if (!any(keep)) return(NULL)
      data.frame(model_lab = .model_facet(mk),
                 dose = d$x[keep], rho = d$rho[keep])
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows)) design_df <- do.call(rbind, rows)
  } else if (!is.null(x_k) && length(x_k) > 0) {
    rho_vec <- if (!is.null(rho_k) && length(rho_k) == length(x_k)) rho_k
               else rep(NA_real_, length(x_k))
    keep    <- is.finite(x_k) & is.finite(rho_vec)
    if (any(keep)) {
      design_df <- do.call(rbind, lapply(model_labs, function(ml) {
        data.frame(model_lab = ml, dose = x_k[keep], rho = rho_vec[keep])
      }))
    }
  }
  bar_width <- diff(range(dose_grid)) / 45

  # --- MED/MTD threshold connectors: a horizontal dotted segment at the
  # threshold (Delta/Gamma) reaching from the side where that curve is most
  # informative in to where it meets the defining curve (pi1 for MED, pi3
  # for MTD) at the target dose. MED's pi1 is decreasing, so its Delta line
  # runs in from the left (low-dose) edge; MTD's pi3 is increasing, so its
  # Gamma line runs in from the right (high-dose) edge, ending at MTD. All
  # three targets (MED, OBD, MTD) get a full-height vertical reference line
  # (OBD has no threshold to connect to, since it's an argmax rather than a
  # level-crossing, so it only gets the vertical line).
  # --- The header key strip -------------------------------------------------
  # Everything above the panels is ONE horizontal row: three line keys for the
  # curves, a grey square key for the design doses, then the two reference
  # levels as plain text. The "|" separators are part of the labels, and the
  # Gamma/Delta text is glued onto the last label rather than being a legend
  # entry of its own, because it has no glyph to sit next to.
  #
  # It takes two scales, not one: the curve colours ride on scale_color_identity
  # (the target lines and dose labels reuse them), and the bar rides on
  # scale_fill_identity. A single legend would draw BOTH glyphs on every key.
  KEY_SEP  <- "  |  "
  # Plotmath for the two reference levels, not the literal codepoints U+0393
  # and U+0394. ragg (the on-screen PNG device) has no glyph for them in the
  # default font and draws a tofu box; cairo (the PDF export) resolves them
  # from Arial, so the screen and the export disagreed. Gamma/Delta typeset
  # the same way on every device, like the pi[k] keys below.
  refs_math <- sprintf('Gamma * "=" * "%s" * "%s" * Delta * "=" * "%s"',
                       format(Gamma), KEY_SEP, format(Delta))
  has_bars <- !is.null(design_df)

  # PLOTMATH, not the literal Unicode subscripts "π₁ π₂ π₃". Same trap as
  # d[min]/d[max] below, and it only shows up in the submission export: the
  # default sans resolves to Arial, which has no U+2081-2083, and cairo (the
  # PDF device) does NOT fall back per glyph the way ragg does. ragg draws the
  # subscript from Tahoma, so the screen and the report look right while the
  # exported PDF drew a tofu box in every key. pi[k] sidesteps the glyph
  # entirely — plotmath typesets the subscript by scaling and lowering the
  # ordinary digit — so it renders on every device AND keeps the figure in
  # Arial, which is what T&F's artwork checklist asks for.
  #
  # `*` rather than `~` between the two parts: `~` inserts a space, and the
  # text already carries its own leading one.
  # pi_2 is the probability of a SUCCESS (efficacy without toxicity), not the
  # conditional efficacy probability G(z_1); the text of the paper and of the
  # tab label both say success, so the key must not say efficacy.
  curve_txt <- paste0(c(" (neutrality)", " (success)", " (toxicity)"), KEY_SEP)
  curve_math <- sprintf('pi[%d] * "%s"', seq_along(curve_txt), curve_txt)
  # With no design there is no square key, so the reference levels have to
  # ride on the last curve label instead or they would vanish with it.
  if (!has_bars) curve_math[3] <- paste0(curve_math[3], " * ", refs_math)
  curve_labs <- parse(text = curve_math)
  bar_lab    <- parse(text = sprintf('"doses" * "%s" * %s', KEY_SEP, refs_math))

  x_min <- min(dose_grid)
  x_max <- max(dose_grid)
  # How far the d_min / d_max labels sit inside their own boundary line — the
  # same fraction of the panel the Sensitivity function tab uses, so the gap
  # looks the same in both figures.
  label_inset <- 0.008 * (x_max - x_min)
  connectors_df <- targets_all[targets_all$label %in% c("MED", "MTD"), ]
  connectors_df$threshold <- ifelse(connectors_df$label == "MED", Delta, Gamma)
  connectors_df$x_start   <- ifelse(connectors_df$label == "MED", x_min, x_max)

  p <- ggplot() +
    # d_min/d_max design-space boundary markers (solid line + square + label),
    # matching the Sensitivity function tab's convention. Optional — only
    # drawn when both bounds are supplied. Drawn first so the design-dose
    # bars (below) sit on top, rather than the boundary line/marker cutting
    # across the bars.
    { if (has_bounds)
      geom_vline(xintercept = c(x_L, x_U), linewidth = 0.6)
    } +
    { if (has_bounds)
      geom_point(data = data.frame(d = c(x_L, x_U)), aes(x = d, y = 0), shape = 15, size = 1.8)
    } +
    # parse = TRUE, so "d[min]" is typeset with a real subscript. NOT the
    # Unicode subscript letters: U+1D62 and friends are absent from the default
    # Windows sans font and come out as tofu boxes in the submission export.
    { if (has_bars)
      geom_col(data = design_df, aes(x = dose, y = rho, fill = "grey60"),
               width = bar_width, color = "grey40")
    } +
    geom_line(data = curves_all,
              aes(x = d, y = pi_val, color = color, group = component),
              linewidth = 0.9) +
    # AFTER the curves, not before: a rho value sits at the top of its bar,
    # which is exactly where a pi curve tends to run, and drawn first it came
    # out with the curve struck through it. Its translucent plate now covers
    # the curve instead.
    { if (!is.null(design_df) && !all(is.na(design_df$rho)))
      geom_label(data = design_df,
                 aes(x = dose, y = rho, label = sprintf("%.3f", rho)),
                 vjust = -0.4, size = 2.8, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD)
    } +
    # 2.8, matching the rho values above: the plotmath "d" is drawn at exactly
    # the size it is given — measured, same ink height as plain text — but
    # losing the "_min" suffix made a label that was always a notch smaller
    # than the value labels look smaller still.
    #
    # At the TOP of the panel, as on the Sensitivity function tab, not in the
    # bottom row with the targets: they mark full-height lines so either end
    # reads the same, and d_min can be within half a label of a low MED (M4:
    # -1.20 against -0.67), which at this size collides outright. After the
    # curves for the same reason the rho values are: M3's pi1 runs flat at 1.0
    # straight through this row.
    { if (has_bounds)
      # bold() INSIDE the expression, not fontface = "bold": plotmath ignores
      # the gpar fontface and draws the label plain.
      #
      # Turned inward and offset off the boundary rule, the same template as the
      # Sensitivity function tab. The inset is the same FRACTION of the panel
      # there and here, so the visual gap matches even though this panel spans
      # far more than [d_min, d_max].
      geom_label(data = data.frame(d = c(x_L + label_inset, x_U - label_inset),
                                   label = c("bold(d[min])", "bold(d[max])"),
                                   hj = c(0, 1)),
                 aes(x = d, y = 1.0, label = label, hjust = hj),
                 size = 2.8, vjust = 1, parse = TRUE,
                 fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD)
    } +
    geom_vline(data = targets_all,
               aes(xintercept = d, color = color),
               linetype = "dotted", linewidth = 0.6, show.legend = FALSE) +
    geom_segment(data = connectors_df,
                 aes(x = x_start, xend = d, y = threshold, yend = threshold, color = color),
                 linetype = "dotted", linewidth = 0.6, show.legend = FALSE) +
    geom_label(data = targets_all,
               aes(x = d, y = -0.06, label = sprintf("%s\n%.2f", label, d), color = color),
               size = 2.6, vjust = 1, lineheight = 0.85, fontface = "bold",
               fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD,
               show.legend = FALSE) +
    facet_wrap(~ model_lab, ncol = 2) +
    # The curve colours are carried in the data as hex, because the target
    # lines, connectors and dose labels all reuse them. The identity scale can
    # still draw a key: give it the three curve colours as breaks and name
    # them. Every layer other than geom_line opts out with show.legend = FALSE,
    # or the key would be a dotted line inside a label box.
    scale_color_identity(
      guide  = guide_legend(order = 1),
      name   = NULL,
      breaks = unname(comp_colors[c("pi1", "pi2", "pi3")]),
      labels = curve_labs) +
    # The square wants a square key box. The wide box the line keys need leaves
    # room to its left, which ggplot fills with a stub of the underlying bar.
    { if (has_bars)
      scale_fill_identity(
        guide  = guide_legend(
          order = 2,
          theme = theme(legend.key.width = unit(1, "lines"))),
        name   = NULL,
        breaks = "grey60",
        labels = bar_lab)
    } +
    scale_y_continuous(limits = c(-0.14, 1.02), breaks = seq(0, 1, 0.2)) +
    coord_cartesian(clip = "off") +
    labs(
      x = "log(Dose)",
      y = "Probability (neutrality/success/toxicity)"
    ) +
    theme_bw() +
    theme(plot.margin  = margin(8, 12, 16, 8),
          strip.text   = element_text(face = "bold"),
          legend.position    = "top",
          legend.box         = "horizontal",
          legend.direction   = "horizontal",
          legend.title       = element_blank(),
          legend.text        = element_text(size = rel(0.9)),
          legend.key.width   = unit(1.4, "lines"),
          # The key is TWO guide boxes — the curves on scale_color_identity,
          # the dose square on scale_fill_identity. The space to the square's
          # LEFT is this, set between the boxes; the space to its RIGHT is the
          # key-to-label gap inside its own box. Different properties, so they
          # do not match by default: at ggplot's 11 pt the square sat more than
          # twice as far from the preceding "|" as from its own "doses".
          # Measured off the guide grob at 400 dpi, 6 pt evens them up — 43 px
          # against 45 px. Figure 2's key has the same two-box structure but
          # separates with KEY_GAP (four spaces, no rule) rather than KEY_SEP,
          # so its left gap is wider and this value does not transfer.
          legend.spacing.x   = unit(6, "pt"),
          legend.margin      = margin(0, 0, 0, 0),
          # Not negative: the key row would then overlap the facet strip, and
          # the strip's grey shows through the gap between the two legend
          # boxes as a stray rule under the "doses" key.
          legend.box.spacing = unit(2, "pt"),
          legend.box.margin  = margin(0, 0, 2, 0))

  # Added as separate layers so that without a truth the figure is untouched.
  if (!is.null(truth_curves)) {
    p <- p +
      geom_line(data = truth_curves,
                aes(x = d, y = pi_val, color = color, group = component),
                linewidth = 0.8, linetype = "dashed", show.legend = FALSE) +
      labs(caption = paste("Solid curves and dotted target lines: assumed at",
                           "the nominal \u03b8.\nDashed curves and circles at",
                           "MED / OBD / MTD: the true mechanism."))
    if (!is.null(truth_marks))
      p <- p + geom_point(data = truth_marks, aes(x = d, y = y, color = color),
                          shape = 21, fill = "white", size = 2.6, stroke = 1.1,
                          show.legend = FALSE)
  }

  p
}


#' Plot the GET sensitivity function for the restricted D-optimal design
#' (D-LORD) at the currently selected efficacy model, confirming its local
#' optimality: phi(d) <= 0 for d in [x_L, MTD], with equality exactly at the
#' design's support points (black triangles). Purely analytic (one small
#' internal optimization to find the D-LORD, no simulation).
#'
#' Matching the paper's Figure 2: the curve itself is only drawn over the
#' restricted domain [x_L, MTD] where the theorem applies (it is not defined/
#' meaningful beyond the design's own support points), while the axis spans
#' the full design space [x_L, x_U] with a little breathing room past each
#' end — so d_max appears as a reference boundary with visible blank space
#' between it and where the curve stops at MTD, rather than the curve
#' extending (or being clamped) all the way out to d_max.
#'
#' @param theta_true True parameter vector length-4
#' @param x_L        Lower bound of the design space (dose_min)
#' @param x_U        Upper bound of the design space (dose_max)
#' @param Gamma      Toxicity threshold (default 0.2)
#' @param Delta      Neutrality threshold (default 0.2)
#' @param model      CR efficacy model: "M1".."M4" (default "M1")
#' @return ggplot object
plot_sensitivity <- function(theta_true, x_L, x_U, Gamma = 0.2, Delta = 0.2,
                             model = "M1") {
  m       <- resolve_model(model)
  design  <- solve_dlord(theta_true, x_L = x_L, Gamma = Gamma, model = model)
  targets <- get_target_doses(theta_true, Gamma = Gamma, Delta = Delta, model = model)
  # From the solver, not design$x[3]: the support size is not fixed at 3.
  mtd     <- design$mtd

  # Curve is only meaningful/defined on the restricted domain [x_L, MTD] —
  # the design's own support points — NOT the full [x_L, x_U] design space.
  d_grid   <- seq(x_L, mtd, length.out = 300)
  phi      <- sensitivity_function(d_grid, design, theta_true, model)
  curve_df <- data.frame(d = d_grid, phi = phi)

  design_phi <- sensitivity_function(design$x, design, theta_true, model)
  design_df  <- data.frame(d = design$x, rho = design$rho, phi = design_phi)

  comp_colors <- c(MED = "#2c7fb8", OBD = "#27ae60", MTD = "#c0392b")
  target_df <- data.frame(
    label = c("MED", "OBD", "MTD"),
    d     = as.numeric(targets[c("MinED", "OBD", "MTD")]),
    color = unname(comp_colors[c("MED", "OBD", "MTD")]),
    stringsAsFactors = FALSE
  )

  # A target can be undefined at this theta (no dose reaches Delta, say). Drop
  # it rather than draw a label reading "MED NA" over a line at x = NA.
  target_df <- target_df[is.finite(target_df$d), , drop = FALSE]

  # One facet over a single model, purely so the strip names it. With the title
  # gone the model is otherwise nowhere on the figure — Figure 1's single-model
  # form solves this the same way, and it keeps the two tabs looking alike.
  mlab <- .model_facet(model)
  curve_df$model_lab  <- mlab
  design_df$model_lab <- mlab
  target_df$model_lab <- mlab

  y_lo  <- min(-1.2, 1.15 * min(curve_df$phi, na.rm = TRUE))
  # y_hi must track the actual maximum, not just assume phi <= 0. A converged
  # D-LORD touches 0 and no more, but a design that fails the equivalence
  # theorem can peak far above it — clamping the axis at 0.3 drew that case as
  # a curve vanishing off the top of the panel, which read as a plot bug
  # rather than as the optimality failure it actually was.
  phi_hi <- max(curve_df$phi, na.rm = TRUE)
  y_hi   <- max(0.3, 0.15 * abs(y_lo), 1.1 * phi_hi)
  y_lab <- y_lo * 0.85    # row for MED/OBD/MTD/d_min/d_max labels, below y=0

  # The D-LORD is defined on [x_L, MTD], which need not sit inside the declared
  # design space — solve_dlord() never sees x_U. When the theta-implied MTD
  # exceeds d_max the curve and its upper support points would fall outside a
  # [x_L, x_U] axis, so the axis is widened to cover MTD and the overrun is
  # called out in the caption, rather than the design being silently clipped
  # out of view. Shipped Scenario C is exactly this case (MTD 6.87 > d_max).
  over  <- mtd > x_U
  x_hi  <- max(x_U, mtd)
  pad   <- 0.04 * (x_hi - x_L)   # small margin beyond dmin/dmax to the panel edge
  # How far the d_min / d_max labels sit inside their own boundary line: about
  # twice that line's own width at the 6.5 in submission size, which is a
  # fraction of a percent of the panel rather than the 2% first tried. It has
  # to be a FRACTION and not an absolute dose, because Figure 1's panel spans
  # far more than [d_min, d_max] and a shared absolute offset would read as two
  # different gaps; Figure 1 uses the same fraction of its own panel.
  label_inset <- 0.008 * (x_hi - x_L)

  cap_lines <- c(
    # Kept short and hard-wrapped: ggplot does not wrap captions, and a single
    # long line is silently clipped at the panel's right edge.
    if (over) sprintf(
      paste0("Note: MTD (%.2f) exceeds d_max (%.2f), so the D-LORD support runs\n",
             "past the declared dose range. Axis widened to show it in full."),
      mtd, x_U),
    # A converged D-LORD has max phi ~ 0. Anything materially above that means
    # the solver did not reach the optimum, and the curve genuinely does breach
    # the theorem's bound — say so instead of drawing it plain.
    if (isTRUE(phi_hi > 1e-4)) sprintf(
      paste0("WARNING: max phi = %.3g > 0 — this design does NOT satisfy the\n",
             "General Equivalence Theorem and is not D-optimal."),
      phi_hi)
  )
  cap <- if (length(cap_lines)) paste(cap_lines, collapse = "\n") else NULL

  # --- The header key strip -------------------------------------------------
  # One centred row above the panel, built the same way as Figure 1's: the
  # curve rides on scale_color_identity (the target lines and their labels
  # already carry their colours as data, so that scale is taken anyway) and the
  # support markers ride on scale_shape_identity. It has to be two guides, not
  # one — a single legend draws EVERY included layer's glyph on EVERY key, so
  # both entries would come out as a line with a triangle sitting on it.
  KEY_GAP <- "    "

  p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    geom_vline(xintercept = c(x_L, x_U), linewidth = 0.6) +   # solid: d_min/d_max
    geom_vline(xintercept = mtd, color = comp_colors[["MTD"]],
               linetype = "dashed", linewidth = 0.6) +
    geom_line(data = curve_df, aes(x = d, y = phi, color = "black"),
              linewidth = 0.9) +
    geom_point(data = design_df, aes(x = d, y = phi, shape = 17), size = 3.5) +
    # Label every support point that is NOT already named by a reference line
    # below (d_min / d_max / MTD). The support is no longer guaranteed to be
    # three points with the first at d_min and the last at MTD, so this cannot
    # just hard-code row 2.
    geom_label(data = design_df[!apply(
                 abs(outer(design_df$d, c(x_L, x_U, mtd), "-")) < 1e-3, 1, any),
                 , drop = FALSE],
               aes(x = d, y = phi, label = sprintf("%.2f", d)),
               vjust = -1.1, size = 3, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    # MTD is excluded here, not forgotten: the dashed red line above IS the
    # MTD, and a dotted line at the same dose only muddies it. MTD still gets
    # its label in the row below.
    geom_vline(data = target_df[target_df$label != "MTD", , drop = FALSE],
               aes(xintercept = d, color = color),
               linetype = "dotted", linewidth = 0.6, show.legend = FALSE) +
    # Matching Figure 1: name over value, bold, on the borderless white plate.
    geom_label(data = target_df,
               aes(x = d, y = y_lab, label = sprintf("%s\n%.2f", label, d), color = color),
               size = 2.6, vjust = 1, lineheight = 0.85, fontface = "bold",
               fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD,
               show.legend = FALSE) +
    # geom_label, not annotate(): annotate() drops the border argument, so these
    # two came out as the only labels on the figure with a visible border box.
    #
    # At the TOP of the panel, not in the bottom row with the targets. They mark
    # full-height lines, so either end reads the same — but d_min and a low MED
    # can be only a few tenths of a log-dose apart (M4: -1.20 against -0.67) and
    # at 6.5 in the two labels ran into each other.
    # hjust turns them inward instead of centring them on the boundary: x_U is
    # the panel's right edge, and a centred "d_max" is half cut off by it. The
    # small inward offset on top of that lifts the glyphs off the boundary rule
    # rather than having them start hard against it.
    # size 3, matching the support-point dose values — the same reason Figure 1
    # matches its rho values.
    # bold() INSIDE the expression: plotmath ignores the gpar fontface.
    geom_label(data = data.frame(model_lab = mlab,
                                 d = c(x_L + label_inset, x_U - label_inset),
                                 label = c("bold(d[min])", "bold(d[max])"),
                                 hj = c(0, 1)),
               aes(x = d, y = y_hi * 0.92, label = label, hjust = hj),
               size = 3, vjust = 1, parse = TRUE,
               fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    facet_wrap(~ model_lab) +
    # Every colour-mapped layer other than the curve opts out, or the key would
    # be a dotted reference line inside a label box.
    scale_color_identity(
      guide  = guide_legend(order = 1),
      name   = NULL,
      breaks = "black",
      labels = paste0("sensitivity curve", KEY_GAP)) +
    # The triangle wants a square key box; the wide box the line key needs
    # would otherwise leave it floating well right of its own label.
    scale_shape_identity(
      guide  = guide_legend(
        order = 2,
        theme = theme(legend.key.width = unit(1, "lines"))),
      name   = NULL,
      breaks = 17,
      labels = "design points") +
    coord_cartesian(xlim = c(x_L - pad, x_hi + pad), ylim = c(y_lo, y_hi), clip = "off") +
    labs(
      caption  = cap,
      x = "log(Dose)",
      y = "sensitivity function value"
    ) +
    theme_bw() +
    theme(plot.margin   = margin(8, 12, 22, 8),
          strip.text    = element_text(face = "bold"),
          plot.caption  = element_text(size = 8, hjust = 0, color = "#b9770e"),
          legend.position    = "top",
          legend.box         = "horizontal",
          legend.direction   = "horizontal",
          legend.title       = element_blank(),
          legend.text        = element_text(size = rel(0.9)),
          legend.key.width   = unit(1.4, "lines"),
          legend.margin      = margin(0, 0, 0, 0),
          # Not negative: the key row would then sit on the facet strip, and the
          # strip's grey shows through the gap between the two legend boxes.
          legend.box.spacing = unit(2, "pt"),
          legend.box.margin  = margin(0, 0, 2, 0))

  p
}


# =============================================================================
# SECTION 5b — Model Comparison ("sweep all four links at once")
# =============================================================================
# The paper's Figures 1-5 each sweep M1-M4 in one grid. Section 3.2 simulates
# "a trial using D-LORD for the given model", i.e. EACH model on its OWN
# optimal design — visible in Figure 1, whose bars and rho labels differ from
# panel to panel (middle dose 2.32 / 1.73 / 2.16 / 0.99 for M1-M4). These
# helpers build that per-model view; the single-model plot functions above are
# unchanged and still drive the one-model-at-a-time tabs.

#' Model facet label, matching the paper's panel strips verbatim
#' ("M1: Logistic efficacy", "M2: Probit efficacy", ...). The trailing word is
#' the paper's, not decoration: M1-M4 are all "contingent response models" and
#' differ only in the CONDITIONAL EFFICACY link, which is what the strip names.
.model_facet <- function(mk, wrap = Inf) {
  m <- resolve_model(mk)
  s <- paste0(if (is.null(m$code)) mk else m$code, ": ", m$label)
  if (is.finite(wrap)) paste(strwrap(s, width = wrap), collapse = "\n") else s
}

# On-plot labels - the target-dose names, the design rho values, the d_min /
# d_max markers - sit inside the panel, where a curve, a gridline or a dotted
# reference line runs straight underneath them. A semi-transparent white plate
# keeps them legible without hiding what is behind. linewidth = 0 removes the
# border so it still reads as text rather than as a callout box, and the
# padding is tighter than geom_label's 0.25-line default so the plate hugs the
# glyphs.
#
# linewidth, not label.size: geom_label's border argument was renamed in
# ggplot2 3.5.0 and the old name warns. They mean the same thing and take the
# same units, but a pre-3.5.0 ggplot2 would ignore `linewidth` as an unknown
# parameter and draw the border back — the failure is a visible box round every
# label, not an error.
#
# NOTE for the submission export: this is transparency. PDF carries it
# natively, so these plates stay vector. They did NOT under the previous PS
# export — PostScript has no alpha model, so cairo rasterised them, and
# fallback_resolution had to be pinned at 1200 dpi to keep the patches inside
# the journal's line-art rule. Both are set in shiny_server.R.
LABEL_BG  <- grDevices::adjustcolor("white", alpha.f = 0.65)
LABEL_PAD <- unit(0.10, "lines")

# Facet strips in the four-model grids are wrapped, not truncated. A panel in a
# four-across grid is about 1.3 in wide once the axis and legend are taken out,
# and the old "M4: Negative extreme value efficacy" was far wider than that at
# any readable point size — ggplot silently CLIPS it, so the strip read
# "gative extreme value e". Wrapping plus a slightly smaller strip font fits
# the label whether the figure is drawn at 12 in for the screen or at 6.5 in
# for submission. .model_facet()'s default is unwrapped, so the single-model
# titles and the report's model_lab field are unaffected.
#
# 22, not 16: the widest strip is now "M4: Negative extreme" at 20 characters,
# and at the largest strip size in play — SCREEN_STRIP_GRID, 10 pt on screen —
# that is ~100 pt against a ~100 pt panel, so it just fits on one line. The
# export strips are smaller still (see .strip_theme below), so the screen is
# the binding case. The budget is 22 rather than 20 because strwrap() breaks a
# line that REACHES the width, not one that exceeds it — at 20 it still wrapped.
.STRIP_WRAP <- 22

# rel(0.8), NOT an absolute 8 pt. It was 8, which is what theme_bw's own
# rel(0.8) comes to at the base size the grids were originally drawn at — so
# the two agreed when it was written and silently stopped agreeing once the
# export base moved. Figure 1 sets only face = "bold" on its strips and keeps
# the inherited rel(0.8), so a fixed 8 pt here left Figures 2-8 with visibly
# larger strip titles than Figure 1 in the same document: 8 pt against 6.5 pt
# at the grid export base. Relative, it tracks whatever base the export uses
# and matches Figure 1 at every size.
#
# The screen path is unaffected either way — .screen_grid() sets an explicit
# SCREEN_STRIP_GRID afterwards, which wins over both.
.strip_theme <- function() theme(strip.text = element_text(size = rel(0.8),
                                                           lineheight = 1.05))
.facet_labs <- function(model) vapply(model, .model_facet, character(1),
                                      wrap = .STRIP_WRAP)

#' Solve the D-LORD for several models at once
#'
#' @return named list keyed by model key; each element is either
#'         list(x, rho, logdet, mtd, max_phi) from solve_dlord(), or
#'         list(error = <message>) when no D-optimal design exists for that
#'         model at this theta (see solve_dlord's well-posedness check).
#'         Callers must handle the error form — an ill-posed model must not
#'         abort the whole sweep, it just loses its panel.
solve_dlord_all <- function(theta_true, x_L, Gamma = 0.2,
                            models = PAPER_MODEL_KEYS, ..., tox = "logit") {
  out <- lapply(models, function(mk)
    tryCatch(solve_dlord(theta_true, x_L = x_L, Gamma = Gamma,
                         model = with_tox_link(mk, tox), ...),
             dlord_illposed = function(e) list(error = conditionMessage(e)),
             error          = function(e) list(error = conditionMessage(e))))
  names(out) <- models
  out
}

#' GET sensitivity functions for all models in one 2x2 grid (paper Figure 2)
#'
#' @param designs Optional precomputed solve_dlord_all() result, to avoid
#'                re-solving when the caller already has it.
#' @return ggplot object
plot_sensitivity_grid <- function(theta_true, x_L, x_U, Gamma = 0.2, Delta = 0.2,
                                  models = PAPER_MODEL_KEYS, designs = NULL,
                                  tox = "logit") {
  if (is.null(designs))
    designs <- solve_dlord_all(theta_true, x_L, Gamma, models, tox = tox)

  # Two separate reasons a model loses its panel.
  #
  # `$error` is a design-table problem the caller already diagnosed. The second
  # is a property of theta alone: if the efficacy link's support boundary falls
  # inside [x_L, MTD], phi has a POLE there, and the curve is not a design that
  # merely fails the theorem — it is an undefined quantity. Drawn anyway it
  # peaks at whatever the plotting grid happens to sample near the pole (88,831
  # at 4,001 points, 22,500 at 400) and, on the shared y-axis, squashes the
  # other three panels flat. solve_dlord() refuses such a theta outright, but
  # this function is also called with designs supplied by the caller — the app
  # passes the editable tables — so the test has to be repeated here.
  illposed <- vapply(models, function(mk) {
    d_c <- .link_support_dose(theta_true, with_tox_link(mk, tox))
    !is.na(d_c) && d_c > x_L
  }, logical(1), USE.NAMES = FALSE)
  usable <- vapply(models, function(mk) is.null(designs[[mk]]$error),
                   logical(1), USE.NAMES = FALSE)
  ok <- models[usable & !illposed]

  # Why each undrawable model is undrawable, in its own words. The panel is
  # KEPT and carries this text: a missing panel reads as a plotting failure and
  # leaves the reader counting facets to work out which model went, whereas an
  # empty panel that says why is the answer to the question they were asking.
  reason <- setNames(rep(NA_character_, length(models)), models)
  for (i in seq_along(models)) {
    mk <- models[i]
    if (illposed[i]) {
      reason[mk] <- sprintf(paste(
        "No D-optimal design exists at this theta. The %s link carries no",
        "efficacy information below d = %.3f and its information diverges",
        "there; that dose is inside [%.2f, MTD], so |M| is unbounded above",
        "and phi has a pole rather than a maximum. Lower theta1/theta2 to",
        "push it to or below d_min."),
        with_tox_link(mk, tox)$label, .link_support_dose(theta_true, with_tox_link(mk, tox)), x_L)
    } else if (!usable[i]) {
      reason[mk] <- sprintf(paste(
        "No design for this model: %s"), designs[[mk]]$error)
    }
  }

  empty_curve <- data.frame(model_lab = character(0), d = numeric(0),
                            phi = numeric(0))
  bind <- function(parts) if (length(parts)) do.call(rbind, parts) else empty_curve

  curves <- bind(lapply(ok, function(mk) {
    d  <- designs[[mk]]
    gr <- seq(x_L, min(d$mtd, x_U), length.out = 400)   # the restricted range
    data.frame(model_lab = .model_facet(mk), d = gr,
               phi = sensitivity_function(gr, d, theta_true, with_tox_link(mk, tox)))
  }))
  pts <- bind(lapply(ok, function(mk) {
    d <- designs[[mk]]
    data.frame(model_lab = .model_facet(mk), d = d$x,
               phi = sensitivity_function(d$x, d, theta_true, with_tox_link(mk, tox)))
  }))
  # Support points already named by a reference line below (d_min, d_max, MTD)
  # do not get a second label at the top of the panel — the same rule the
  # single-model plot has always used. Without it the outer two points read
  # "-1.20" and "4.38" directly above labels saying d_min and MTD 4.38.
  pts_lab <- bind(lapply(ok, function(mk) {
    d   <- designs[[mk]]
    phi <- sensitivity_function(d$x, d, theta_true, with_tox_link(mk, tox))
    keep <- !apply(abs(outer(d$x, c(x_L, x_U, d$mtd), "-")) < 1e-3, 1, any)
    data.frame(model_lab = .model_facet(mk), d = d$x, phi = phi)[keep, , drop = FALSE]
  }))
  mtds <- if (length(ok)) do.call(rbind, lapply(ok, function(mk)
    data.frame(model_lab = .model_facet(mk), mtd = designs[[mk]]$mtd)))
  else data.frame(model_lab = character(0), mtd = numeric(0))

  # MED/OBD/MTD, per panel. These were missing from the grid entirely — the
  # single-model tab has named them since the start, and losing them on the
  # compare tab meant the one view that invites reading the four designs
  # against each other was the one that did not say where the targets fell.
  # They are per MODEL, not shared: each link puts its own MED/OBD/MTD at a
  # different dose, which is half the point of the comparison.
  comp_colors <- c(MED = "#2c7fb8", OBD = "#27ae60", MTD = "#c0392b")
  targets <- if (length(ok)) do.call(rbind, lapply(ok, function(mk) {
    tt <- get_target_doses(theta_true, Gamma = Gamma, Delta = Delta, model = with_tox_link(mk, tox))
    data.frame(model_lab = .model_facet(mk),
               label = c("MED", "OBD", "MTD"),
               d     = as.numeric(tt[c("MinED", "OBD", "MTD")]),
               color = unname(comp_colors[c("MED", "OBD", "MTD")]),
               stringsAsFactors = FALSE)
  }))
  else data.frame(model_lab = character(0), label = character(0),
                  d = numeric(0), color = character(0),
                  stringsAsFactors = FALSE)
  # A target can be undefined at this theta (no dose reaches Delta, say). Drop
  # it rather than draw a label reading "MED NA" over a line at x = NA.
  targets <- targets[is.finite(targets$d), , drop = FALSE]

  # d_min/d_max only on panels that drew a curve: an empty panel is already
  # full of explanatory text and does not need two more labels across it.
  # Same inward offset as the single-model plot, so the two forms match.
  label_inset <- 0.008 * (x_U - x_L)
  bounds <- if (length(ok))
    data.frame(model_lab = rep(vapply(ok, .model_facet, character(1)), each = 2),
               d = rep(c(x_L + label_inset, x_U - label_inset),
                       times = length(ok)),
               # Not "d_min": drawn with parse = TRUE below, so the subscript is
               # typeset rather than spelled out, and bold() has to be part of
               # the expression because plotmath ignores the gpar fontface.
               label = rep(c("bold(d[min])", "bold(d[max])"),
                           times = length(ok)),
               # Turned inward: x_U is the panel's right edge, and a centred
               # "d_max" is half cut off by it.
               hj = rep(c(0, 1), times = length(ok)),
               stringsAsFactors = FALSE)
  else data.frame(model_lab = character(0), d = numeric(0),
                  label = character(0), hj = numeric(0),
                  stringsAsFactors = FALSE)

  # Shared y-range across facets, tracking the true maximum so a design that
  # fails the theorem is visible rather than clipped (same rule as the
  # single-model plot). With nothing drawable the range is arbitrary — it only
  # has to give the explanatory text somewhere to sit.
  if (nrow(curves) == 0) {
    phi_hi <- 0; y_lo <- -1.2; y_hi <- 0.3
  } else {
    phi_hi <- max(curves$phi, na.rm = TRUE)
    y_lo   <- min(-1.2, 1.15 * min(curves$phi, na.rm = TRUE))
    y_hi   <- max(0.3, 0.15 * abs(y_lo), 1.1 * phi_hi)
  }
  y_lab <- y_lo * 0.85    # label row for MED/OBD/MTD/d_min/d_max, below y = 0

  bad <- models[!is.na(reason)]
  # Wrapped here rather than left to the device: geom_text draws a string
  # literally, so an unwrapped sentence runs off both sides of the panel.
  notes <- if (length(bad))
    data.frame(model_lab = vapply(bad, .model_facet, character(1)),
               d     = (x_L + x_U) / 2,
               phi   = (y_lo + y_hi) / 2,
               label = vapply(reason[bad], function(s)
                 paste(strwrap(s, width = 44), collapse = "\n"), character(1)),
               stringsAsFactors = FALSE)
  else NULL

  ggplot(curves, aes(x = d, y = phi)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_vline(xintercept = c(x_L, x_U), linewidth = 0.5) +
    geom_vline(data = mtds, aes(xintercept = mtd), colour = "#c0392b",
               linetype = "dashed", linewidth = 0.5) +
    # MTD is excluded here, not forgotten: the dashed red line just above IS
    # the MTD, and a dotted line at the same dose only muddies it. MTD still
    # gets its label in the row below.
    geom_vline(data = targets[targets$label != "MTD", , drop = FALSE],
               aes(xintercept = d, colour = color),
               linetype = "dotted", linewidth = 0.5, show.legend = FALSE) +
    geom_line(aes(colour = "black"), linewidth = 0.9) +
    geom_point(data = pts, aes(shape = 17), size = 3) +
    geom_label(data = pts_lab, aes(label = sprintf("%.2f", d)),
               vjust = -1.0, size = 2.6, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    geom_label(data = targets,
               aes(x = d, y = y_lab, label = sprintf("%s\n%.2f", label, d),
                   colour = color),
               size = 2.6, vjust = 1, lineheight = 0.85, fontface = "bold",
               fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD,
               inherit.aes = FALSE, show.legend = FALSE) +
    # Top of the panel, away from the target row — see the single-model plot.
    geom_label(data = bounds,
               aes(x = d, y = y_hi * 0.92, label = label, hjust = hj),
               size = 2.6, vjust = 1, parse = TRUE,
               fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD,
               inherit.aes = FALSE) +
    # geom_label, not geom_text: the note sits mid-panel, where the dashed
    # zero line and the gridlines run straight through it. The white box is
    # borderless (linewidth = 0) so it reads as text, not as a callout.
    {if (!is.null(notes))
      geom_label(data = notes, aes(label = label), size = 2.7,
                 lineheight = 1.15, colour = "#b9770e", fontface = "italic",
                 fill = "white", linewidth = 0, label.padding = unit(0.4, "lines"))} +
    facet_wrap(~ model_lab, ncol = 2, drop = FALSE) +
    # The same two-guide key strip as the single-model tab; see the comment
    # there for why the line and the triangle cannot share one guide.
    scale_colour_identity(
      guide  = guide_legend(order = 1),
      name   = NULL,
      breaks = "black",
      labels = "sensitivity curve    ") +
    scale_shape_identity(
      guide  = guide_legend(
        order = 2,
        theme = theme(legend.key.width = unit(1, "lines"))),
      name   = NULL,
      breaks = 17,
      labels = "design points") +
    coord_cartesian(ylim = c(y_lo, y_hi)) +
    labs(
      # The per-model reason is printed INSIDE its own panel, so the caption
      # only names which models are affected — enough to see at a glance that
      # something is missing without repeating the explanation twice.
      caption = paste(c(
        if (length(bad)) sprintf("%s: no curve — see %s panel.",
                                 paste(bad, collapse = ", "),
                                 if (length(bad) == 1) "that" else "each"),
        if (phi_hi > 1e-4) sprintf("WARNING: max phi = %.3g > 0 — a design shown here is NOT D-optimal.", phi_hi)
      ), collapse = "\n"),
      x = "log(Dose)", y = "sensitivity function value"
    ) +
    theme_bw() +
    .strip_theme() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"),
          strip.text   = element_text(face = "bold"),
          legend.position    = "top",
          legend.box         = "horizontal",
          legend.direction   = "horizontal",
          legend.title       = element_blank(),
          legend.text        = element_text(size = rel(0.9)),
          legend.key.width   = unit(1.4, "lines"),
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"),
          legend.box.margin  = margin(0, 0, 2, 0))
}

#' Pr(acceptable estimate) as grouped bars, faceted by model (paper Figure 3)
#'
#' @param exist_all data.frame from compute_existence() per model, row-bound
#'                  with a `model` column added
#' @param stability_lim Accepted for call-site compatibility; the acceptance
#'   rule is no longer printed on the figure itself.
plot_existence_grid <- function(exist_all,
                                stability_lim = DEFAULT_STABILITY_LIM) {
  exist_all$model_lab <- .facet_labs(exist_all$model)
  .existence_bars(exist_all) +
    facet_wrap(~ model_lab, nrow = 1) +
    .strip_theme() +
    theme(axis.text.x = element_text(size = 7))
}

#' Caption naming cells dropped for having no computable value
#'
#' A (model, method, n) cell with zero usable replicates yields NA, and ggplot
#' would merely warn about removing it — but app.R runs under options(warn = 2),
#' so that warning is a fatal error and the tab would fail to render. Drop such
#' rows deliberately and SAY SO, rather than either crashing or hiding them.
.dropped_caption <- function(dropped) {
  if (nrow(dropped) == 0) return(NULL)
  # Build the label from whichever identifying columns the caller's frame
  # actually carries: model in comparison mode, design in the Section 3.3
  # plots, method and n always. Naming only the present ones keeps the caption
  # readable instead of padding it with NAs.
  cols <- intersect(c("model", "design", "method"), names(dropped))
  parts <- c(lapply(cols, function(cl) as.character(dropped[[cl]])),
             list(paste0("n=", dropped$n)))
  lab <- do.call(paste, c(parts, list(sep = "/")))
  paste0("Not shown (no usable replicates, so no estimate exists): ",
         paste(lab, collapse = ", "))
}

#' RMSE1 / RMSE2 of theta-hat, model x measure grid (paper Figure 4)
plot_rmse_theta_grid <- function(rmse_all) {
  long <- rmse_all |>
    mutate(model_lab = .facet_labs(model)) |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure = .measure_levels(measure),
           method  = factor(method, levels = METHOD_LEVELS))
  bad  <- long |> filter(!is.finite(value)) |> distinct(model, method, n)
  long <- long |> filter(is.finite(value))
  ggplot(long, aes(x = n, y = value, colour = method, shape = method,
                   group = method)) +
    .method_curves(long$n) +
    facet_grid(measure ~ model_lab, scales = "free_y",
               labeller = labeller(measure = label_parsed)) +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = expression(RMSE(theta))) +
    .strip_theme() +
    theme(aspect.ratio = .RMSE_PANEL_ASPECT)
}

#' RMSE of the plug-in target doses, target x model grid (paper Figure 5)
plot_rmse_targets_grid <- function(oc_all) {
  df <- oc_all |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(model_lab = .facet_labs(model),
           parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")))
  bad <- df |> filter(!is.finite(RMSE)) |> distinct(model, method, n)
  df  <- df |> filter(is.finite(RMSE))
  df$method <- factor(df$method, levels = METHOD_LEVELS)
  ggplot(df, aes(x = n, y = RMSE, colour = method, shape = method,
                 group = method)) +
    .method_curves(df$n) +
    facet_grid(parameter ~ model_lab, scales = "free_y") +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = "RMSE (log-dose)") +
    .strip_theme() +
    theme(aspect.ratio = .TARGET_PANEL_ASPECT)
}


# =============================================================================
# SECTION 5c — Design comparison: D-LORD vs Uniform (paper Section 3.3, Fig 6-8)
# =============================================================================
# Same three quantities as Figures 3-5, re-grouped: there the contrast is
# MLE vs FMLE on one design, here it is Optimal vs Uniform (see
# uniform_design()). Every input frame carries a `design` column on top of the
# usual model / method / n.
#
# The paper runs this comparison with FMLE only, so its panels are a single
# method. These functions do not assume that — `method` gets its own facet row
# (Fig 6) or linetype (Fig 7-8), which collapses to the paper's layout when
# only FMLE is present and still works when both methods are ticked.
# Faceting by model likewise collapses to one column in single-model mode, so
# the same figure identity holds whether one link or all four are run.

# Optimal first so it takes the first colour and reads as the reference arm.
DESIGN_LEVELS <- c("Optimal", "Uniform")
# Pinned for the same reason as METHOD_COLORS: these ARE ggplot's defaults for
# a two-level scale in this order, so naming them changes nothing on screen but
# stops the pair swapping if the levels are ever reordered.
DESIGN_COLORS <- c(Optimal = "#F8766D", Uniform = "#00BFC4")
# Redundant with colour, so the two arms survive greyscale printing — the same
# reason METHOD_SHAPES exists. Reference arm keeps the filled circle.
DESIGN_SHAPES <- c(Optimal = 16, Uniform = 17)

.design_factor <- function(x) factor(x, levels = DESIGN_LEVELS)

#' Pr(acceptable estimate), Optimal vs Uniform design (paper Figure 6)
#'
#' ONE METHOD PER FIGURE. The method used to be a facet row, which made a
#' single figure carrying two things a reader compares separately: the design
#' contrast within a method, and the methods against each other. Splitting it
#' gives two figures of exactly Figure 3's shape — same bars, same panels, same
#' proportions — with the method named outside the image, in the page around
#' it, so it is not baked into what gets exported.
#'
#' @param exist_all data.frame from compute_existence() per (model, design),
#'                  row-bound with `model` and `design` columns added
#' @param stability_lim Accepted for call-site compatibility; the acceptance
#'   rule is no longer printed on the figure itself.
#' @param method Draw this method only. NULL keeps every method in the frame,
#'   which is only sensible when the run has just one.
plot_existence_designs <- function(exist_all,
                                   stability_lim = DEFAULT_STABILITY_LIM,
                                   method = NULL) {
  if (!is.null(method)) exist_all <- exist_all[exist_all$method == method, ,
                                               drop = FALSE]
  exist_all$model_lab <- .facet_labs(exist_all$model)
  .existence_bars(exist_all, by = "design") +
    facet_wrap(~ model_lab, nrow = 1) +
    .strip_theme() +
    theme(axis.text.x = element_text(size = 7))
}

#' RMSE1 / RMSE2 of theta-hat, Optimal vs Uniform design (paper Figure 7)
#'
#' @param rmse_all data.frame from compute_rmse_theta() per (model, design),
#'                 row-bound with `model` and `design` columns added
#' ONE METHOD PER FIGURE, exactly as Figure 6 — the method was a linetype here,
#' which put two contrasts (design and method) on one set of axes. Otherwise
#' this is Figure 4 with the designs in place of the methods: same 2:1 panels,
#' same parsed RMSE1/RMSE2 strips, same merged line-and-marker legend.
#'
#' @param method Draw this method only. NULL keeps every method in the frame,
#'   which is only sensible when the run has just one.
plot_rmse_theta_designs <- function(rmse_all, method = NULL) {
  if (!is.null(method)) rmse_all <- rmse_all[rmse_all$method == method, ,
                                             drop = FALSE]
  long <- rmse_all |>
    mutate(model_lab = .facet_labs(model),
           design    = .design_factor(design)) |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure = .measure_levels(measure))
  bad  <- long |> filter(!is.finite(value)) |> distinct(model, design, method, n)
  long <- long |> filter(is.finite(value))
  one  <- length(unique(long$model_lab)) <= 1
  ggplot(long, aes(x = n, y = value, colour = design, shape = design,
                   group = design)) +
    .method_curves(long$n, by = "design") +
    .measure_facets(one) +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = expression(RMSE(theta))) +
    (if (one) NULL else .strip_theme()) +
    theme(aspect.ratio = .RMSE_PANEL_ASPECT)
}

#' RMSE of the plug-in target doses, Optimal vs Uniform design (paper Figure 8)
#'
#' @param oc_all data.frame from compute_oc() per (model, design), row-bound
#'               with `model` and `design` columns added
#' One method per figure, as Figures 6 and 7. Otherwise this is Figure 5 with
#' the designs in place of the methods: square panels, MED/OBD/MTD, the same
#' merged line-and-marker legend.
#'
#' @param method Draw this method only. NULL keeps every method in the frame,
#'   which is only sensible when the run has just one.
plot_rmse_targets_designs <- function(oc_all, method = NULL) {
  if (!is.null(method)) oc_all <- oc_all[oc_all$method == method, , drop = FALSE]
  df <- oc_all |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(model_lab = .facet_labs(model),
           design    = .design_factor(design),
           parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")))
  bad <- df |> filter(!is.finite(RMSE)) |> distinct(model, design, method, n)
  df  <- df |> filter(is.finite(RMSE))
  one <- length(unique(df$model_lab)) <= 1
  ggplot(df, aes(x = n, y = RMSE, colour = design, shape = design,
                 group = design)) +
    .method_curves(df$n, by = "design") +
    .target_facets(one) +
    labs(caption = .dropped_caption(bad),
         x = "Sample size", y = "RMSE (log-dose)") +
    (if (one) NULL else .strip_theme()) +
    theme(aspect.ratio = .TARGET_PANEL_ASPECT)
}


#' Plot the three trinomial response curves pi1, pi2, pi3 vs log-dose,
#' faceted by sample size n, with pointwise quantile bands derived from
#' the simulation's estimated theta-hat distribution.
#'
#' pi1(d) = (1 - G(z1)) * (1 - F(z2))   -- neutrality
#' pi2(d) = G(z1) * (1 - F(z2))         -- success (efficacy without toxicity)
#' pi3(d) = F(z2)                       -- toxicity
#'
#' @param results     data.frame from run_simulation() (single method)
#' @param theta_true  True parameter vector length-4
#' @param Gamma       Toxicity threshold (default 0.2)
#' @param Delta       Neutrality threshold (default 0.2)
#' @param dose_grid   Numeric vector of log-doses to evaluate. If NULL,
#'                    a sensible range is derived from the design + targets.
#' @param x_k         Optional dose levels used in design, used only to
#'                    pad the default dose_grid range.
#' @param band_lo     Lower band quantile (default 0.05)
#' @param band_hi     Upper band quantile (default 0.95)
#' @return ggplot object
plot_pi_curves <- function(results, theta_true,
                           Gamma     = 0.2,
                           Delta     = 0.2,
                           dose_grid = NULL,
                           x_k       = NULL,
                           band_lo   = 0.05,
                           band_hi   = 0.95,
                           model     = "M1",
                           truth     = NULL) {
  # truth: a "cr_truth" when the data did not come from `model` at theta_true;
  #   the reference curves and target lines then come from it. The bands are
  #   always the fitted model's.

  method_label <- unique(results$method)
  m            <- resolve_model(model)

  # --- Dose grid -----------------------------------------------------------
  true_targets <- if (is.null(truth)) {
    get_target_doses(theta_true, Gamma = Gamma, Delta = Delta, model = model)
  } else targets_from_truth(truth, Gamma = Gamma, Delta = Delta)
  if (is.null(dose_grid)) {
    anchors <- c(x_k, as.numeric(true_targets))
    anchors <- anchors[is.finite(anchors)]
    rng     <- range(anchors, na.rm = TRUE)
    pad     <- 0.25 * diff(rng)
    dose_grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 200)
  }
  
  # --- Helper: pi probabilities from a theta vector on the dose grid -------
  pi_from_theta <- function(theta, d) {
    z1 <- theta[1] + theta[2] * d
    z2 <- theta[3] + theta[4] * d
    G  <- m$G(z1)          # efficacy link (model-specific)
    Fz <- F_tox(z2)        # toxicity link (logistic)
    data.frame(
      d   = d,
      pi1 = (1 - G) * (1 - Fz),
      pi2 = G * (1 - Fz),
      pi3 = Fz
    )
  }
  
  # --- True curves (same for every n, replicated for faceting) -------------
  comp_colors <- c(pi1 = "#2c7fb8",   # blue   - neutrality
                   pi2 = "#27ae60",   # green  - success
                   pi3 = "#c0392b")   # red    - toxicity
  
  reference <- if (is.null(truth)) pi_from_theta(theta_true, dose_grid) else
    data.frame(d = dose_grid, truth$probs(dose_grid))
  true_long <- reference |>
    tidyr::pivot_longer(c(pi1, pi2, pi3), names_to = "component",
                        values_to = "pi_true") |>
    dplyr::mutate(color = unname(comp_colors[component]))
  
  n_levels <- sort(unique(results$n))
  true_by_n <- do.call(rbind, lapply(n_levels, function(nv)
    cbind(true_long, n = nv)))
  
  # --- Pointwise quantile bands from estimated thetas ----------------------
  valid <- dplyr::filter(results, exists == 1) |>
    dplyr::select(n, theta1, theta2, theta3, theta4)
  
  bands_by_n <- do.call(rbind, lapply(n_levels, function(nv) {
    sub <- dplyr::filter(valid, n == nv)
    if (nrow(sub) < 2) return(NULL)
    
    # For each replicate, evaluate pi_j across dose_grid -> matrices
    pi1_mat <- matrix(NA_real_, nrow = nrow(sub), ncol = length(dose_grid))
    pi2_mat <- pi1_mat
    pi3_mat <- pi1_mat
    for (i in seq_len(nrow(sub))) {
      th <- as.numeric(sub[i, c("theta1", "theta2", "theta3", "theta4")])
      pp <- pi_from_theta(th, dose_grid)
      pi1_mat[i, ] <- pp$pi1
      pi2_mat[i, ] <- pp$pi2
      pi3_mat[i, ] <- pp$pi3
    }
    
    qfun <- function(M) {
      apply(M, 2, quantile, probs = c(band_lo, band_hi), na.rm = TRUE)
    }
    q1 <- qfun(pi1_mat); q2 <- qfun(pi2_mat); q3 <- qfun(pi3_mat)
    
    rbind(
      data.frame(n = nv, component = "pi1", d = dose_grid,
                 lo = q1[1, ], hi = q1[2, ], color = unname(comp_colors["pi1"])),
      data.frame(n = nv, component = "pi2", d = dose_grid,
                 lo = q2[1, ], hi = q2[2, ], color = unname(comp_colors["pi2"])),
      data.frame(n = nv, component = "pi3", d = dose_grid,
                 lo = q3[1, ], hi = q3[2, ], color = unname(comp_colors["pi3"]))
    )
  }))
  
  # --- Target markers (Image-5 style colors) -------------------------------
  target_df <- data.frame(
    label = c("MinED", "OBD", "MTD"),
    d     = as.numeric(true_targets[c("MinED", "OBD", "MTD")]),
    color = c("#2c7fb8", "#27ae60", "#c0392b"),
    stringsAsFactors = FALSE
  )
  
  p <- ggplot() +
    { if (!is.null(bands_by_n))
      geom_ribbon(data = bands_by_n,
                  aes(x = d, ymin = lo, ymax = hi,
                      fill = color, group = component),
                  alpha = 0.18, color = NA)
    } +
    geom_line(data = true_by_n,
              aes(x = d, y = pi_true, color = color, group = component),
              linewidth = 0.9) +
    geom_vline(xintercept = target_df$d[1],
               color = target_df$color[1],
               linetype = "dotted", linewidth = 0.6) +
    geom_vline(xintercept = target_df$d[2],
               color = target_df$color[2],
               linetype = "dotted", linewidth = 0.6) +
    geom_vline(xintercept = target_df$d[3],
               color = target_df$color[3],
               linetype = "dotted", linewidth = 0.6) +
    geom_label(data = target_df[1, , drop = FALSE],
               aes(x = d, y = -0.04,
                   label = sprintf("%s\n%.2f", label, d)),
               color = target_df$color[1],
               size = 3, vjust = 1, lineheight = 0.85, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    geom_label(data = target_df[2, , drop = FALSE],
               aes(x = d, y = -0.04,
                   label = sprintf("%s\n%.2f", label, d)),
               color = target_df$color[2],
               size = 3, vjust = 1, lineheight = 0.85, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    geom_label(data = target_df[3, , drop = FALSE],
               aes(x = d, y = -0.04,
                   label = sprintf("%s\n%.2f", label, d)),
               color = target_df$color[3],
               size = 3, vjust = 1, lineheight = 0.85, fill = LABEL_BG, linewidth = 0, label.padding = LABEL_PAD) +
    geom_hline(yintercept = Gamma, color = "#c0392b",
               linetype = "dotted", alpha = 0.5) +
    geom_hline(yintercept = Delta, color = "#2c7fb8",
               linetype = "dotted", alpha = 0.5) +
    facet_wrap(~ n, labeller = labeller(n = function(x) paste0("n = ", x))) +
    scale_color_identity() +
    scale_fill_identity() +
    scale_y_continuous(limits = c(-0.12, 1.02),
                       breaks = seq(0, 1, 0.2)) +
    coord_cartesian(clip = "off") +
    labs(
      title    = paste0(method_label, sprintf(" (%s)", m$label),
                        " \u2014 Trinomial Response Curves vs Log-Dose"),
      # Baseline digits, not the Unicode subscripts U+2081-2083: Arial has no
      # glyph for those and cairo draws a tofu box in the PDF export (see the
      # long note on curve_labs in plot_pi_theoretical). The legend there uses
      # plotmath instead, which is not available here \u2014 a subtitle is a plain
      # string and this one spans two lines, which plotmath cannot express.
      subtitle = sprintf(
        "Curves: blue = \u03c01 (neutrality), green = \u03c02 (success), red = \u03c03 (toxicity)\nBands: %d\u2013%d%% pointwise across estimated \u03b8  |  Refs: \u0393=%.2f, \u0394=%.2f",
        round(100 * band_lo), round(100 * band_hi), Gamma, Delta),
      x = "Log-Dose",
      y = expression(pi[j](d))
    ) +
    theme_bw() +
    theme(plot.margin = margin(8, 12, 16, 8),
          plot.subtitle = element_text(size = 9))
  
  p
}


# =============================================================================
# SECTION 6 — Execution
# =============================================================================
if (FALSE){
  # Shared design parameters
  theta_true <- c(0.855, 0.566, -5.768, 1.0)
  x_design   <- c(-1.20, 2.02, 4.38)
  rho        <- c(0.28,  0.36,  0.36)
  n_vals     <- c(30, 45, 60, 90)

  # Efficacy model: "M1" logistic, "M2" probit, "M3" exponential,
  # "M4" negative extreme value. Toxicity link is always logistic.
  cr_model   <- "M1"

  true_targets <- get_target_doses(theta_true, model = cr_model)

  # --- Pre-generate the Monte Carlo datasets once, under a fixed seed -------
  # MLE and FMLE below both consume this SAME sim_data, so their comparison
  # is paired (see pregenerate_datasets() docs) and reproducible regardless
  # of the number of parallel workers.
  seed     <- 42
  sim_data <- pregenerate_datasets(N_sim = 1000, n_sizes = n_vals,
                                   x_k = x_design, rho_k = rho,
                                   theta_true = theta_true,
                                   model = cr_model, seed = seed)

  # --- Run both estimators on the shared, pre-generated data ---
  # Set stability_lim = 30 for MLE (matching original), Inf for FMLE (commented
  # out in original). Adjust as needed.

  results_mle  <- run_simulation("MLE",  sim_data = sim_data,
                                 x_k = x_design, theta_start = theta_true,
                                 stability_lim = 30, model = cr_model)

  results_fmle <- run_simulation("FMLE", sim_data = sim_data,
                                 x_k = x_design, theta_start = theta_true,
                                 stability_lim = Inf, model = cr_model)

  # Optionally combine for joint analysis
  results_combined <- bind_rows(results_mle, results_fmle)

  # --- OC Summaries ---
  oc_mle  <- compute_oc(results_mle,  theta_true, model = cr_model)
  oc_fmle <- compute_oc(results_fmle, theta_true, model = cr_model)
  oc_all  <- bind_rows(oc_mle, oc_fmle)

  cat("\n===== MLE Operating Characteristics =====\n")
  print(as.data.frame(oc_mle),  digits = 4)

  cat("\n===== FMLE Operating Characteristics =====\n")
  print(as.data.frame(oc_fmle), digits = 4)

  # --- Plots ---
  print(plot_theta(results_mle,  oc_mle,  theta_true))
  print(plot_theta(results_fmle, oc_fmle, theta_true))

  print(plot_targets(results_mle,  oc_mle,  true_targets))
  print(plot_targets(results_fmle, oc_fmle, true_targets))

  print(plot_pi_curves(results_fmle, theta_true, x_k = x_design, model = cr_model))
}