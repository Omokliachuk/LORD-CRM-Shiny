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
  library(detectseparation)   # only used by MLE path
})


# =============================================================================
# CONFIG — Definition of a "converged" replicate (paper Figure 3)
# =============================================================================
# ORIGINAL_PROB_ESTIMATE toggles which rule sets the `exists` flag that
# run_simulation() writes, and hence what Pr(...) in Figure 3 actually measures.
# Every downstream summary (compute_oc, compute_rmse_theta, the histograms)
# filters on `exists == 1`, so this switch moves Figures 3, 4 and 5 together —
# which is what the paper does too ("Based on the subset of 'converged'
# simulations ...", Section 3.2).
#
#   TRUE  — reproduce the original per-paper constraints, verbatim from the
#           author scripts in Prev/ that produced the published figures.
#           The rule is ASYMMETRIC across methods, which is precisely why the
#           paper reports Pr(MLE) as low as 2% while Pr(FMLE) stays 85-100%:
#
#             MLE  (Prev/MLE-v1.1.R:76,82)
#               separation check, then theta2 > 0 & theta4 > 0,
#               then reject if any target is NA or |target| > 30.
#             FMLE (Prev/FMLE-v1.1.R:90,98-100)
#               theta2 > 0 & theta4 > 0 and nothing else. The stability check
#               is commented out in the original, and no NA-target test was
#               ever applied — an FMLE replicate with a non-invertible target
#               dose still counts as converged (its NA is dropped later by the
#               na.rm/complete.cases guards in the OC and RMSE code).
#
#           What is FIXED in this mode is the ASYMMETRY, not the threshold.
#           ORIGINAL_STABILITY_LIM below declares which methods are capped at
#           all — MLE yes, FMLE no — and seeds the app's input with the paper's
#           30; the number itself still arrives as run_simulation()'s
#           `stability_lim`, so the cap can be explored without giving FMLE a
#           screening the original never applied to it.
#
#   FALSE — the app's own stricter, method-symmetric rule: converged AND
#           monotone AND no NA target AND every |target| <= stability_lim, with
#           the limit set from the UI. Useful for exploration, but it reads
#           lower than the paper for FMLE.
#
# Only the acceptance rule changes; data generation, the estimators, and the
# RNG stream are untouched, so the two modes are directly comparable on the
# same replicates.
ORIGINAL_PROB_ESTIMATE <- TRUE

# Which methods are screened on their target doses when ORIGINAL_PROB_ESTIMATE
# is TRUE, and the default cap for the one that is. Inf means "no NA-target test
# and no cap", matching the commented-out block in the original FMLE script.
#
# Only the FINITENESS of each entry is structural — that is the paper's
# asymmetry and passes_filter() reads it as a yes/no. The MLE number is a
# default: it seeds the app's "Stability limit" input, and the value actually
# applied is whatever run_simulation() is passed. Leave it at the paper's 30 to
# reproduce Figure 3.
ORIGINAL_STABILITY_LIM <- c(MLE = 30, FMLE = Inf)

# =============================================================================
# CONFIG — What Figure 3 counts
# =============================================================================
# Every replicate now carries TWO flags, because "an estimate exists" and "this
# replicate contributed to that number" are different questions and were
# previously answered by one column:
#
#   exists_any  LOOSE. The estimator returned a finite parameter vector and it
#               is biologically admissible (theta2 > 0, theta4 > 0). Says
#               nothing about the plug-in target doses.
#   exists      STRICT. exists_any AND whatever passes_filter() adds on top —
#               under ORIGINAL_PROB_ESTIMATE that is, for MLE, non-missing
#               targets with every |target| <= 30. This is the subset every
#               Mean / SD / Rel_Bias / RMSE is computed over, and it is what
#               N_Ascertained counts.
#
# EXISTENCE_LOOSE chooses which one Figure 3 plots.
#
#   FALSE  Pr(exists) — the published Figure 3, and the DEFAULT. The paper has
#          ONE acceptance rule: the author's scripts write a single `exists`
#          flag, plot mean(exists) as Figure 3, and then filter(exists == 1)
#          before every summary statistic. Section 3.2 ties the two together
#          explicitly ("Based on the subset of 'converged' simulations ...").
#          So the figure and the estimation subset must be the same set, which
#          is what this setting gives.
#   TRUE   Pr(exists_any) — Figure 3 answers "did an estimate exist" and the
#          target-dose screening shows up separately as N_Ascertained falling
#          below N_Exists. A defensible reading of the paper's PROSE, which
#          attributes non-convergence to separability alone, but a departure
#          from the code that produced the figure.
#
# Note what does NOT change with this flag: N_Ascertained is per estimand and
# always drops replicates whose plug-in value is NA, so it can fall below
# N_Exists under either setting. That two-level structure is in the original
# too (FMLE-v1.1.R:136 counts sum(!is.na(estimate)) inside filter(exists == 1)),
# and it is where the published FMLE MED/OBD rows lose replicates whose
# root-finding failed. Under FALSE the MLE rows cannot lose any, because the
# acceptance rule already rejected NA and out-of-range targets.
#
# How much this moves Figure 3, measured at the paper's theta on the paper's own
# 5,000 replicates per cell (loose - strict, as a proportion; _existence_rules.R
# scores both rules on identical replicates):
#
#          n = 30   n = 45   n = 60   n = 90
#   M1     +0.001   +0.008   +0.004   +0.001    FMLE: 0.000 in all sixteen
#   M2     +0.012   +0.010   +0.007   +0.001    cells, all four models — its
#   M3     +0.018   +0.010   +0.005   +0.001    rule already WAS the loose one.
#   M4      0.000    0.000    0.000    0.000
#
# So: FMLE is untouched and MLE moves by at most 1.8 percentage points, largest
# for M3 at n = 30. The bulk of the low published Pr(MLE) is the separation
# test, which lives inside est$valid and is part of BOTH rules — the |target|
# <= 30 cap only bites where the middle dose sits far from the OBD and n is
# small. Every checkpoint the paper states in prose (max Pr(MLE) 63% at
# M1/n = 90; M4 MLE 2% -> 15%; Pr(FMLE) 85-100%) reproduces under either value.
#
# A THIRD rule exists in the author's earliest script (Prev/LORDs-paper3-
# MLE_FMLE.R:66): separation only, without the sign test. It is ruled out by the
# paper, which reports Pr(FMLE) in 85-100%; drop the sign test and Pr(FMLE) is
# exactly 1.000 in all sixteen cells, because the penalty always returns a
# finite maximiser.
#
EXISTENCE_LOOSE <- FALSE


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
    z_lower  = -Inf
  ),
  M2 = list(
    label    = "Probit",
    G        = function(z) pnorm(z),
    g        = function(z) dnorm(z),
    glm_link = "probit",
    z_lower  = -Inf
  ),
  M3 = list(
    label    = "Exponential",
    G        = function(z) ifelse(z > 0, 1 - exp(-z), 0),
    g        = function(z) ifelse(z > 0, exp(-z),     0),
    glm_link = NA_character_,          # not a standard GLM family
    z_lower  = 0
  ),
  M4 = list(
    label    = "Negative extreme value",
    G        = function(z) 1 - exp(-exp(z)),
    g        = function(z) exp(z) * exp(-exp(z)),
    glm_link = "cloglog",
    z_lower  = -Inf
  )
)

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

  # MTD: closed form of logit(Gamma) = t3 + t4*d  (logistic toxicity)
  mtd <- (log(Gamma / (1 - Gamma)) - t3) / t4

  # OBD: root of d/dd pi2(d) = 0.  With logistic toxicity the first-order
  # condition simplifies to  g(z1)*t2 - G(z1)*F(z2)*t4 = 0.
  # For links with bounded support (M3) restrict the lower search bound to the
  # valid domain (z1 > z_lower) to avoid the flat g==0 region.
  lo <- -15
  if (is.finite(m$z_lower) && t2 > 0) lo <- max(lo, (m$z_lower - t1) / t2 + 1e-6)
  obd <- tryCatch(
    uniroot(function(d) {
      z1 <- t1 + t2 * d; z2 <- t3 + t4 * d
      g(z1) * t2 - G(z1) * F_tox(z2) * t4
    }, interval = c(lo, 20))$root,
    error = function(e) NA_real_
  )

  # MinED: pi1(d) = (1 - G(z1)) * (1 - F(z2)) = Delta
  mined <- tryCatch(
    uniroot(function(d) {
      z1 <- t1 + t2 * d; z2 <- t3 + t4 * d
      (1 - G(z1)) * (1 - F_tox(z2)) - Delta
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
#' @return data.frame with columns x, n1, n2, n3
generate_data <- function(theta_true, x_k, n_k, model = "M1") {
  m  <- resolve_model(model)
  z1 <- theta_true[1] + theta_true[2] * x_k
  z2 <- theta_true[3] + theta_true[4] * x_k
  G  <- m$G(z1)                       # efficacy link (model-specific)
  H  <- F_tox(z2)                     # toxicity link (logistic)

  counts <- mapply(
    function(g, h, n) rmultinom(1, n, c((1-g)*(1-h), g*(1-h), h)),
    G, H, n_k
  )
  data.frame(x = x_k, n1 = counts[1,], n2 = counts[2,], n3 = counts[3,])
}

#' Biological + stability filter applied after estimation
#'
#' The monotonicity test (theta2 > 0, theta4 > 0) is common to both modes and
#' both methods; what varies is how target doses are treated. See the
#' ORIGINAL_PROB_ESTIMATE block at the top of this file for the rationale.
#'
#' @param theta_est  Estimated parameter vector
#' @param targets    Named numeric(3) from get_target_doses()
#' @param stability_limit  Absolute cap on target dose values. Applies to both
#'   methods normally; under ORIGINAL_PROB_ESTIMATE it applies to MLE only,
#'   because FMLE is unscreened there (see ORIGINAL_STABILITY_LIM).
#' @param method     "MLE" or "FMLE". Required in original mode, where the
#'   acceptance rule differs between the two.
#' @return TRUE if estimates are acceptable
passes_filter <- function(theta_est, targets, stability_limit = Inf,
                          method = NULL) {
  if (theta_est[2] <= 0 || theta_est[4] <= 0)            return(FALSE)

  if (isTRUE(ORIGINAL_PROB_ESTIMATE)) {
    # FMLE in the original applied no target-dose test at all: NA targets and
    # arbitrarily large ones both counted as converged. MLE applied both, at a
    # cap of 30. ORIGINAL_STABILITY_LIM decides only WHICH of those two happens
    # here — the threshold is the caller's, so a user who moves the app's
    # stability limit moves the MLE curve and leaves FMLE alone, exactly as the
    # asymmetry requires.
    if (is.null(method) || !method %in% names(ORIGINAL_STABILITY_LIM)) {
      stop("passes_filter(): `method` must be \"MLE\" or \"FMLE\" when ",
           "ORIGINAL_PROB_ESTIMATE is TRUE.")
    }
    if (!is.finite(ORIGINAL_STABILITY_LIM[[method]]))     return(TRUE)
    if (any(is.na(targets)))                             return(FALSE)
    return(!any(abs(targets) > stability_limit))
  }

  if (any(is.na(targets)))                               return(FALSE)
  if (is.finite(stability_limit) &&
      any(abs(targets) > stability_limit))               return(FALSE)
  TRUE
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
calc_firth_penalty <- function(theta, x_k, n_k, model = "M1") {
  m   <- resolve_model(model)
  z1  <- theta[1] + theta[2] * x_k
  z2  <- theta[3] + theta[4] * x_k
  G1  <- pmin(pmax(m$G(z1), 1e-12), 1 - 1e-12)
  g1  <- m$g(z1)
  Fz  <- F_tox(z2)
  w_e <- (1 - Fz) * (g1^2 / (G1 * (1 - G1)))
  w_t <- Fz * (1 - Fz)
  X   <- cbind(1, x_k)
  Me  <- t(X) %*% (n_k * w_e * X)
  Mt  <- t(X) %*% (n_k * w_t * X)
  0.5 * (determinant(Me, logarithm = TRUE)$modulus +
           determinant(Mt, logarithm = TRUE)$modulus)
}

#' Negative penalised log-likelihood (minimised by optim)
neg_penalized_ll <- function(theta, sim_data, x_k, n_k, model = "M1") {
  m       <- resolve_model(model)
  z1      <- theta[1] + theta[2] * sim_data$x
  z2      <- theta[3] + theta[4] * sim_data$x
  eps     <- 1e-12
  G1      <- pmin(pmax(m$G(z1), eps), 1 - eps)   # efficacy link (model-specific)
  Fz      <- pmin(pmax(F_tox(z2), eps), 1 - eps) # toxicity link (logistic)
  log_G   <- log(G1);   log_1_G <- log(1 - G1)
  log_H   <- log(Fz);   log_1_H <- log(1 - Fz)
  ll <- sum(sim_data$n1 * (log_1_G + log_1_H) +
              sim_data$n2 * (log_G   + log_1_H) +
              sim_data$n3 *  log_H)
  -(ll + calc_firth_penalty(theta, x_k, n_k, model))
}

# --- 2b. Single-replicate estimator functions --------------------------------

#' Fit a 2-parameter binary regression under an arbitrary efficacy link by
#' direct likelihood maximisation. Used for the MLE efficacy sub-model when
#' the link is not a standard GLM family (M3 exponential).
fit_eff_optim <- function(y, x, G) {
  nll <- function(b) {
    p <- pmin(pmax(G(b[1] + b[2] * x), 1e-12), 1 - 1e-12)
    -sum(y * log(p) + (1 - y) * log(1 - p))
  }
  start <- tryCatch(unname(coef(glm(y ~ x, family = binomial()))),
                    error = function(e) c(0, 0))
  unname(optim(start, nll, method = "Nelder-Mead")$par)
}

#' MLE estimator for one replicate
#'
#' Fits two independent binary sub-models with a complete-separation pre-check.
#' Toxicity is logistic; efficacy uses the link implied by `model` (a GLM
#' family for M1/M2/M4, direct optim for M3). Separation is link-agnostic —
#' it implies non-existence of the MLE for any monotone link — so the logit
#' `detect_separation` check is a valid existence oracle for all models.
#' Returns list(theta_est, valid); valid = FALSE means the replicate is
#' discarded before biological filtering.
estimate_mle <- function(sim_data, x_k, n_k, model = "M1") {
  m <- resolve_model(model)

  # Expand aggregated counts to individual observations
  y_tox <- rep(c(0L, 1L), c(sum(sim_data$n1 + sim_data$n2), sum(sim_data$n3)))
  x_tox <- c(rep(sim_data$x, sim_data$n1 + sim_data$n2),
             rep(sim_data$x, sim_data$n3))

  y_eff <- rep(c(0L, 1L), c(sum(sim_data$n1), sum(sim_data$n2)))
  x_eff <- c(rep(sim_data$x, sim_data$n1),
             rep(sim_data$x, sim_data$n2))

  # Separation checks (glm with detect_separation method; logit oracle)
  tox_sep    <- glm(y_tox ~ x_tox, family = binomial(), method = "detect_separation")
  tox_exists <- !any(is.infinite(coef(tox_sep)))

  eff_exists <- FALSE
  if (length(unique(y_eff)) > 1) {
    eff_sep    <- glm(y_eff ~ x_eff, family = binomial(), method = "detect_separation")
    eff_exists <- !any(is.infinite(coef(eff_sep)))
  }

  if (!tox_exists || !eff_exists) return(list(theta_est = NULL, valid = FALSE))

  # Toxicity sub-model: always logistic
  est_tox <- unname(coef(glm(y_tox ~ x_tox, family = binomial())))

  # Efficacy sub-model: link-specific
  est_eff <- if (!is.na(m$glm_link)) {
    unname(coef(glm(y_eff ~ x_eff, family = binomial(link = m$glm_link))))
  } else {
    fit_eff_optim(y_eff, x_eff, m$G)          # M3 exponential
  }

  list(theta_est = c(est_eff[1], est_eff[2], est_tox[1], est_tox[2]),
       valid = TRUE)
}

#' FMLE estimator for one replicate
#'
#' Jointly optimises the Firth-penalised log-likelihood over all four
#' parameters using Nelder-Mead, under the efficacy link implied by `model`.
estimate_fmle <- function(sim_data, x_k, n_k, theta_init, model = "M1") {
  fit <- optim(
    par    = theta_init,
    fn     = neg_penalized_ll,
    sim_data = sim_data, x_k = x_k, n_k = n_k, model = model,
    method = "Nelder-Mead",
    control = list(maxit = 2000, reltol = 1e-8)
  )
  list(theta_est = fit$par, valid = TRUE)   # FMLE always returns an estimate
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
#' @param seed        RNG seed (NULL = do not call set.seed(); inherit caller's RNG state)
#' @param progress_callback Optional function(n_done, n_val) called every
#'   `progress_chunk` replicates with the count just generated and the sample
#'   size being generated for. Mirrors run_simulation()'s callback so a caller
#'   can drive one bar across both phases; generation happens here in the
#'   master process, so without it a large N_sim looks like a hang.
#' @param progress_chunk Replicates per callback (default 100). Does not affect
#'   results — only how often progress is reported.
#' @return A list, one element per n_sizes value (named by n as character),
#'         each a list of N_sim data.frames as returned by generate_data();
#'         each element carries an "n_k" attribute (the per-dose sample sizes
#'         used to generate it).
pregenerate_datasets <- function(N_sim, n_sizes, x_k, rho_k, theta_true,
                                 model = "M1", seed = NULL,
                                 progress_callback = NULL,
                                 progress_chunk = 100) {
  if (!is.null(seed)) set.seed(seed)

  out <- vector("list", length(n_sizes))
  names(out) <- as.character(n_sizes)

  for (idx in seq_along(n_sizes)) {
    n_val <- n_sizes[idx]
    # Correct rounding so sum(n_k) == n_val exactly
    n_k <- round(n_val * rho_k)
    n_k[length(n_k)] <- n_val - sum(n_k[-length(n_k)])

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
        generate_data(theta_true, x_k, n_k, model = model)
      })
      if (!is.null(progress_callback)) progress_callback(hi - lo + 1, n_val)
    }
    attr(datasets, "n_k") <- n_k
    out[[idx]] <- datasets
  }
  out
}

#' Default worker count when `n_cores` is left unspecified (the UI's "0 = auto")
#'
#' PHYSICAL cores, not detectCores()'s logical count. On a hyperthreaded box the
#' logical count is double the physical one, and each extra worker costs a full
#' R process spawn plus its share of the per-call broadcast, for throughput that
#' has already plateaued: measured on a 16-logical / 8-physical machine, the
#' default Run takes 20.7 s on 8 workers and 20.9 s on 15. Falls back to the
#' logical count on platforms where detectCores(logical = FALSE) returns NA.
#'
#' Single source of truth for "auto" — run_simulation() and the Simulation tab's
#' help text both defer to this, so the UI can never disagree with the cluster
#' that actually gets spawned.
default_worker_cores <- function() {
  phys <- parallel::detectCores(logical = FALSE)
  if (is.na(phys)) phys <- parallel::detectCores()
  max(1L, as.integer(phys))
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
#' @param theta_true     True parameter vector length-4 (used as the FMLE optimizer start)
#' @param Gamma          Toxicity threshold (default 0.2)
#' @param Delta          Efficacy/neutrality threshold (default 0.2)
#' @param stability_lim  Discard replicates where |target| > this (default Inf)
#' @param n_cores        Worker cores; NULL = default_worker_cores() (physical)
#' @param model          CR efficacy model: "M1".."M4" (default "M1" logistic)
#' @return data.frame with columns:
#'         method, model, n, exists, theta1-4, MinED, OBD, MTD
#' @param progress_callback Optional function(n_done); called after every
#'   `progress_chunk` replicates complete (across all n_sizes), with the
#'   count just finished, so a caller can drive a progress bar smoothly
#'   instead of only once per method. Runs on the master process between
#'   chunks, never on a %dopar% worker.
#' @param progress_chunk    Replicates per chunk for progress_callback
#'   (default 100); does not affect results, only how often the parallel
#'   backend is paused to report progress.
run_simulation <- function(
    method,
    sim_data,
    x_k,
    theta_true,
    Gamma          = 0.2,
    Delta          = 0.2,
    stability_lim  = Inf,
    n_cores        = NULL,
    model          = "M1",
    progress_callback = NULL,
    progress_chunk     = 100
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

  # Functions / objects that workers need (data generation is NOT among them —
  # workers only ever estimate already-generated data). Packed into a compact
  # environment and rebound into this frame so foreach picks up the packed
  # copies: see .pack_for_workers() for why the un-packed originals make the
  # broadcast ~100x bigger under Shiny. The four entry points named in the
  # %dopar% body below are all foreach needs to discover — their dependencies
  # (fit_eff_optim, CR_MODELS, F_tox, ...) ride along inside the packed
  # environment, so no .export argument is required.
  exports <- c(
    "get_target_doses", "passes_filter",
    "estimate_mle", "estimate_fmle", "fit_eff_optim",
    "calc_firth_penalty", "neg_penalized_ll",
    "resolve_model", "CR_MODELS", "F_tox", "f_tox",
    # Not referenced in the %dopar% body, so foreach cannot discover them —
    # but passes_filter() reads them, and its closure is the packed
    # environment, whose parent is globalenv(). Sourced under Shiny these
    # constants live in the app's private environment, not globalenv(), so
    # without packing them the workers would fail to find them.
    "ORIGINAL_PROB_ESTIMATE", "ORIGINAL_STABILITY_LIM"
  )
  list2env(mget(exports, envir = .pack_for_workers(exports, environment())),
           envir = environment())
  pkgs <- if (method == "MLE") c("detectseparation") else character(0)

  n_sizes      <- as.numeric(names(sim_data))
  results_list <- vector("list", length(n_sizes))

  for (idx in seq_along(n_sizes)) {
    n_val    <- n_sizes[idx]
    datasets <- sim_data[[idx]]
    n_k      <- attr(datasets, "n_k")
    message(sprintf("[%s | %s] Processing n = %d (N_sim = %d, pre-generated)",
                    method, m_code, n_val, length(datasets)))

    # Chunked so progress_callback can fire every progress_chunk replicates
    # instead of only once per n_val; the %dopar% cluster stays open and each
    # chunk is still dispatched across all workers, so this costs nothing but
    # a few extra .combine=rbind calls.
    n_d           <- length(datasets)
    chunk_starts  <- seq(1, n_d, by = progress_chunk)
    chunk_results <- vector("list", length(chunk_starts))
    for (ci in seq_along(chunk_starts)) {
      lo <- chunk_starts[ci]; hi <- min(lo + progress_chunk - 1, n_d)
      chunk_results[[ci]] <- foreach(
        d         = datasets[lo:hi],
        .combine  = rbind,
        .packages = pkgs
      ) %dopar% {

        # --- Estimation (method-specific) on already-generated data ---
        est <- if (method == "MLE") {
          estimate_mle(d, x_k, n_k, model = model)
        } else {
          estimate_fmle(d, x_k, n_k, theta_init = theta_true, model = model)
        }

        if (!est$valid)
          return(c(exists_any = 0L, exists = 0L, rep(NA_real_, 7)))

        # --- Shared post-estimation steps ---
        targets <- get_target_doses(est$theta_est, Gamma = Gamma, Delta = Delta,
                                    model = model)

        # LOOSE: an estimate exists and is biologically admissible. The slope
        # test is the same one passes_filter() applies first, repeated here
        # rather than factored out because this is the whole of the loose rule
        # and reading it in one line is worth two duplicated comparisons.
        any_ok <- as.integer(est$theta_est[2] > 0 && est$theta_est[4] > 0)

        # STRICT: additionally survives the target-dose screening. The
        # estimates are still returned when only the strict test fails — the
        # loose count needs the row, and every downstream summary filters on
        # `exists`, so nothing that used to be excluded creeps back in.
        strict <- as.integer(any_ok == 1L &&
                             passes_filter(est$theta_est, targets,
                                           stability_lim, method = method))

        if (any_ok == 0L)
          return(c(exists_any = 0L, exists = 0L, rep(NA_real_, 7)))

        c(exists_any = any_ok, exists = strict, est$theta_est, targets)
      }
      if (!is.null(progress_callback)) progress_callback(hi - lo + 1)
    }
    sim_mat <- do.call(rbind, chunk_results)
    rownames(sim_mat) <- NULL   # match the un-chunked single-rbind convention

    colnames(sim_mat) <- c("exists_any", "exists", paste0("theta", 1:4),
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
  G1 <- pmin(pmax(m$G(z1), 1e-12), 1 - 1e-12)
  g1 <- m$g(z1)
  Fz <- F_tox(z2)
  (1 - Fz) * g1^2 / (G1 * (1 - G1))
}

#' Elemental (per-observation) toxicity information weight at a single dose
#' (toxicity is always logistic, so f(z) = F(z)(1-F(z)))
tox_info_weight <- function(d, theta) {
  Fz <- F_tox(theta[3] + theta[4] * d)
  Fz * (1 - Fz)
}

#' 2x2 efficacy/toxicity FIM blocks for a design {x_k, rho_k}
design_fim_blocks <- function(x_k, rho_k, theta, model = "M1") {
  ME <- matrix(0, 2, 2); MT <- matrix(0, 2, 2)
  for (i in seq_along(x_k)) {
    xv <- c(1, x_k[i])
    ME <- ME + rho_k[i] * eff_info_weight(x_k[i], theta, model) * outer(xv, xv)
    MT <- MT + rho_k[i] * tox_info_weight(x_k[i], theta)        * outer(xv, xv)
  }
  list(ME = ME, MT = MT)
}

#' Vectorised log|M_E| + log|M_T| for a design {x, rho}
#'
#' Same quantity as design_fim_blocks() + determinant(), but building each 2x2
#' block as crossprod(X, w*X) instead of looping over support points — the
#' first-order solver below evaluates this on a fine grid many times over.
dlord_logdet <- function(x, rho, theta, model = "M1") {
  X  <- cbind(1, x)
  ME <- crossprod(X, (rho * eff_info_weight(x, theta, model)) * X)
  MT <- crossprod(X, (rho * tox_info_weight(x, theta))        * X)
  dE <- tryCatch(determinant(ME, logarithm = TRUE)$modulus, error = function(e) NA_real_)
  dT <- tryCatch(determinant(MT, logarithm = TRUE)$modulus, error = function(e) NA_real_)
  if (!is.finite(dE) || !is.finite(dT)) return(NA_real_)
  as.numeric(dE + dT)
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
                        n_grid = 801, max_iter = 1200,
                        w_tol = 1e-4, merge_tol = 5e-2) {
  mtd <- (log(Gamma / (1 - Gamma)) - theta_true[3]) / theta_true[4]
  if (!is.finite(mtd) || mtd <= x_L)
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
    if (d_c >= mtd)
      stop(structure(class = c("dlord_illposed", "error", "condition"), list(
        message = sprintf(paste0(
          "No D-optimal design exists for %s at this theta: the efficacy model ",
          "carries zero information over the whole restricted domain (its ",
          "support starts at d = %.3f, at or above the MTD %.3f), so the ",
          "efficacy information matrix is singular everywhere."),
          m_reg$label, d_c, mtd), call = NULL)))
    if (d_c > x_L)
      stop(structure(class = c("dlord_illposed", "error", "condition"), list(
        message = sprintf(paste0(
          "No D-optimal design exists for %s at this theta. Its efficacy ",
          "information diverges at d = %.3f (where the link's support begins), ",
          "which lies inside the restricted domain [%.2f, %.2f]; |M| is ",
          "unbounded above, so the optimum is not attained. Choose a different ",
          "efficacy model, or a theta/dose range that keeps d = %.3f at or ",
          "below d_min."),
          m_reg$label, d_c, x_L, mtd, d_c), call = NULL)))
  }

  grid <- seq(x_L, mtd, length.out = n_grid)
  we   <- eff_info_weight(grid, theta_true, model)
  wt   <- tox_info_weight(grid, theta_true)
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

  # --- First-order pass: multiplicative weight updates on the fixed grid ----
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
  k <- length(xs)
  if (k >= 2) {
    neg <- function(par) {
      xx <- x_L + (mtd - x_L) / (1 + exp(-par[1:k]))
      e  <- exp(par[(k + 1):(2 * k - 1)])
      rr <- c(e, 1) / (sum(e) + 1)
      v  <- dlord_logdet(xx, rr, theta_true, model)
      if (!is.finite(v)) return(1e6)
      -v
    }
    # Deterministic start: logit of the current support, equal-ish weights.
    u   <- pmin(pmax((xs - x_L) / (mtd - x_L), 1e-6), 1 - 1e-6)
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
      cand_x <- x_L + (mtd - x_L) / (1 + exp(-fit$par[1:k]))
      e      <- exp(fit$par[(k + 1):(2 * k - 1)])
      cand_r <- c(e, 1) / (sum(e) + 1)
      o      <- order(cand_x)
      if (isTRUE(dlord_logdet(cand_x, cand_r, theta_true, model) >
                 dlord_logdet(xs, ws, theta_true, model))) {
        xs <- cand_x[o]; ws <- cand_r[o]
      }
    }
  }

  design  <- list(x = xs, rho = ws)
  max_phi <- max(sensitivity_function(grid, design, theta_true, model))
  list(x = xs, rho = ws,
       logdet  = dlord_logdet(xs, ws, theta_true, model),
       mtd     = mtd,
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
uniform_design <- function(theta_true, x_L, Gamma = 0.2, k = UNIFORM_N_DOSES) {
  mtd <- (log(Gamma / (1 - Gamma)) - theta_true[3]) / theta_true[4]
  # Same failure mode solve_dlord() guards: with no room between x_L and the
  # MTD there is no restricted domain to spread doses over.
  if (!is.finite(mtd) || mtd <= x_L)
    stop("MTD is not finite or does not exceed x_L; no Uniform design exists.")
  if (!is.finite(k) || k < 2)
    stop("A Uniform design needs at least 2 dose levels.")
  k <- as.integer(k)
  list(x = seq(x_L, mtd, length.out = k), rho = rep(1 / k, k), mtd = mtd)
}

#' GET sensitivity function phi(d;xi) = tr[M(xi)^-1 mu(d,theta)] - p for a
#' design xi (list with $x, $rho, as returned by solve_dlord())
sensitivity_function <- function(d_grid, design, theta, model = "M1") {
  fb     <- design_fim_blocks(design$x, design$rho, theta, model)
  ME_inv <- solve(fb$ME); MT_inv <- solve(fb$MT)
  vapply(d_grid, function(d) {
    xv <- c(1, d)
    tE <- eff_info_weight(d, theta, model) * as.numeric(t(xv) %*% ME_inv %*% xv)
    tT <- tox_info_weight(d, theta)        * as.numeric(t(xv) %*% MT_inv %*% xv)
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
#' @return Tidy data.frame with N_Exists, Pr_Exists, N_Ascertained, Rel_Bias,
#'   SD, RMSE
#'
#' Two counts appear side by side and they answer different questions:
#'
#'   N_Exists / Pr_Exists  per (method, n) — the Figure 3 quantity, repeated
#'                         on each of that cell's seven parameter rows. This is
#'                         the denominator of the whole simulation: how many
#'                         replicates yielded an estimate at all.
#'   N_Ascertained         per (method, n, parameter) — how many of those had a
#'                         finite value for THIS parameter, and hence the
#'                         denominator behind this row's Mean/Rel_Bias/SD/RMSE
#'                         (all of which are computed with na.rm = TRUE).
#'
#' The N_Exists column carries whichever rule Figure 3 is plotting (see
#' .fig3_col() and the EXISTENCE_LOOSE block at the top of this file), so the
#' table always agrees with the figure printed beside it. N_Ascertained counts
#' the subset that reached this row's arithmetic.
#'
#' Under the published setting (EXISTENCE_LOOSE = FALSE) the two differ only
#' through NA handling, which is exactly the original's structure: for MLE they
#' are equal by construction, since the acceptance rule already rejected NA and
#' out-of-range targets; for FMLE, which applied no target test at all,
#' N_Ascertained falls below N_Exists on the MED and OBD rows whenever the
#' plug-in root-finding failed. MTD is closed-form and never drops.
compute_oc <- function(results, theta_true, Gamma = 0.2, Delta = 0.2,
                       model = "M1") {
  true_targets  <- get_target_doses(theta_true, Gamma, Delta, model = model)
  true_vals_all <- setNames(
    c(theta_true, true_targets),
    c(paste0("theta", 1:4), "MinED", "OBD", "MTD")
  )

  # Counted over ALL replicates, before the exists == 1 filter below — the same
  # source compute_existence() and the Figure 3 plot read, so the table and the
  # plot cannot disagree.
  #
  # WHICH pair is taken has to follow .fig3_col(), not be hard-coded: the
  # N_EXISTS / PR_EXIST row of this table is read as the number the figure
  # beside it plots. Naming the loose pair unconditionally was correct only
  # while EXISTENCE_LOOSE was TRUE; with FALSE the table would have shown the
  # loose count under a figure drawing the strict one.
  ecols <- if (identical(.fig3_col(), "Pr_Exists")) c("N_Exists", "Pr_Exists")
           else                                     c("N_Usable", "Pr_Usable")
  existence <- compute_existence(results) |>
    dplyr::select(method, n, dplyr::all_of(ecols)) |>
    dplyr::rename(N_Exists = !!ecols[1], Pr_Exists = !!ecols[2])

  results |>
    filter(exists == 1) |>
    pivot_longer(
      cols      = c(starts_with("theta"), "MinED", "OBD", "MTD"),
      names_to  = "parameter",
      values_to = "estimate"
    ) |>
    mutate(true_val = true_vals_all[parameter]) |>
    group_by(method, n, parameter) |>
    summarise(
      N_Ascertained = sum(!is.na(estimate)),
      Mean          = mean(estimate, na.rm = TRUE),
      Rel_Bias      = (mean(estimate, na.rm = TRUE) - first(true_val)) / abs(first(true_val)),
      SD            = sd(estimate, na.rm = TRUE),
      RMSE          = sqrt(mean((estimate - first(true_val))^2, na.rm = TRUE)),
      .groups       = "drop"
    ) |>
    dplyr::left_join(existence, by = c("method", "n")) |>
    dplyr::relocate(N_Exists, Pr_Exists, .before = N_Ascertained)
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
  c(RMSE1 = sqrt(sum(diag(Mhat))), RMSE2 = det(Mhat)^(1 / 8))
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

#' Proportion of replicates yielding an estimate, per (method, n)
#'
#' What `exists` means depends on ORIGINAL_PROB_ESTIMATE (see the CONFIG block
#' at the top of this file). Under TRUE it is the paper's Pr(estimate exists);
#' under FALSE it is the app's stricter, method-symmetric "usable" rule, which
#' reads lower. .existence_labels() below keeps every title honest about which
#' one is on, so the two are never conflated.
#'
#' @param results data.frame from run_simulation()
#' @return data.frame(method, n, N_Total, N_Usable, Pr_Usable)
compute_existence <- function(results) {
  # Both flags, always. Which one Figure 3 draws is EXISTENCE_LOOSE's business
  # (see .fig3_col()); carrying the pair means the existence table can show the
  # gap between them, which is the whole point of separating the two.
  # exists_any is absent from a frame produced by an older build, so fall back
  # to the strict flag rather than erroring — the two coincided back then.
  if (!"exists_any" %in% names(results)) results$exists_any <- results$exists
  results |>
    group_by(method, n) |>
    summarise(
      N_Total   = dplyr::n(),
      N_Exists  = sum(exists_any == 1, na.rm = TRUE),
      Pr_Exists = mean(exists_any == 1, na.rm = TRUE),
      N_Usable  = sum(exists == 1, na.rm = TRUE),
      Pr_Usable = mean(exists == 1, na.rm = TRUE),
      .groups   = "drop"
    ) |>
    as.data.frame()
}

#' Column name Figure 3 (and Figure 6) plot, per EXISTENCE_LOOSE.
#'
#' One place decides, so plot_existence(), plot_existence_grid() and
#' plot_existence_designs() cannot drift apart or from the table beside them.
.fig3_col <- function() if (isTRUE(EXISTENCE_LOOSE)) "Pr_Exists" else "Pr_Usable"

#' Reduce a compute_existence() frame to the pair that is on display
#'
#' compute_existence() carries BOTH rules internally under fixed names
#' (N_Exists/Pr_Exists loose, N_Usable/Pr_Usable strict) because .fig3_prep()
#' must be able to pick either. Only the pair Figure 3 actually plots is shown:
#' this table sits directly under that figure and is read as its numbers, so a
#' second count beside it just invites the reader to wonder which line the plot
#' is drawing.
#'
#' The surviving pair is always called N_Exists / Pr_Exists, whichever rule
#' EXISTENCE_LOOSE selected. Deliberately NOT N_Ascertained: that name belongs
#' to the operating-characteristics table, where it is a per-ESTIMAND count (of
#' the accepted replicates, how many have a finite value for THIS column). The
#' two are different numbers — an FMLE MED row can read 269 where this reads
#' 270 — and sharing one name between them is what made the two tables look
#' inconsistent.
#'
#' One helper because three call sites format this frame: the Pr(estimate
#' exists) tab, report_payload() in shiny_server.R, and _report_check.R.
#'
#' @param df  Frame from compute_existence(), possibly with model/design added
#' @return The same frame carrying ONE count pair, named N_Exists / Pr_Exists.
#'   Every other column (method, n, N_Total, model, design) is untouched and
#'   keeps its position.
existence_display <- function(df) {
  keep <- if (isTRUE(EXISTENCE_LOOSE)) c("N_Exists", "Pr_Exists")
          else                         c("N_Usable", "Pr_Usable")
  drop <- setdiff(c("N_Exists", "Pr_Exists", "N_Usable", "Pr_Usable"), keep)
  df   <- df[, setdiff(names(df), drop), drop = FALSE]
  names(df)[names(df) == keep[1]] <- "N_Exists"
  names(df)[names(df) == keep[2]] <- "Pr_Exists"
  df
}

#' Copy that column to a fixed name so the three existence plots can share one
#' aes() instead of each re-deciding. `.pr` rather than overwriting either
#' source column: the frame is also printed as a table, where both belong.
.fig3_prep <- function(df) {
  col <- .fig3_col()
  # A frame from an older run has only the strict column; use it rather than
  # failing, and the plot's own subtitle still says which rule is in force.
  df$.pr <- if (col %in% names(df)) df[[col]] else df[["Pr_Usable"]]
  df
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
      data = data.frame(parameter = paste0("theta", 1:4), true_val = theta_true),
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

#' Common x-axis / theme for the sample-size curves
.n_curve_layers <- function(n_vals) {
  list(
    geom_line(),
    geom_point(size = 2),
    scale_x_continuous(breaks = sort(unique(n_vals))),
    theme_bw()
  )
}

#' Title and subtitle for the existence plots, matching the active mode
#'
#' Single source of truth so plot_existence(), plot_existence_grid() and the UI
#' can never drift from what passes_filter() is actually doing.
#'
#' @param stability_lim The |target| cap the run actually used, for the
#'   subtitle. Defaults to the paper's 30 so the analysis scripts and any other
#'   caller that does not track it still print something true of a default run;
#'   the app passes the value its run was given.
#' @return list(title, subtitle)
.existence_labels <- function(stability_lim = ORIGINAL_STABILITY_LIM[["MLE"]]) {
  # EXISTENCE_LOOSE decides the rule; ORIGINAL_PROB_ESTIMATE only matters for
  # the strict one, since the loose rule is the same either way.
  if (isTRUE(EXISTENCE_LOOSE)) {
    # Kept short: the subtitle is drawn at a fixed size and a long one is
    # clipped in the report, where the figure is scaled to the text column.
    return(list(
      title    = "Pr(estimate exists)",
      subtitle = paste("No separation & monotone (theta2 > 0, theta4 > 0);",
                       "target-dose screening counted separately")
    ))
  }
  if (isTRUE(ORIGINAL_PROB_ESTIMATE)) {
    list(
      title    = "Pr(estimate exists)",
      subtitle = paste0(
        "MLE = no separation & monotone & all |targets| <= ",
        format(stability_lim, trim = TRUE),
        "; FMLE = monotone only")
    )
  } else {
    list(
      title    = "Pr(usable estimate)",
      subtitle = paste("Converged & monotone (theta2 > 0, theta4 > 0) &",
                       "all |targets| <= stability limit")
    )
  }
}

#' Word for the replicates that survived the `exists` filter
#'
#' Figures 4 and 5 are computed on that same subset, so their subtitles must
#' track the active mode as well.
.kept_word <- function() if (isTRUE(ORIGINAL_PROB_ESTIMATE)) "converged" else "usable"

#' Pr(estimate exists) vs total sample size, by estimation method (Figure 3)
#'
#' @param exist_df data.frame from compute_existence()
#' @param model    CR efficacy model key, for the title (optional)
#' @param stability_lim The |target| cap the run used, named in the subtitle
#' @return ggplot object
plot_existence <- function(exist_df, model = NULL,
                           stability_lim = ORIGINAL_STABILITY_LIM[["MLE"]]) {
  lab <- .existence_labels(stability_lim)
  exist_df <- .fig3_prep(exist_df)
  ggplot(exist_df, aes(x = n, y = .pr, colour = method, group = method)) +
    .n_curve_layers(exist_df$n) +
    geom_text(aes(label = sprintf("%.3f", .pr)), vjust = -1.1,
              size = 3, show.legend = FALSE) +
    scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.1)) +
    labs(
      title    = paste0(lab$title, .model_tag(model)),
      subtitle = lab$subtitle,
      x = "Total sample size n", y = "Proportion of replicates",
      colour = "Method"
    )
}

#' RMSE1 / RMSE2 of theta-hat vs total sample size (cf. Figure 4)
#'
#' @param rmse_df data.frame from compute_rmse_theta()
#' @param model   CR efficacy model key, for the title (optional)
#' @return ggplot object
plot_rmse_theta <- function(rmse_df, model = NULL) {
  long <- rmse_df |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure = factor(measure, levels = c("RMSE1", "RMSE2"),
                            labels = c("RMSE1 = sqrt(tr M)",
                                       "RMSE2 = (det M)^(1/8)")))

  # A (method, n) cell with too few usable replicates has a singular MSE matrix
  # and yields NA. ggplot would only warn, but app.R runs options(warn = 2), so
  # that warning is fatal — drop such rows explicitly and name them.
  bad  <- long |> filter(!is.finite(value)) |> distinct(method, n)
  long <- long |> filter(is.finite(value))

  ggplot(long, aes(x = n, y = value, colour = method, group = method)) +
    .n_curve_layers(rmse_df$n) +
    facet_wrap(~ measure, scales = "free_y") +
    expand_limits(y = 0) +
    labs(
      title    = paste0("Estimation accuracy of theta", .model_tag(model)),
      subtitle = paste("M = empirical MSE matrix of theta-hat over",
                       .kept_word(), "replicates"),
      caption  = .dropped_caption(bad),
      x = "Total sample size n", y = "RMSE", colour = "Method"
    ) +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
}

#' RMSE of the plug-in target doses vs total sample size (cf. Figure 5)
#'
#' @param oc    data.frame from compute_oc()
#' @param model CR efficacy model key, for the title (optional)
#' @return ggplot object
plot_rmse_targets <- function(oc, model = NULL) {
  df <- oc |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")))

  bad <- df |> filter(!is.finite(RMSE)) |> distinct(method, n)
  df  <- df |> filter(is.finite(RMSE))

  ggplot(df, aes(x = n, y = RMSE, colour = method, group = method)) +
    .n_curve_layers(df$n) +
    facet_wrap(~ parameter, scales = "free_y") +
    expand_limits(y = 0) +
    labs(
      title    = paste0("Estimation accuracy of the target doses",
                        .model_tag(model)),
      subtitle = paste("Plug-in estimates,", .kept_word(), "replicates only"),
      caption  = .dropped_caption(bad),
      x = "Total sample size n", y = "RMSE (log-dose)", colour = "Method"
    ) +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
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
                                models    = names(CR_MODELS),
                                designs   = NULL) {

  comp_colors <- c(pi1 = "#2c7fb8",   # blue   - neutrality
                   pi2 = "#27ae60",   # green  - success
                   pi3 = "#c0392b")   # red    - toxicity

  # --- Target doses per model (closed-form / root-finding; no simulation) --
  targets_all <- do.call(rbind, lapply(models, function(mk) {
    m  <- resolve_model(mk)
    tt <- get_target_doses(theta_true, Gamma = Gamma, Delta = Delta, model = mk)
    data.frame(
      model_lab = paste0(mk, ": ", m$label),
      label     = c("MED", "OBD", "MTD"),
      d         = as.numeric(tt[c("MinED", "OBD", "MTD")]),
      color     = c(comp_colors[["pi1"]], comp_colors[["pi2"]], comp_colors[["pi3"]]),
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
    anchors   <- c(anchor_doses, targets_all$d, if (has_bounds) c(x_L, x_U))
    anchors   <- anchors[is.finite(anchors)]
    rng       <- if (length(anchors)) range(anchors) else c(-2, 6)
    pad       <- max(0.25 * diff(rng), 1)
    dose_grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 250)
  }

  # --- Curves per model on the shared grid ----------------------------------
  curves_all <- do.call(rbind, lapply(models, function(mk) {
    m  <- resolve_model(mk)
    z1 <- theta_true[1] + theta_true[2] * dose_grid
    z2 <- theta_true[3] + theta_true[4] * dose_grid
    G  <- m$G(z1)
    Fz <- F_tox(z2)
    data.frame(
      model_lab = paste0(mk, ": ", m$label),
      d   = dose_grid,
      pi1 = (1 - G) * (1 - Fz),
      pi2 = G * (1 - Fz),
      pi3 = Fz
    )
  })) |>
    tidyr::pivot_longer(c(pi1, pi2, pi3), names_to = "component", values_to = "pi_val") |>
    dplyr::mutate(color = unname(comp_colors[component]))

  model_labs <- unique(curves_all$model_lab)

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
      data.frame(model_lab = paste0(mk, ": ", resolve_model(mk)$label),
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
  x_min <- min(dose_grid)
  x_max <- max(dose_grid)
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
    { if (has_bounds)
      geom_text(data = data.frame(d = c(x_L, x_U), label = c("d_min", "d_max")),
                aes(x = d, y = -0.06, label = label), size = 2.6, vjust = 1)
    } +
    { if (!is.null(design_df))
      geom_col(data = design_df, aes(x = dose, y = rho),
               width = bar_width, fill = "grey60", color = "grey40", alpha = 0.6)
    } +
    { if (!is.null(design_df) && !all(is.na(design_df$rho)))
      geom_text(data = design_df,
                aes(x = dose, y = rho, label = sprintf("%.3f", rho)),
                vjust = -0.4, size = 2.8)
    } +
    geom_line(data = curves_all,
              aes(x = d, y = pi_val, color = color, group = component),
              linewidth = 0.9) +
    geom_vline(data = targets_all,
               aes(xintercept = d, color = color),
               linetype = "dotted", linewidth = 0.6) +
    geom_segment(data = connectors_df,
                 aes(x = x_start, xend = d, y = threshold, yend = threshold, color = color),
                 linetype = "dotted", linewidth = 0.6) +
    geom_text(data = targets_all,
              aes(x = d, y = -0.06, label = sprintf("%s\n%.2f", label, d), color = color),
              size = 2.6, vjust = 1, lineheight = 0.85) +
    facet_wrap(~ model_lab, ncol = 2) +
    scale_color_identity() +
    scale_y_continuous(limits = c(-0.14, 1.02), breaks = seq(0, 1, 0.2)) +
    coord_cartesian(clip = "off") +
    labs(
      title    = if (length(model_labs) == 1) {
        paste0("Theoretical Trinomial Response Curves — ", model_labs)
      } else {
        "Theoretical Trinomial Response Curves by Contingent-Response Model"
      },
      subtitle = sprintf(
        "Curves: blue = π₁ (neutrality), green = π₂ (success), red = π₃ (toxicity)  |  Gray bars = design doses (ρ labelled)  |  Refs: Γ=%.2f, Δ=%.2f",
        Gamma, Delta),
      x = "Log-Dose",
      y = expression(pi[j](d))
    ) +
    theme_bw() +
    theme(plot.margin = margin(8, 12, 16, 8),
          plot.subtitle = element_text(size = 9))

  # Redundant with the title when only one model is shown — drop the strip.
  if (length(model_labs) == 1) {
    p <- p + theme(strip.background = element_blank(),
                   strip.text       = element_blank())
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

  p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    geom_vline(xintercept = c(x_L, x_U), linewidth = 0.6) +   # solid: d_min/d_max
    geom_vline(xintercept = mtd, color = comp_colors[["MTD"]],
               linetype = "dashed", linewidth = 0.6) +
    geom_line(data = curve_df, aes(x = d, y = phi), linewidth = 0.9) +
    geom_point(data = design_df, aes(x = d, y = phi), shape = 17, size = 3.5) +
    # Label every support point that is NOT already named by a reference line
    # below (d_min / d_max / MTD). The support is no longer guaranteed to be
    # three points with the first at d_min and the last at MTD, so this cannot
    # just hard-code row 2.
    geom_text(data = design_df[!apply(
                abs(outer(design_df$d, c(x_L, x_U, mtd), "-")) < 1e-3, 1, any),
                , drop = FALSE],
              aes(x = d, y = phi, label = sprintf("%.2f", d)),
              vjust = -1.1, size = 3) +
    geom_vline(data = target_df, aes(xintercept = d, color = color),
               linetype = "dotted", linewidth = 0.6) +
    geom_text(data = target_df,
              aes(x = d, y = y_lab, label = sprintf("%s\n%.2f", label, d), color = color),
              size = 2.7, vjust = 1, lineheight = 0.85) +
    annotate("text", x = x_L, y = y_lab, label = "d_min", vjust = 1, size = 2.7) +
    annotate("text", x = x_U, y = y_lab, label = "d_max", vjust = 1, size = 2.7) +
    scale_color_identity() +
    coord_cartesian(xlim = c(x_L - pad, x_hi + pad), ylim = c(y_lo, y_hi), clip = "off") +
    labs(
      title    = sprintf("GET Sensitivity Function — D-LORD (%s)", m$label),
      subtitle = sprintf(
        "φ(d) = tr[M(ξ*)⁻¹μ(d)] − 4 ≤ 0 on [d_min, MTD], = 0 at ▲ design points  |  ρ* = (%s) at x = (%s)",
        paste(sprintf("%.3f", design$rho), collapse = ", "),
        paste(sprintf("%.2f", design$x), collapse = ", ")),
      caption  = cap,
      x = "Log-Dose",
      y = expression(phi(d))
    ) +
    theme_bw() +
    theme(plot.margin = margin(8, 12, 22, 8),
          plot.subtitle = element_text(size = 8.5),
          plot.caption  = element_text(size = 8, hjust = 0, color = "#b9770e"))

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
.model_facet <- function(mk) paste0(mk, ": ", resolve_model(mk)$label, " efficacy")

#' Solve the D-LORD for several models at once
#'
#' @return named list keyed by model key; each element is either
#'         list(x, rho, logdet, mtd, max_phi) from solve_dlord(), or
#'         list(error = <message>) when no D-optimal design exists for that
#'         model at this theta (see solve_dlord's well-posedness check).
#'         Callers must handle the error form — an ill-posed model must not
#'         abort the whole sweep, it just loses its panel.
solve_dlord_all <- function(theta_true, x_L, Gamma = 0.2,
                            models = names(CR_MODELS), ...) {
  out <- lapply(models, function(mk)
    tryCatch(solve_dlord(theta_true, x_L = x_L, Gamma = Gamma, model = mk, ...),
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
                                  models = names(CR_MODELS), designs = NULL) {
  if (is.null(designs))
    designs <- solve_dlord_all(theta_true, x_L, Gamma, models)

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
    d_c <- .link_support_dose(theta_true, mk)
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
        "push it to or below d_min, or choose another efficacy model."),
        resolve_model(mk)$label, .link_support_dose(theta_true, mk), x_L)
    } else if (!usable[i]) {
      reason[mk] <- sprintf(paste(
        "This model's design table cannot be used: %s. Fix it on the",
        "CR Model doses tab and the panel will draw."), designs[[mk]]$error)
    }
  }

  empty_curve <- data.frame(model_lab = character(0), d = numeric(0),
                            phi = numeric(0))
  bind <- function(parts) if (length(parts)) do.call(rbind, parts) else empty_curve

  curves <- bind(lapply(ok, function(mk) {
    d  <- designs[[mk]]
    gr <- seq(x_L, d$mtd, length.out = 400)
    data.frame(model_lab = .model_facet(mk), d = gr,
               phi = sensitivity_function(gr, d, theta_true, mk))
  }))
  pts <- bind(lapply(ok, function(mk) {
    d <- designs[[mk]]
    data.frame(model_lab = .model_facet(mk), d = d$x,
               phi = sensitivity_function(d$x, d, theta_true, mk))
  }))
  mtds <- if (length(ok)) do.call(rbind, lapply(ok, function(mk)
    data.frame(model_lab = .model_facet(mk), mtd = designs[[mk]]$mtd)))
  else data.frame(model_lab = character(0), mtd = numeric(0))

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
    geom_line(linewidth = 0.9) +
    geom_point(data = pts, shape = 17, size = 3) +
    geom_text(data = pts, aes(label = sprintf("%.2f", d)),
              vjust = -1.0, size = 2.6) +
    # geom_label, not geom_text: the note sits mid-panel, where the dashed
    # zero line and the gridlines run straight through it. The white box is
    # borderless (label.size = 0) so it reads as text, not as a callout.
    {if (!is.null(notes))
      geom_label(data = notes, aes(label = label), size = 2.7,
                 lineheight = 1.15, colour = "#b9770e", fontface = "italic",
                 fill = "white", label.size = 0, label.padding = unit(0.4, "lines"))} +
    facet_wrap(~ model_lab, ncol = 2, drop = FALSE) +
    coord_cartesian(ylim = c(y_lo, y_hi)) +
    labs(
      title = "GET Sensitivity Functions — D-LORD per contingent response model",
      subtitle = paste("Each panel uses that model's OWN D-LORD.",
                       "φ(d) ≤ 0 on [d_min, MTD], = 0 at ▲ support points."),
      # The per-model reason is printed INSIDE its own panel, so the caption
      # only names which models are affected — enough to see at a glance that
      # something is missing without repeating the explanation twice.
      caption = paste(c(
        if (length(bad)) sprintf("%s: no curve — see %s panel.",
                                 paste(bad, collapse = ", "),
                                 if (length(bad) == 1) "that" else "each"),
        if (phi_hi > 1e-4) sprintf("WARNING: max phi = %.3g > 0 — a design shown here is NOT D-optimal.", phi_hi)
      ), collapse = "\n"),
      x = "Log-Dose", y = expression(phi(d))
    ) +
    theme_bw() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
}

#' Pr(estimate exists) as grouped bars, faceted by model (paper Figure 3)
#'
#' @param exist_all data.frame from compute_existence() per model, row-bound
#'                  with a `model` column added
#' @param stability_lim The |target| cap the run used, named in the subtitle
plot_existence_grid <- function(exist_all,
                                stability_lim = ORIGINAL_STABILITY_LIM[["MLE"]]) {
  lab <- .existence_labels(stability_lim)
  df <- .fig3_prep(exist_all) |>
    filter(is.finite(.pr)) |>
    mutate(model_lab = vapply(model, .model_facet, character(1)),
           n_lab     = factor(paste0("n=", n), levels = paste0("n=", sort(unique(n)))))
  ggplot(df, aes(x = n_lab, y = .pr, fill = method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_text(aes(label = sub("^0\\.", ".", sprintf("%.2f", .pr))),
              position = position_dodge(width = 0.8), vjust = -0.4, size = 2.5) +
    facet_wrap(~ model_lab, nrow = 1) +
    scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.1)) +
    labs(title = paste0(lab$title, " by contingent response model"),
         subtitle = lab$subtitle,
         x = "Sample size", y = "Proportion of replicates", fill = "Method") +
    theme_bw() +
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
    mutate(model_lab = vapply(model, .model_facet, character(1))) |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure = factor(measure, levels = c("RMSE1", "RMSE2"),
                            labels = c("RMSE1 = sqrt(tr M)", "RMSE2 = (det M)^(1/8)")))
  bad  <- long |> filter(!is.finite(value)) |> distinct(model, method, n)
  long <- long |> filter(is.finite(value))
  ggplot(long, aes(x = n, y = value, colour = method, group = method)) +
    geom_line() + geom_point(size = 1.8) +
    facet_grid(measure ~ model_lab, scales = "free_y") +
    scale_x_continuous(breaks = sort(unique(long$n))) +
    expand_limits(y = 0) +
    labs(title = "Estimation accuracy of theta by contingent response model",
         subtitle = paste("M = empirical MSE matrix of theta-hat over",
                          .kept_word(), "replicates"),
         caption = .dropped_caption(bad),
         x = "Total sample size n", y = "RMSE", colour = "Method") +
    theme_bw() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
}

#' RMSE of the plug-in target doses, target x model grid (paper Figure 5)
plot_rmse_targets_grid <- function(oc_all) {
  df <- oc_all |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(model_lab = vapply(model, .model_facet, character(1)),
           parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")))
  bad <- df |> filter(!is.finite(RMSE)) |> distinct(model, method, n)
  df  <- df |> filter(is.finite(RMSE))
  ggplot(df, aes(x = n, y = RMSE, colour = method, group = method)) +
    geom_line() + geom_point(size = 1.8) +
    facet_grid(parameter ~ model_lab, scales = "free_y") +
    scale_x_continuous(breaks = sort(unique(df$n))) +
    expand_limits(y = 0) +
    labs(title = "Estimation accuracy of the target doses by contingent response model",
         subtitle = paste("Plug-in estimates,", .kept_word(), "replicates only"),
         caption = .dropped_caption(bad),
         x = "Total sample size n", y = "RMSE (log-dose)", colour = "Method") +
    theme_bw() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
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

.design_factor <- function(x) factor(x, levels = DESIGN_LEVELS)

#' Pr(estimate exists), Optimal vs Uniform design (paper Figure 6)
#'
#' @param exist_all data.frame from compute_existence() per (model, design),
#'                  row-bound with `model` and `design` columns added
#' @param stability_lim The |target| cap the run used, named in the subtitle
plot_existence_designs <- function(exist_all,
                                   stability_lim = ORIGINAL_STABILITY_LIM[["MLE"]]) {
  lab <- .existence_labels(stability_lim)
  df <- .fig3_prep(exist_all) |>
    filter(is.finite(.pr)) |>
    mutate(model_lab = vapply(model, .model_facet, character(1)),
           design    = .design_factor(design),
           n_lab     = factor(paste0("n=", n),
                              levels = paste0("n=", sort(unique(n)))))
  ggplot(df, aes(x = n_lab, y = .pr, fill = design)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_text(aes(label = sub("^0\\.", ".", sprintf("%.2f", .pr))),
              position = position_dodge(width = 0.8), vjust = -0.4, size = 2.5) +
    facet_grid(method ~ model_lab) +
    scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.1)) +
    labs(title = paste0(lab$title, ": D-LORD vs Uniform design"),
         subtitle = lab$subtitle,
         x = "Sample size", y = "Proportion of replicates", fill = "Design") +
    theme_bw() +
    theme(axis.text.x = element_text(size = 7))
}

#' RMSE1 / RMSE2 of theta-hat, Optimal vs Uniform design (paper Figure 7)
#'
#' @param rmse_all data.frame from compute_rmse_theta() per (model, design),
#'                 row-bound with `model` and `design` columns added
plot_rmse_theta_designs <- function(rmse_all) {
  long <- rmse_all |>
    mutate(model_lab = vapply(model, .model_facet, character(1)),
           design    = .design_factor(design)) |>
    pivot_longer(c("RMSE1", "RMSE2"), names_to = "measure", values_to = "value") |>
    mutate(measure = factor(measure, levels = c("RMSE1", "RMSE2"),
                            labels = c("RMSE1 = sqrt(tr M)", "RMSE2 = (det M)^(1/8)")))
  bad  <- long |> filter(!is.finite(value)) |> distinct(model, design, method, n)
  long <- long |> filter(is.finite(value))
  ggplot(long, aes(x = n, y = value, colour = design,
                   linetype = method, group = interaction(design, method))) +
    geom_line() + geom_point(size = 1.8) +
    facet_grid(measure ~ model_lab, scales = "free_y") +
    scale_x_continuous(breaks = sort(unique(long$n))) +
    expand_limits(y = 0) +
    labs(title = "Estimation accuracy of theta: D-LORD vs Uniform design",
         subtitle = paste("M = empirical MSE matrix of theta-hat over",
                          .kept_word(), "replicates"),
         caption = .dropped_caption(bad),
         x = "Total sample size n", y = "RMSE",
         colour = "Design", linetype = "Method") +
    theme_bw() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
}

#' RMSE of the plug-in target doses, Optimal vs Uniform design (paper Figure 8)
#'
#' @param oc_all data.frame from compute_oc() per (model, design), row-bound
#'               with `model` and `design` columns added
plot_rmse_targets_designs <- function(oc_all) {
  df <- oc_all |>
    filter(parameter %in% c("MinED", "OBD", "MTD")) |>
    mutate(model_lab = vapply(model, .model_facet, character(1)),
           design    = .design_factor(design),
           parameter = factor(parameter, levels = c("MinED", "OBD", "MTD"),
                              labels = c("MED", "OBD", "MTD")))
  bad <- df |> filter(!is.finite(RMSE)) |> distinct(model, design, method, n)
  df  <- df |> filter(is.finite(RMSE))
  ggplot(df, aes(x = n, y = RMSE, colour = design,
                 linetype = method, group = interaction(design, method))) +
    geom_line() + geom_point(size = 1.8) +
    facet_grid(parameter ~ model_lab, scales = "free_y") +
    scale_x_continuous(breaks = sort(unique(df$n))) +
    expand_limits(y = 0) +
    labs(title = "Estimation accuracy of the target doses: D-LORD vs Uniform design",
         subtitle = paste("Plug-in estimates,", .kept_word(), "replicates only"),
         caption = .dropped_caption(bad),
         x = "Total sample size n", y = "RMSE (log-dose)",
         colour = "Design", linetype = "Method") +
    theme_bw() +
    theme(plot.caption = element_text(size = 8, hjust = 0, colour = "#b9770e"))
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
                           model     = "M1") {

  method_label <- unique(results$method)
  m            <- resolve_model(model)

  # --- Dose grid -----------------------------------------------------------
  true_targets <- get_target_doses(theta_true, Gamma = Gamma, Delta = Delta,
                                   model = model)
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
  
  true_long <- pi_from_theta(theta_true, dose_grid) |>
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
    geom_text(data = target_df[1, , drop = FALSE],
              aes(x = d, y = -0.04,
                  label = sprintf("%s\n%.2f", label, d)),
              color = target_df$color[1],
              size = 3, vjust = 1, lineheight = 0.85) +
    geom_text(data = target_df[2, , drop = FALSE],
              aes(x = d, y = -0.04,
                  label = sprintf("%s\n%.2f", label, d)),
              color = target_df$color[2],
              size = 3, vjust = 1, lineheight = 0.85) +
    geom_text(data = target_df[3, , drop = FALSE],
              aes(x = d, y = -0.04,
                  label = sprintf("%s\n%.2f", label, d)),
              color = target_df$color[3],
              size = 3, vjust = 1, lineheight = 0.85) +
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
      subtitle = sprintf(
        "Curves: blue = \u03c0\u2081 (neutrality), green = \u03c0\u2082 (success), red = \u03c0\u2083 (toxicity)  |  Bands: %d\u2013%d%% pointwise across estimated \u03b8  |  Refs: \u0393=%.2f, \u0394=%.2f",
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
                                 x_k = x_design, theta_true = theta_true,
                                 stability_lim = 30, model = cr_model)

  results_fmle <- run_simulation("FMLE", sim_data = sim_data,
                                 x_k = x_design, theta_true = theta_true,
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