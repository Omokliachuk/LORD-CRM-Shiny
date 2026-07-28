# =============================================================================
# uboin3_sim.R
# U-BOIN3 adaptive design + D-LORD head-to-head simulation framework
# =============================================================================
# Extends the fixed-design MLE/FMLE engine in dose_sim_v2.R (which MUST be
# sourced first) with:
#
#   Study 1 — D-LORD vs U-BOIN3 head-to-head (run_headtohead)
#   Study 2 — U-BOIN3 MTD/OBD decision-rule comparison (run_decision_rules)
#
# The trinary contingent-response model, link registry (CR_MODELS / resolve_model
# / F_tox), FMLE estimator (estimate_fmle + neg_penalized_ll + calc_firth_penalty
# + fit_eff_optim), analytic targets (get_target_doses), restricted D-optimal
# design solver (solve_dlord) and biological filter (passes_filter) are all
# REUSED from dose_sim_v2.R — this file adds only the adaptive-design layer.
#
# U-BOIN3 itself (Bayesian optimal-interval escalation + utility optimization)
# is model-free; the efficacy model (M1..M4) enters only through (a) the truth
# used to draw patient outcomes and (b) the model-aware FMLE decision rules.
#
# Sources / provenance:
#   * Vida Zoljalali, MSc thesis (MsC/Vida-MSc_Thesis.pdf), Sec. 2.3 (design),
#     2.3.1 (4 decision rules), 3.1 (scenarios A-D), Tables 1-2 / Figs 11,13.
#   * LORDs_Paper3_v1.1_Jul20.tex, Sec. 4 and appended task notes (lines 932-971).
#   * Ported/refactored from UBOIN_update/UBOIN3-selection_rules.R and
#     UBOIN_update/LORDs_UBOIN3.R (kept untouched as reference); this version is
#     parameterized (no globals), model-aware, seeded/reproducible, and adds the
#     delta-method candidate-set enrichment from the thesis.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(doParallel)
  library(foreach)
})


# =============================================================================
# SECTION U0 — Scenario registry (Vida thesis, Sec. 3.1 / Tables 1-2)
# =============================================================================
# Each entry: theta_true, discrete study-dose grid (log-dose), and the TRUE
# discrete MTD / OBD dose LEVEL (index into x_doses; NA = "None" is correct).
UBOIN_SCENARIOS <- list(
  A = list(label = "A — realistic (OBD mid-window)",
           theta = c(0.855, 0.566, -5.768, 1.0),
           x_doses = 1:5, true_mtd_dose = 4L, true_obd_dose = 3L),
  B = list(label = "B — plateau efficacy, MTD at top",
           theta = c(2.017, 2.827, -11.537, 2.0),
           x_doses = 1:5, true_mtd_dose = 5L, true_obd_dose = 2L),
  C = list(label = "C — no toxicity (MTD above range)",
           theta = c(-3.539, 1.124, -26.618, 3.674),
           x_doses = 1:5, true_mtd_dose = 5L, true_obd_dose = 5L),
  D = list(label = "D — all doses too toxic (stop)",
           theta = c(1.437, 0.125, -1.525, 1.227),
           x_doses = 1:5, true_mtd_dose = NA_integer_, true_obd_dose = NA_integer_)
)

#' Look up a scenario by key ("A".."D"); returns the list entry.
resolve_scenario <- function(key = "A") {
  if (is.list(key)) return(key)
  key <- toupper(as.character(key))
  if (!key %in% names(UBOIN_SCENARIOS))
    stop("Unknown scenario '", key, "'. Choose one of: ",
         paste(names(UBOIN_SCENARIOS), collapse = ", "))
  UBOIN_SCENARIOS[[key]]
}


# =============================================================================
# SECTION U1 — Model-aware category probabilities
# =============================================================================
#' Trinary category probabilities (neutral, success, toxicity) at a single dose.
#' Mirrors generate_data()'s construction but for one dose / arbitrary model.
cr_probs_model <- function(theta, x, model = "M1") {
  m <- resolve_model(model)
  G <- m$G(theta[1] + theta[2] * x)      # efficacy link (model-specific)
  H <- F_tox(theta[3] + theta[4] * x)    # toxicity link (logistic)
  c((1 - G) * (1 - H), G * (1 - H), H)
}


# =============================================================================
# SECTION U2 — BOIN boundaries & Bayesian admissibility (pure functions)
# =============================================================================
# Ported from UBOIN3-selection_rules.R:157-222. U-BOIN3's Dirichlet(1/3,1/3,1/3)
# posterior machinery is model-free (toxicity is always logistic anyway).

#' Optimal local BOIN escalation/de-escalation boundaries (Liu & Yuan 2015)
boin_boundaries <- function(phi, phi1 = 0.6 * phi, phi2 = 1.4 * phi) {
  lambda_e <- log((1 - phi1) / (1 - phi)) /
    log(phi * (1 - phi1) / (phi1 * (1 - phi)))
  lambda_d <- log((1 - phi) / (1 - phi2)) /
    log(phi2 * (1 - phi) / (phi * (1 - phi2)))
  list(lambda_e = lambda_e, lambda_d = lambda_d)
}

#' Pr(pi_T(d_j) > Gamma | data), Beta marginal of the Dirichlet(1/3,1/3,1/3) post.
prob_tox_exceeds <- function(n1, n2, n3, j, Gamma) {
  nj <- n1[j] + n2[j] + n3[j]
  1 - pbeta(Gamma, 1 / 3 + n3[j], 2 / 3 + (nj - n3[j]))
}

#' Pr(pi_N(d_j) > Delta | data), analogous neutral-outcome marginal.
prob_neutral_exceeds <- function(n1, n2, n3, j, Delta) {
  nj <- n1[j] + n2[j] + n3[j]
  1 - pbeta(Delta, 1 / 3 + n1[j], 2 / 3 + (nj - n1[j]))
}

#' Posterior mean utility at dose j. psi = c(neutral, success, toxic).
posterior_utility <- function(n1, n2, n3, j, psi) {
  nj <- n1[j] + n2[j] + n3[j]
  (psi[1] * (1 / 3 + n1[j]) + psi[2] * (1 / 3 + n2[j]) +
     psi[3] * (1 / 3 + n3[j])) / (nj + 1)
}

#' Safety elimination: a dose whose posterior toxicity exceedance > CT is removed
#' together with all higher doses.
compute_elimination <- function(n1, n2, n3, eliminated, Gamma, CT) {
  J <- length(n1)
  for (j in seq_len(J)) {
    nj <- n1[j] + n2[j] + n3[j]
    if (nj > 0 && !eliminated[j] && prob_tox_exceeds(n1, n2, n3, j, Gamma) > CT) {
      eliminated[j:J] <- TRUE
    }
  }
  eliminated
}

#' Admissible set: tried, not eliminated, tox-safe (<= CT) and above-MED (<= CN).
compute_admissible_set <- function(n1, n2, n3, eliminated, Gamma, Delta, CT, CN) {
  J     <- length(n1)
  tried <- (n1 + n2 + n3) > 0
  ok <- vapply(seq_len(J), function(j) {
    if (!tried[j] || eliminated[j]) return(FALSE)
    prob_tox_exceeds(n1, n2, n3, j, Gamma) <= CT &&
      prob_neutral_exceeds(n1, n2, n3, j, Delta) <= CN
  }, logical(1))
  which(ok)
}

#' Weighted pool-adjacent-violators isotonic regression (model-assisted MTD rule)
weighted_pava <- function(y, w) {
  val <- c(); wt <- c(); len <- c()
  for (k in seq_along(y)) {
    val <- c(val, y[k]); wt <- c(wt, w[k]); len <- c(len, 1)
    while (length(val) > 1 && val[length(val)] < val[length(val) - 1]) {
      m       <- length(val)
      new_w   <- wt[m - 1] + wt[m]
      new_val <- (val[m - 1] * wt[m - 1] + val[m] * wt[m]) / new_w
      val <- c(val[-((m - 1):m)], new_val)
      wt  <- c(wt[-((m - 1):m)], new_w)
      len <- c(len[-((m - 1):m)], len[m - 1] + len[m])
    }
  }
  rep(val, len)
}


# =============================================================================
# SECTION U3 — FMLE wrappers for a completed design (reuse dose_sim_v2.R)
# =============================================================================

#' Combined 4-parameter fit degeneracy guard (Vida Sec. 2.3.2). TRUE = fall back.
combined_data_degenerate <- function(n1, n2, n3) {
  n <- n1 + n2 + n3
  if (sum(n > 0) < 2)                 return(TRUE)   # < 2 doses tried
  if (sum(n3) == 0 || sum(n3) == sum(n)) return(TRUE) # no / all toxicity
  if (sum(n1 + n2) < 2)               return(TRUE)   # < 2 non-toxic patients
  if (sum(n2) == 0 || sum(n1) == 0)   return(TRUE)   # success or neutral unseen
  FALSE
}

#' Full 4-parameter FMLE for one completed design (any M1..M4).
#'
#' Reuses estimate_fmle() from dose_sim_v2.R for the point estimate, then adds
#' the biological/monotonicity flag (theta2>0 & theta4>0), plug-in targets, and
#' (optionally) the penalized-likelihood covariance via optimHess() for the
#' delta-method candidate-set CIs.
#'
#' @return named numeric: exists, theta1..4, MinED, OBD, MTD
#'         plus attribute "vcov" (4x4) when want_vcov = TRUE and exists == 1.
fit_design_fmle <- function(x_k, n1, n2, n3, model = "M1", theta_init = NULL,
                            Gamma = 0.2, Delta = 0.2,
                            degenerate_check = FALSE, want_vcov = FALSE) {
  na_out <- c(exists = 0, theta1 = NA_real_, theta2 = NA_real_,
              theta3 = NA_real_, theta4 = NA_real_,
              MinED = NA_real_, OBD = NA_real_, MTD = NA_real_)

  if (degenerate_check && combined_data_degenerate(n1, n2, n3)) return(na_out)

  sim_data <- data.frame(x = x_k, n1 = n1, n2 = n2, n3 = n3)
  n_k      <- n1 + n2 + n3
  if (is.null(theta_init)) theta_init <- c(0.85, 0.5, -5, 1)

  est <- tryCatch(
    estimate_fmle(sim_data, x_k, n_k, theta_init = theta_init, model = model),
    error = function(e) NULL
  )
  if (is.null(est)) return(na_out)

  th          <- est$theta_est
  exists_flag <- as.integer(is.finite(th[2]) && is.finite(th[4]) &&
                              th[2] > 0 && th[4] > 0)
  targets <- if (exists_flag == 1) {
    get_target_doses(th, Gamma = Gamma, Delta = Delta, model = model)
  } else c(MinED = NA_real_, OBD = NA_real_, MTD = NA_real_)

  out <- c(exists = exists_flag,
           theta1 = th[1], theta2 = th[2], theta3 = th[3], theta4 = th[4],
           targets)

  if (want_vcov && exists_flag == 1) {
    V <- tryCatch({
      H <- optimHess(th, neg_penalized_ll, sim_data = sim_data,
                     x_k = x_k, n_k = n_k, model = model)
      solve(H)
    }, error = function(e) NULL)
    attr(out, "vcov") <- V
  }
  out
}


# =============================================================================
# SECTION U4 — Toxicity-only 2-parameter Firth fit (Stage-1 MTD rules)
# =============================================================================
# Toxicity is always logistic, so this sub-model is model-independent. Separable
# from the efficacy fit, it reproduces the (theta3, theta4) block at lower risk
# of failure on Stage-1 data. Ported from UBOIN3-selection_rules.R:131-155.

calc_firth_penalty_tox <- function(theta34, x_k, n_k) {
  z2  <- theta34[1] + theta34[2] * x_k
  w_t <- exp(z2) / (1 + exp(z2))^2
  X   <- cbind(1, x_k)
  Mt  <- t(X) %*% (n_k * w_t * X)
  0.5 * determinant(Mt, logarithm = TRUE)$modulus
}

penalized_ll_tox <- function(theta34, x_k, n_k, n3_k) {
  z2    <- theta34[1] + theta34[2] * x_k
  logF  <- z2 - log(1 + exp(z2)); log1F <- -log(1 + exp(z2))
  ll    <- sum(n3_k * logF + (n_k - n3_k) * log1F)
  -(ll + calc_firth_penalty_tox(theta34, x_k, n_k))
}

#' @return list(exists, theta3, theta4, vcov) — vcov is the 2x2 covariance of
#'         (theta3, theta4) from optimHess (NULL if the fit is skipped/fails).
fit_toxicity_firth <- function(x_k, n_k, n3_k, start = c(-5, 1)) {
  if (sum(n_k > 0) < 2 || sum(n3_k) == 0 || sum(n3_k) == sum(n_k)) {
    return(list(exists = FALSE, theta3 = NA_real_, theta4 = NA_real_, vcov = NULL))
  }
  fit <- tryCatch(
    optim(par = start, fn = penalized_ll_tox, x_k = x_k, n_k = n_k, n3_k = n3_k,
          method = "Nelder-Mead"),
    error = function(e) NULL
  )
  if (is.null(fit)) return(list(exists = FALSE, theta3 = NA_real_,
                                theta4 = NA_real_, vcov = NULL))
  V <- tryCatch(solve(optimHess(fit$par, penalized_ll_tox,
                                x_k = x_k, n_k = n_k, n3_k = n3_k)),
                error = function(e) NULL)
  list(exists = fit$par[2] > 0, theta3 = fit$par[1], theta4 = fit$par[2], vcov = V)
}


# =============================================================================
# SECTION U5 — U-BOIN3 adaptive trial simulator
# =============================================================================
#' Simulate ONE U-BOIN3 trial. Two-stage: Stage-1 BOIN toxicity escalation until
#' any dose reaches s1; Stage-2 utility optimization until N exhausted or any
#' dose reaches s2; safety stop if the lowest dose is eliminated. Outcomes are
#' drawn from the selected model truth via cr_probs_model().
#'
#' Reproducibility: if rng_seed is given, set.seed(rng_seed) is called first, so
#' the whole adaptive run is deterministic from a single per-replicate seed
#' (adaptive data cannot be pre-generated; this is the "pre-gen where possible"
#' contract — see pregenerate_uboin3_seeds()).
#'
#' @return list with Stage-1 snapshot (n1_s1,n2_s1,n3_s1,eliminated_s1,
#'         dose1_elim_early) and final combined counts (n1,n2,n3,eliminated).
run_uboin3_trial <- function(theta_true, x_doses, model = "M1",
                             Gamma = 0.2, Delta = 0.2,
                             psi = c(40, 100, 0),
                             cohort_size = 3, s1 = 15, s2 = 24, N_total = 60,
                             CT = 0.95, CN = 0.90,
                             lambda_e = NULL, lambda_d = NULL,
                             s1_stage_max = Inf, rng_seed = NULL) {
  if (!is.null(rng_seed)) set.seed(rng_seed)
  if (is.null(lambda_e) || is.null(lambda_d)) {
    bd <- boin_boundaries(Gamma); lambda_e <- bd$lambda_e; lambda_d <- bd$lambda_d
  }

  J  <- length(x_doses)
  n1 <- n2 <- n3 <- rep(0, J)
  eliminated <- rep(FALSE, J)

  cur_dose <- 1L; stage <- 1L; j_max_tried <- 1L; total_n <- 0L
  stage1_total <- 0L

  n1_s1 <- n2_s1 <- n3_s1 <- eliminated_s1 <- NULL
  dose1_elim_early      <- FALSE
  stage1_snapshot_taken <- FALSE

  take_stage1_snapshot <- function() {
    n1_s1 <<- n1; n2_s1 <<- n2; n3_s1 <<- n3
    eliminated_s1 <<- eliminated
    stage1_snapshot_taken <<- TRUE
  }

  repeat {
    remaining <- N_total - total_n
    if (remaining <= 0) break
    csize <- min(cohort_size, remaining)

    if (stage == 1) {
      dose_idx <- cur_dose
    } else {
      nj_max       <- n1[j_max_tried] + n2[j_max_tried] + n3[j_max_tried]
      piT_hat_jmax <- if (nj_max > 0) n3[j_max_tried] / nj_max else 0
      if (!eliminated[j_max_tried] && piT_hat_jmax <= lambda_e && j_max_tried < J) {
        dose_idx <- j_max_tried + 1L
      } else {
        A <- compute_admissible_set(n1, n2, n3, eliminated, Gamma, Delta, CT, CN)
        if (length(A) == 0) break
        util     <- vapply(A, function(j) posterior_utility(n1, n2, n3, j, psi), numeric(1))
        dose_idx <- A[which.max(util)]
      }
    }

    p    <- cr_probs_model(theta_true, x_doses[dose_idx], model)
    outc <- as.vector(rmultinom(1, csize, p))
    n1[dose_idx] <- n1[dose_idx] + outc[1]
    n2[dose_idx] <- n2[dose_idx] + outc[2]
    n3[dose_idx] <- n3[dose_idx] + outc[3]
    total_n <- total_n + csize
    if (stage == 1) stage1_total <- stage1_total + csize
    if (dose_idx > j_max_tried) j_max_tried <- dose_idx

    eliminated <- compute_elimination(n1, n2, n3, eliminated, Gamma, CT)
    if (eliminated[1]) {                       # Safety rule 1: stop, no MTD/OBD
      if (stage == 1 && !stage1_snapshot_taken) {
        take_stage1_snapshot(); dose1_elim_early <- TRUE
      }
      break
    }

    nj_cur <- n1[dose_idx] + n2[dose_idx] + n3[dose_idx]

    if (stage == 1) {
      if (eliminated[dose_idx]) {
        cur_dose <- if (dose_idx > 1) dose_idx - 1L else 1L
      } else {
        piT_hat <- n3[dose_idx] / nj_cur
        cur_dose <- if (piT_hat <= lambda_e) min(dose_idx + 1L, J)
                    else if (piT_hat >= lambda_d) max(dose_idx - 1L, 1L)
                    else dose_idx
      }
      # Transition to Stage 2: any dose reaches s1, or (optional) Stage-1 cap hit
      if (nj_cur >= s1 || stage1_total >= s1_stage_max) {
        take_stage1_snapshot(); stage <- 2L
      }
    }

    if (total_n >= N_total) {
      if (stage == 1 && !stage1_snapshot_taken) take_stage1_snapshot()
      break
    }
    if (stage == 2 && nj_cur >= s2) break
  }

  if (!stage1_snapshot_taken) take_stage1_snapshot()   # never left Stage 1

  list(x_doses = x_doses,
       n1_s1 = n1_s1, n2_s1 = n2_s1, n3_s1 = n3_s1,
       eliminated_s1 = eliminated_s1, dose1_elim_early = dose1_elim_early,
       n1 = n1, n2 = n2, n3 = n3, eliminated = eliminated)
}

#' Deterministic per-replicate seed vector for the adaptive design.
pregenerate_uboin3_seeds <- function(N_sim, master_seed = 1234) {
  set.seed(master_seed)
  sample.int(.Machine$integer.max, N_sim)
}


# =============================================================================
# SECTION U6 — Decision rules (4 MTD + 4 OBD) with candidate-set enrichment
# =============================================================================

# ---- MTD rules (Stage-1 data only) ----

mtd_empirical <- function(tr) {
  n_s1 <- tr$n1_s1 + tr$n2_s1 + tr$n3_s1
  if (all(n_s1 == 0)) return(NA_integer_)
  which.max(n_s1)
}

mtd_model_assisted <- function(tr, Gamma) {
  if (tr$dose1_elim_early) return(NA_integer_)
  n_s1 <- tr$n1_s1 + tr$n2_s1 + tr$n3_s1
  cand <- which(n_s1 > 0 & !tr$eliminated_s1)
  if (length(cand) == 0) return(NA_integer_)
  y   <- tr$n3_s1[cand] / n_s1[cand]
  iso <- weighted_pava(y, n_s1[cand])
  cand[which.min(abs(iso - Gamma))]
}

#' Model-based MTD rules (prob + direct) sharing one toxicity-only Firth fit,
#' returning the discrete recommendations and (if want_ci) the delta-method 95%
#' CI for the continuous MTD (for the candidate-set enrichment -- the UI tab
#' that consumed this was removed 2026-07-28; want_ci defaults off so the app
#' no longer pays for it, but the machinery is kept for anyone calling this
#' directly, or for a future tab).
mtd_model_based <- function(tr, x_doses, Gamma, theta_init_tox = c(-5, 1),
                            want_ci = TRUE) {
  out <- list(prob = NA_integer_, direct = NA_integer_,
              ci_lo = NA_real_, ci_hi = NA_real_, cont = NA_real_,
              candidates = integer(0))
  if (tr$dose1_elim_early) return(out)
  n_s1 <- tr$n1_s1 + tr$n2_s1 + tr$n3_s1
  fit  <- fit_toxicity_firth(x_doses, n_s1, tr$n3_s1, start = theta_init_tox)
  if (!isTRUE(fit$exists)) return(out)

  pi3_hat <- plogis(fit$theta3 + fit$theta4 * x_doses)
  cand    <- which(!tr$eliminated_s1)
  if (length(cand) == 0) return(out)

  mtd_cont     <- (log(Gamma / (1 - Gamma)) - fit$theta3) / fit$theta4
  out$prob     <- cand[which.min(abs(pi3_hat[cand] - Gamma))]
  out$direct   <- cand[which.min(abs(x_doses[cand] - mtd_cont))]
  out$cont     <- mtd_cont

  if (want_ci && !is.null(fit$vcov)) {
    grad <- c(-1 / fit$theta4,
              -(log(Gamma / (1 - Gamma)) - fit$theta3) / fit$theta4^2)
    v    <- as.numeric(t(grad) %*% fit$vcov %*% grad)
    if (is.finite(v) && v > 0) {
      se <- sqrt(v)
      out$ci_lo <- mtd_cont - 1.96 * se
      out$ci_hi <- mtd_cont + 1.96 * se
      out$candidates <- cand[x_doses[cand] >= out$ci_lo & x_doses[cand] <= out$ci_hi]
    }
  }
  out
}

# ---- OBD rules (combined Stage 1 + 2 data, restricted to admissible set A) ----

obd_empirical <- function(tr, A) {
  if (length(A) == 0) return(NA_integer_)
  n_comb <- tr$n1 + tr$n2 + tr$n3
  A[which.max(n_comb[A])]
}

obd_model_assisted <- function(tr, A, psi) {
  if (length(A) == 0) return(NA_integer_)
  util <- vapply(A, function(j) posterior_utility(tr$n1, tr$n2, tr$n3, j, psi), numeric(1))
  A[which.max(util)]
}

#' Model-based OBD rules (prob + direct) sharing one full 4-parameter FMLE fit;
#' returns discrete recommendations and (if want_ci) the delta-method 95% CI
#' for the continuous OBD plus the admissible candidate set inside that CI.
#'
#' The CI's gradient is 8 extra get_target_doses() calls (finite-difference
#' over 4 parameters), each of which numerically re-solves for OBD -- on top
#' of the optimHess() 4x4 Hessian needed for its covariance. That's real cost
#' per Monte Carlo replicate for a metric the UI no longer shows (the
#' "Candidate-set coverage" tab was removed 2026-07-28), so want_ci defaults
#' off; the point-estimate rules (out$prob, out$direct) never needed it.
obd_model_based <- function(tr, A, x_doses, model, Gamma, Delta, theta_init,
                            want_ci = TRUE) {
  out <- list(prob = NA_integer_, direct = NA_integer_,
              ci_lo = NA_real_, ci_hi = NA_real_, cont = NA_real_,
              candidates = integer(0))
  if (length(A) == 0) return(out)

  fit <- fit_design_fmle(x_doses, tr$n1, tr$n2, tr$n3, model = model,
                         theta_init = theta_init, Gamma = Gamma, Delta = Delta,
                         degenerate_check = TRUE, want_vcov = want_ci)
  if (fit["exists"] != 1) return(out)

  th      <- as.numeric(fit[c("theta1", "theta2", "theta3", "theta4")])
  pi2_hat <- vapply(x_doses, function(x) cr_probs_model(th, x, model)[2], numeric(1))
  out$prob <- A[which.max(pi2_hat[A])]

  obd_cont <- unname(fit["OBD"])
  out$cont <- obd_cont
  if (!is.na(obd_cont)) out$direct <- A[which.min(abs(x_doses[A] - obd_cont))]

  V <- attr(fit, "vcov")
  if (want_ci && !is.null(V) && !is.na(obd_cont)) {
    eps  <- 1e-4
    grad <- vapply(seq_len(4), function(k) {
      tp <- th; tm <- th; tp[k] <- tp[k] + eps; tm[k] <- tm[k] - eps
      op <- get_target_doses(tp, Gamma, Delta, model = model)["OBD"]
      om <- get_target_doses(tm, Gamma, Delta, model = model)["OBD"]
      (op - om) / (2 * eps)
    }, numeric(1))
    v <- as.numeric(t(grad) %*% V %*% grad)
    if (is.finite(v) && v > 0) {
      se <- sqrt(v)
      out$ci_lo <- obd_cont - 1.96 * se
      out$ci_hi <- obd_cont + 1.96 * se
      out$candidates <- A[x_doses[A] >= out$ci_lo & x_doses[A] <= out$ci_hi]
    }
  }
  out
}

#' Apply all 8 decision rules to one trial. Returns a flat named numeric vector
#' of dose recommendations (NA = "None") plus the model-based continuous CIs and
#' true-target-in-CI coverage flags (enrichment).
#'
#' want_ci defaults FALSE: the CIs/coverage flags fed only the "Candidate-set
#' coverage" tab, which was removed from the UI 2026-07-28. Skipping them saves
#' real compute (see obd_model_based) on every Monte Carlo replicate of what
#' the app already calls its slowest step; pass want_ci = TRUE to recompute
#' them (e.g. for standalone analysis or a future tab).
apply_decision_rules <- function(tr, x_doses, model, Gamma, Delta, psi, CT, CN,
                                 theta_init, true_mtd_cont = NA_real_,
                                 true_obd_cont = NA_real_, want_ci = FALSE) {
  A       <- compute_admissible_set(tr$n1, tr$n2, tr$n3, tr$eliminated,
                                    Gamma, Delta, CT, CN)
  mtd_mb  <- mtd_model_based(tr, x_doses, Gamma,
                             theta_init_tox = theta_init[3:4], want_ci = want_ci)
  obd_mb  <- obd_model_based(tr, A, x_doses, model, Gamma, Delta, theta_init,
                             want_ci = want_ci)

  cover <- function(ci_lo, ci_hi, truth) {
    if (is.na(ci_lo) || is.na(ci_hi) || is.na(truth)) return(NA_real_)
    as.numeric(truth >= ci_lo && truth <= ci_hi)
  }

  c(MTD_Empirical     = mtd_empirical(tr),
    MTD_ModelAssisted = mtd_model_assisted(tr, Gamma),
    MTD_ModelProb     = mtd_mb$prob,
    MTD_ModelDirect   = mtd_mb$direct,
    OBD_Empirical     = obd_empirical(tr, A),
    OBD_ModelAssisted = obd_model_assisted(tr, A, psi),
    OBD_ModelProb     = obd_mb$prob,
    OBD_ModelDirect   = obd_mb$direct,
    MTD_CI_lo         = mtd_mb$ci_lo,  MTD_CI_hi = mtd_mb$ci_hi,
    OBD_CI_lo         = obd_mb$ci_lo,  OBD_CI_hi = obd_mb$ci_hi,
    MTD_cover         = cover(mtd_mb$ci_lo, mtd_mb$ci_hi, true_mtd_cont),
    OBD_cover         = cover(obd_mb$ci_lo, obd_mb$ci_hi, true_obd_cont))
}


# =============================================================================
# SECTION U7 — Monte Carlo drivers
# =============================================================================
# Exports needed on parallel workers (dose_sim_v2.R + this file's functions).
.uboin_exports <- c(
  # dose_sim_v2.R
  "resolve_model", "CR_MODELS", "F_tox", "f_tox", "get_target_doses",
  "estimate_fmle", "neg_penalized_ll", "calc_firth_penalty", "fit_eff_optim",
  "passes_filter",
  # uboin3_sim.R
  "cr_probs_model", "boin_boundaries", "prob_tox_exceeds", "prob_neutral_exceeds",
  "posterior_utility", "compute_elimination", "compute_admissible_set",
  "weighted_pava", "combined_data_degenerate", "fit_design_fmle",
  "calc_firth_penalty_tox", "penalized_ll_tox", "fit_toxicity_firth",
  "run_uboin3_trial", "mtd_empirical", "mtd_model_assisted", "mtd_model_based",
  "obd_empirical", "obd_model_assisted", "obd_model_based", "apply_decision_rules",
  ".design_row"
)

#' Internal: open a parallel backend, or return NULL to run sequentially.
.open_backend <- function(n_cores) {
  cores <- if (is.null(n_cores)) default_worker_cores() else n_cores
  if (cores <= 1) return(NULL)
  cl <- makeCluster(cores); registerDoParallel(cl); cl
}

#' Fit summary row (exists, theta, targets, outcome totals, n_total) for a
#' completed design given its per-dose counts.
.design_row <- function(x_k, n1, n2, n3, model, theta_init, Gamma, Delta) {
  fit <- fit_design_fmle(x_k, n1, n2, n3, model = model, theta_init = theta_init,
                         Gamma = Gamma, Delta = Delta, degenerate_check = FALSE)
  c(fit,
    Neutral = sum(n1), Success = sum(n2), Toxic = sum(n3),
    n_total = sum(n1 + n2 + n3))
}

#' Study 1 — D-LORD vs U-BOIN3 head-to-head.
#'
#' D-LORD data are PRE-GENERATED with pregenerate_datasets() (shared engine,
#' reproducible independent of workers). U-BOIN3 is adaptive so each replicate
#' runs from a per-replicate seed (pregenerate_uboin3_seeds()).
#'
#' @param progress_callback Optional function(n_done); called after every
#'   `progress_chunk` replicates complete, in EACH of the D-LORD and U-BOIN3
#'   arms (so up to 2*ceiling(N_sim/progress_chunk) calls total), so a caller
#'   can drive a progress bar smoothly. Runs on the master process between
#'   chunks, never on a %dopar% worker.
#' @param progress_chunk    Replicates per chunk for progress_callback
#'   (default 100).
#' @return list(dlord, uboin [data.frames of per-rep rows], dlord_alloc,
#'         uboin_alloc [count matrices], dlord_x, uboin_x, meta)
run_headtohead <- function(theta_true, model = "M1",
                           x_doses = 1:5, dlord_x = NULL, dlord_n = NULL,
                           N_total = 60, N_sim = 1000,
                           Gamma = 0.2, Delta = 0.2, psi = c(40, 100, 0),
                           cohort_size = 3, s1 = 15, s2 = 24, CT = 0.95, CN = 0.90,
                           x_L = -1.20, master_seed = 1234, n_cores = NULL,
                           progress_callback = NULL, progress_chunk = 100) {

  # --- D-LORD design: solve via GET unless a fixed design is supplied ---
  if (is.null(dlord_x) || is.null(dlord_n)) {
    dl <- solve_dlord(theta_true, x_L = x_L, Gamma = Gamma, model = model)
    dlord_x <- dl$x
    n_raw   <- round(N_total * dl$rho)
    n_raw[length(n_raw)] <- N_total - sum(n_raw[-length(n_raw)])
    dlord_n <- n_raw
  }
  rho_dlord <- dlord_n / sum(dlord_n)

  bd <- boin_boundaries(Gamma)

  # --- D-LORD: pre-generated shared datasets ---
  dlord_data <- pregenerate_datasets(N_sim, n_sizes = N_total, x_k = dlord_x,
                                     rho_k = rho_dlord, theta_true = theta_true,
                                     model = model, seed = master_seed)[[1]]

  # --- U-BOIN3: per-replicate seeds ---
  uboin_seeds <- pregenerate_uboin3_seeds(N_sim, master_seed)

  cl <- .open_backend(n_cores); on.exit(if (!is.null(cl)) stopCluster(cl), add = TRUE)
  `%do_or_dopar%` <- if (is.null(cl)) foreach::`%do%` else foreach::`%dopar%`

  # Rebind the engine into a compact environment (see .pack_for_workers) so the
  # per-call broadcast carries the engine rather than the whole Shiny app
  # environment. foreach then only has to discover the entry points named in
  # the loop bodies below — .design_row and run_uboin3_trial — because their
  # dependencies close over the packed environment.
  list2env(mget(.uboin_exports, envir = .pack_for_workers(.uboin_exports, environment())),
           envir = environment())

  # Both loops below are chunked so progress_callback can fire every
  # progress_chunk replicates instead of only once per arm; the backend
  # stays open and each chunk still dispatches across all workers.
  message(sprintf("[Head-to-head | %s] D-LORD %d reps (pre-generated data)",
                  model, N_sim))
  dl_starts  <- seq(1, length(dlord_data), by = progress_chunk)
  dl_chunks  <- vector("list", length(dl_starts))
  for (ci in seq_along(dl_starts)) {
    lo <- dl_starts[ci]; hi <- min(lo + progress_chunk - 1, length(dlord_data))
    dl_chunks[[ci]] <- foreach(d = dlord_data[lo:hi], .combine = rbind,
                               .packages = "stats") %do_or_dopar% {
      .design_row(d$x, d$n1, d$n2, d$n3, model, theta_true, Gamma, Delta)
    }
    if (!is.null(progress_callback)) progress_callback(hi - lo + 1)
  }
  dl_mat <- do.call(rbind, dl_chunks)

  message(sprintf("[Head-to-head | %s] U-BOIN3 %d reps (adaptive, seeded)",
                  model, N_sim))
  ub_starts <- seq(1, length(uboin_seeds), by = progress_chunk)
  ub_chunks <- vector("list", length(ub_starts))
  for (ci in seq_along(ub_starts)) {
    lo <- ub_starts[ci]; hi <- min(lo + progress_chunk - 1, length(uboin_seeds))
    ub_chunks[[ci]] <- foreach(sd = uboin_seeds[lo:hi],
                               .packages = "stats") %do_or_dopar% {
      tr <- run_uboin3_trial(theta_true, x_doses, model = model,
                             Gamma = Gamma, Delta = Delta, psi = psi,
                             cohort_size = cohort_size, s1 = s1, s2 = s2,
                             N_total = N_total, CT = CT, CN = CN,
                             lambda_e = bd$lambda_e, lambda_d = bd$lambda_d,
                             rng_seed = sd)
      row <- .design_row(x_doses, tr$n1, tr$n2, tr$n3, model, theta_true, Gamma, Delta)
      list(row = row, alloc = tr$n1 + tr$n2 + tr$n3)
    }
    if (!is.null(progress_callback)) progress_callback(hi - lo + 1)
  }
  ub_list <- do.call(c, ub_chunks)

  dlord_df    <- as.data.frame(dl_mat); rownames(dlord_df) <- NULL
  uboin_df    <- as.data.frame(do.call(rbind, lapply(ub_list, `[[`, "row")))
  rownames(uboin_df) <- NULL
  uboin_alloc <- do.call(rbind, lapply(ub_list, `[[`, "alloc"))
  dlord_alloc <- t(vapply(dlord_data, function(d) d$n1 + d$n2 + d$n3,
                          numeric(length(dlord_x))))

  list(dlord = dlord_df, uboin = uboin_df,
       dlord_alloc = dlord_alloc, uboin_alloc = uboin_alloc,
       dlord_x = dlord_x, uboin_x = x_doses, dlord_n = dlord_n,
       meta = list(theta_true = theta_true, model = model, N_total = N_total,
                   N_sim = N_sim, Gamma = Gamma, Delta = Delta, psi = psi))
}

#' Study 2 — U-BOIN3 MTD/OBD decision-rule comparison.
#'
#' @param want_ci Compute the delta-method CI / candidate-set coverage columns
#'   (MTD_CI_lo/hi, OBD_CI_lo/hi, MTD_cover, OBD_cover)? Default FALSE -- the
#'   only UI consumer (the "Candidate-set coverage" tab) was removed
#'   2026-07-28, and the OBD CI in particular costs 8 extra get_target_doses()
#'   calls per replicate. When FALSE those columns are present but all NA.
#' @param progress_callback Optional function(n_done); called after every
#'   `progress_chunk` replicates complete, so a caller can drive a progress
#'   bar smoothly. Runs on the master process between chunks, never on a
#'   %dopar% worker.
#' @param progress_chunk    Replicates per chunk for progress_callback
#'   (default 100).
#' @return list(results [per-rep rule recommendations + CI cols], x_doses,
#'         true_mtd_dose, true_obd_dose, meta)
run_decision_rules <- function(theta_true, model = "M1", x_doses = 1:5,
                               N_total = 60, N_sim = 1000,
                               Gamma = 0.2, Delta = 0.2, psi = c(40, 100, 0),
                               cohort_size = 3, s1 = 15, s2 = 24,
                               CT = 0.95, CN = 0.90,
                               true_mtd_dose = NA_integer_,
                               true_obd_dose = NA_integer_,
                               master_seed = 1234, n_cores = NULL,
                               want_ci = FALSE,
                               progress_callback = NULL, progress_chunk = 100) {
  bd    <- boin_boundaries(Gamma)
  seeds <- pregenerate_uboin3_seeds(N_sim, master_seed)

  true_targets  <- get_target_doses(theta_true, Gamma, Delta, model = model)
  true_mtd_cont <- unname(true_targets["MTD"])
  true_obd_cont <- unname(true_targets["OBD"])

  cl <- .open_backend(n_cores); on.exit(if (!is.null(cl)) stopCluster(cl), add = TRUE)
  `%do_or_dopar%` <- if (is.null(cl)) foreach::`%do%` else foreach::`%dopar%`

  # Compact the worker payload — see .pack_for_workers() and run_headtohead().
  list2env(mget(.uboin_exports, envir = .pack_for_workers(.uboin_exports, environment())),
           envir = environment())

  message(sprintf("[Decision rules | %s] %d reps (adaptive, seeded)", model, N_sim))
  # Chunked so progress_callback can fire every progress_chunk replicates
  # instead of only once for the whole study; the backend stays open and
  # each chunk still dispatches across all workers.
  seed_starts <- seq(1, length(seeds), by = progress_chunk)
  res_chunks  <- vector("list", length(seed_starts))
  for (ci in seq_along(seed_starts)) {
    lo <- seed_starts[ci]; hi <- min(lo + progress_chunk - 1, length(seeds))
    res_chunks[[ci]] <- foreach(sd = seeds[lo:hi], .combine = rbind,
                                .packages = "stats") %do_or_dopar% {
      tr <- run_uboin3_trial(theta_true, x_doses, model = model,
                             Gamma = Gamma, Delta = Delta, psi = psi,
                             cohort_size = cohort_size, s1 = s1, s2 = s2,
                             N_total = N_total, CT = CT, CN = CN,
                             lambda_e = bd$lambda_e, lambda_d = bd$lambda_d,
                             rng_seed = sd)
      apply_decision_rules(tr, x_doses, model, Gamma, Delta, psi, CT, CN,
                           theta_init = theta_true,
                           true_mtd_cont = true_mtd_cont,
                           true_obd_cont = true_obd_cont,
                           want_ci = want_ci)
    }
    if (!is.null(progress_callback)) progress_callback(hi - lo + 1)
  }
  res <- do.call(rbind, res_chunks)
  res <- as.data.frame(res); rownames(res) <- NULL

  list(results = res, x_doses = x_doses,
       true_mtd_dose = true_mtd_dose, true_obd_dose = true_obd_dose,
       meta = list(theta_true = theta_true, model = model, N_sim = N_sim,
                   Gamma = Gamma, Delta = Delta,
                   true_mtd_cont = true_mtd_cont, true_obd_cont = true_obd_cont))
}


# =============================================================================
# SECTION U8 — OC + selection summaries
# =============================================================================

#' Operating-characteristics table for the head-to-head (paper Table 1 layout).
compute_headtohead_oc <- function(hh) {
  theta_true <- hh$meta$theta_true
  model      <- hh$meta$model
  Gamma      <- hh$meta$Gamma; Delta <- hh$meta$Delta
  tt         <- get_target_doses(theta_true, Gamma, Delta, model = model)
  true_all   <- setNames(c(theta_true, tt),
                         c(paste0("theta", 1:4), "MinED", "OBD", "MTD"))

  # rmse_theta() lives in dose_sim_v2.R (sourced first) so the Section 3.2
  # RMSE tab and this table share one implementation.
  target_oc <- function(df, par) {
    est   <- df[[par]][df$exists == 1]; est <- est[!is.na(est)]
    truth <- unname(true_all[par])
    if (length(est) < 2) return(c(RMSE = NA_real_, RelBias = NA_real_))
    bias <- mean(est) - truth
    c(RMSE = sqrt(bias^2 + var(est)), RelBias = abs(bias) / abs(truth))
  }
  outc <- function(df, col) {
    p <- df[[col]] / df$n_total
    sprintf("%.3f (%.3f)", mean(p), sd(p))
  }
  col <- function(df) c(
    sprintf("%.3f", mean(df$exists)),
    sprintf("%.3f", rmse_theta(df, theta_true)["RMSE1"]),
    sprintf("%.3f", rmse_theta(df, theta_true)["RMSE2"]),
    sprintf("%.3f", target_oc(df, "MinED")["RMSE"]),
    sprintf("%.3f", target_oc(df, "OBD")["RMSE"]),
    sprintf("%.3f", target_oc(df, "MTD")["RMSE"]),
    sprintf("%.3f", target_oc(df, "MinED")["RelBias"]),
    sprintf("%.3f", target_oc(df, "OBD")["RelBias"]),
    sprintf("%.3f", target_oc(df, "MTD")["RelBias"]),
    outc(df, "Neutral"), outc(df, "Success"), outc(df, "Toxic")
  )
  data.frame(
    Metric = c("Pr(FMLE exists)", "RMSE1(theta)", "RMSE2(theta)",
               "RMSE(MED)", "RMSE(OBD)", "RMSE(MTD)",
               "RelBias(MED)", "RelBias(OBD)", "RelBias(MTD)",
               "Neutral %: Mean(SD)", "Success %: Mean(SD)", "Toxic %: Mean(SD)"),
    `D-LORD`  = col(hh$dlord),
    `U-BOIN3` = col(hh$uboin),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

#' Selection-percentage summary for one target ("MTD" or "OBD") across the 4 rules.
summarize_selection <- function(res, target, x_doses,
                                true_dose = NA_integer_) {
  rule_keys   <- c("Empirical", "ModelAssisted", "ModelProb", "ModelDirect")
  rule_labs   <- c(Empirical = "Empirical Mode", ModelAssisted = "Model-Assisted",
                   ModelProb = "Model-Based Prob", ModelDirect = "Model-Based")
  rule_order  <- unname(rule_labs)
  # Decision rules recommend dose LEVEL INDICES (1..J), so categories are the
  # level indices, not the (possibly non-integer) dose VALUES. Works whether the
  # grid is 1:5 (paper) or arbitrary values from the Doses tab.
  dose_levels <- c(as.character(seq_along(x_doses)), "None")

  cols <- paste0(target, "_", rule_keys)
  df   <- res[cols]; names(df) <- rule_labs[rule_keys]
  df |>
    pivot_longer(everything(), names_to = "Rule", values_to = "dose") |>
    mutate(dose_label = ifelse(is.na(dose), "None", as.character(dose)),
           dose_label = factor(dose_label, levels = dose_levels),
           Rule       = factor(Rule, levels = rule_order)) |>
    count(Rule, dose_label, .drop = FALSE) |>
    group_by(Rule) |>
    mutate(pct = 100 * n / sum(n)) |>
    ungroup() |>
    mutate(Target = target)
}

#' Wide selection table (rows = rules, cols = doses + None); true dose flagged.
#' Columns are labeled by dose VALUE, not level index -- summarize_selection()
#' tracks recommendations by index internally (dose_levels), but "2.500" reads
#' far better than "4" once the ladder isn't the paper's plain 1:5.
selection_table <- function(res, target, x_doses, true_dose = NA_integer_) {
  value_labels <- sprintf("%.3f", x_doses)
  dose_levels  <- c(value_labels, "None")
  rule_order   <- c("Empirical Mode", "Model-Assisted", "Model-Based Prob", "Model-Based")

  summ <- summarize_selection(res, target, x_doses, true_dose)
  levels(summ$dose_label) <- dose_levels   # index levels (1..J, "None") -> dose values

  wide <- summ |>
    select(Rule, dose_label, pct) |>
    pivot_wider(names_from = dose_label, values_from = pct) |>
    arrange(match(Rule, rule_order))
  # ensure every dose column present
  for (d in dose_levels) if (!d %in% names(wide)) wide[[d]] <- 0
  wide <- wide[c("Rule", dose_levels)]
  if (!is.na(true_dose) && true_dose %in% seq_along(x_doses)) {
    tl <- value_labels[true_dose]
    names(wide)[names(wide) == tl] <- paste0(tl, " (true)")
  }
  wide
}


# =============================================================================
# SECTION U9 — Plotting
# =============================================================================

.alloc_summary <- function(alloc_mat, x_vals, design) {
  n_total <- rowSums(alloc_mat)
  prop    <- alloc_mat / n_total
  data.frame(dose   = factor(paste0("x=", round(x_vals, 2)),
                             levels = paste0("x=", round(x_vals, 2))),
             Mean   = colMeans(prop, na.rm = TRUE),
             SD     = apply(prop, 2, sd, na.rm = TRUE),
             Design = design)
}

#' Allocation bar plots (proportion, mean +/- SD), by design.
plot_allocation_compare <- function(hh) {
  alloc <- bind_rows(
    .alloc_summary(hh$dlord_alloc, hh$dlord_x, "D-LORD"),
    .alloc_summary(hh$uboin_alloc, hh$uboin_x, "U-BOIN3")
  )
  ggplot(alloc, aes(x = dose, y = Mean, fill = Design)) +
    geom_col(position = "dodge") +
    geom_errorbar(aes(ymin = pmax(0, Mean - SD), ymax = Mean + SD),
                  width = 0.2, position = position_dodge(0.9)) +
    facet_wrap(~ Design, scales = "free_x") +
    labs(title = "Allocation of Patients Across Doses",
         subtitle = "Proportion (Mean ± SD) across Monte Carlo simulations",
         x = "Dose (log-scale)", y = "Proportion of patients") +
    theme_bw() + theme(legend.position = "none")
}

#' Theta-estimate histograms, D-LORD vs U-BOIN3 (converged reps only).
plot_theta_compare <- function(hh) {
  theta_true <- hh$meta$theta_true
  res_all <- bind_rows(mutate(hh$dlord, Design = "D-LORD"),
                       mutate(hh$uboin, Design = "U-BOIN3")) |>
    filter(exists == 1) |>
    select(Design, starts_with("theta")) |>
    pivot_longer(starts_with("theta"), names_to = "parameter", values_to = "estimate") |>
    filter(is.finite(estimate))   # drop non-finite so stat_bin does not warn (warn=2)
  ggplot(res_all, aes(x = estimate, fill = Design)) +
    geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
    facet_grid(parameter ~ Design, scales = "free_x") +
    geom_vline(data = data.frame(parameter = paste0("theta", 1:4), true_val = theta_true),
               aes(xintercept = true_val), color = "red", linetype = "dashed") +
    labs(title = "FMLE Theta Estimates: D-LORD vs U-BOIN3",
         subtitle = "Converged simulations only | Red dashes = true values",
         x = "Estimate", y = "Count") +
    theme_bw() + theme(legend.position = "none")
}

#' Target-dose plug-in histograms, D-LORD vs U-BOIN3.
plot_targets_compare <- function(hh) {
  theta_true <- hh$meta$theta_true
  tt <- get_target_doses(theta_true, hh$meta$Gamma, hh$meta$Delta, model = hh$meta$model)
  res_all <- bind_rows(mutate(hh$dlord, Design = "D-LORD"),
                       mutate(hh$uboin, Design = "U-BOIN3")) |>
    filter(exists == 1) |>
    select(Design, MinED, OBD, MTD) |>
    pivot_longer(c(MinED, OBD, MTD), names_to = "parameter", values_to = "estimate") |>
    filter(is.finite(estimate))   # drop non-finite so stat_bin does not warn (warn=2)
  ggplot(res_all, aes(x = estimate, fill = Design)) +
    geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
    facet_grid(parameter ~ Design, scales = "free_x") +
    geom_vline(data = data.frame(parameter = c("MinED", "OBD", "MTD"),
                                 true_val = as.numeric(tt[c("MinED", "OBD", "MTD")])),
               aes(xintercept = true_val), color = "red", linetype = "dashed") +
    coord_cartesian(xlim = c(-5, 12)) +
    labs(title = "Target-Dose Plug-in Estimates: D-LORD vs U-BOIN3",
         subtitle = "Converged simulations only | Red dashes = true values",
         x = "Log-Dose Estimate", y = "Count") +
    theme_bw() + theme(legend.position = "none")
}

#' Stacked outcome-proportion bars, head-to-head.
plot_outcome_compare <- function(hh) {
  outcome <- bind_rows(mutate(hh$dlord, Design = "D-LORD"),
                       mutate(hh$uboin, Design = "U-BOIN3")) |>
    transmute(Design,
              Neutral = Neutral / n_total,
              Success = Success / n_total,
              Toxic   = Toxic   / n_total) |>
    pivot_longer(c(Neutral, Success, Toxic), names_to = "Outcome", values_to = "prop") |>
    group_by(Design, Outcome) |>
    summarise(Mean = mean(prop), .groups = "drop") |>
    mutate(Outcome = factor(Outcome, levels = c("Neutral", "Success", "Toxic")))
  ggplot(outcome, aes(x = Design, y = Mean, fill = Outcome)) +
    geom_col(position = "stack") +
    geom_text(aes(label = sprintf("%.1f%%", 100 * Mean)),
              position = position_stack(vjust = 0.5), size = 3.5) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
    labs(title = "Neutral / Success / Toxic Outcome Proportions",
         subtitle = "Head-to-head: D-LORD vs U-BOIN3",
         x = NULL, y = "Proportion of patients") +
    theme_bw()
}

#' 2-facet MTD/OBD selection panel (Vida Figs 11 & 13).
plot_selection_panel <- function(dr) {
  x_doses <- dr$x_doses
  mtd <- summarize_selection(dr$results, "MTD", x_doses, dr$true_mtd_dose)
  obd <- summarize_selection(dr$results, "OBD", x_doses, dr$true_obd_dose)
  sel <- bind_rows(mtd, obd) |>
    mutate(Target = factor(Target, levels = c("MTD", "OBD")))

  # dose_label starts index-based (1..J, "None"); relabel to dose VALUES so
  # this plot agrees with the MTD/OBD selection tables (selection_table()).
  value_labels <- sprintf("%.3f", x_doses)
  lvls <- c(value_labels, "None")
  levels(sel$dose_label) <- lvls

  true_df <- tibble(
    Target = factor(c("MTD", "OBD"), levels = c("MTD", "OBD")),
    dose_label = c(if (is.na(dr$true_mtd_dose)) "None" else value_labels[dr$true_mtd_dose],
                   if (is.na(dr$true_obd_dose)) "None" else value_labels[dr$true_obd_dose])
  ) |>
    mutate(dose_label = factor(dose_label, levels = lvls))

  dodge <- 0.8
  ggplot(sel, aes(x = dose_label, y = pct, fill = Rule)) +
    geom_col(position = position_dodge(width = dodge), width = 0.75) +
    geom_text(aes(label = sprintf("%.0f", pct)),
              position = position_dodge(width = dodge), vjust = -0.3, size = 2.4) +
    geom_vline(data = true_df, aes(xintercept = as.numeric(dose_label)),
               color = "red", linetype = "dashed") +
    facet_wrap(~ Target, nrow = 2, scales = "free_y",
               labeller = as_labeller(c(MTD = "MTD selection probability (%)",
                                        OBD = "OBD selection probability (%)"))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_fill_brewer(palette = "Set2") +
    labs(title = "U-BOIN3: MTD & OBD Recommendation by Decision Rule",
         subtitle = sprintf("%s | %d simulations | red dashed = true dose (arrow = None)",
                            resolve_model(dr$meta$model)$label, dr$meta$N_sim),
         x = "Recommended dose", y = "Selection probability (%)",
         fill = "Decision rule") +
    theme_bw() + theme(legend.position = "bottom",
                       strip.text = element_text(face = "bold"))
}


# =============================================================================
# SECTION U10 — Standalone example (not run when sourced)
# =============================================================================
if (FALSE) {
  source("dose_sim_v2.R")
  source("uboin3_sim.R")

  sc <- resolve_scenario("A")

  hh <- run_headtohead(sc$theta, model = "M1", x_doses = sc$x_doses,
                       N_sim = 200, master_seed = 1234, n_cores = NULL)
  print(compute_headtohead_oc(hh))
  print(plot_allocation_compare(hh))

  dr <- run_decision_rules(sc$theta, model = "M1", x_doses = sc$x_doses,
                           N_sim = 200, true_mtd_dose = sc$true_mtd_dose,
                           true_obd_dose = sc$true_obd_dose, master_seed = 1234)
  print(selection_table(dr$results, "MTD", dr$x_doses, dr$true_mtd_dose))
  print(selection_table(dr$results, "OBD", dr$x_doses, dr$true_obd_dose))
  print(plot_selection_panel(dr))
}
