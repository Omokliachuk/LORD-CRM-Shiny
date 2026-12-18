# =============================================================================
# robustness.R — design parameters vs. the truth
# =============================================================================
# dose_sim_v2.R builds designs and fits the four contingent-response models.
# This file holds what a robustness study adds: a description of the mechanism
# that actually GENERATES the data, which need not be one of those models, and
# the target doses it implies.
#
# Sourced after dose_sim_v2.R; uses its CR_MODELS and F_tox. Nothing here draws
# random numbers: all RNG stays in pregenerate_datasets().
# =============================================================================

#' Describe a data-generating mechanism
#'
#' The truth is the pi(x) it produces:
#'   z1 = theta1 + theta2 x  (+ kappa x^2)
#'   z2 = theta3 + theta4 x  (+ upsilon x^2)
#'   P(efficacy | no toxicity) = p_max * G(z1),  G from `model`
#'   P(toxicity)               = F_link(z2)
#' With kappa = upsilon = 0, p_max = 1 and a logit toxicity link this is exactly
#' the contingent-response model `model` at `theta`, and `in_class` is TRUE.
#'
#' @param theta    Numeric(4) true (theta1, theta2, theta3, theta4)
#' @param model    Efficacy link of the truth: "M1".."M4"
#' @param kappa    Quadratic term in the efficacy predictor
#' @param upsilon  Quadratic term in the toxicity predictor
#' @param p_max    Efficacy plateau, in (0, 1]
#' @param tox_link True toxicity link; the working models always assume "logit"
#' @return object of class "cr_truth"; its probs(x) gives an n x 3 matrix
#'         (pi1 neutral, pi2 success, pi3 toxicity)
make_truth <- function(theta, model = "M1", kappa = 0, upsilon = 0, p_max = 1,
                       tox_link = c("logit", "probit", "cloglog")) {
  tox_link <- match.arg(tox_link)
  if (!is.numeric(theta) || length(theta) != 4 || !all(is.finite(theta)))
    stop("theta must be four finite numbers.")
  # resolve_model() falls back to M1 on an unknown key. For the truth that
  # would silently simulate the wrong study, so refuse instead.
  if (!is.character(model) || length(model) != 1 || !model %in% names(CR_MODELS))
    stop("model of the truth must be one of: ",
         paste(names(CR_MODELS), collapse = ", "), ".")
  if (!isTRUE(is.finite(kappa)) || !isTRUE(is.finite(upsilon)))
    stop("kappa and upsilon must be finite numbers.")
  if (!isTRUE(p_max > 0 && p_max <= 1))
    stop("p_max must lie in (0, 1].")

  theta <- unname(as.numeric(theta))
  G_fun <- CR_MODELS[[model]]$G
  F_fun <- switch(tox_link,
                  logit   = F_tox,
                  probit  = stats::pnorm,
                  cloglog = CR_MODELS[["M4"]]$G)
  force(kappa); force(upsilon); force(p_max)

  # Same operations in the same order as generate_data() for an in-class truth,
  # so the two give bit-identical probabilities and therefore identical data.
  # The misspecification terms are added only when non-zero for that reason.
  probs <- function(x) {
    z1 <- theta[1] + theta[2] * x
    z2 <- theta[3] + theta[4] * x
    if (kappa   != 0) z1 <- z1 + kappa   * x^2
    if (upsilon != 0) z2 <- z2 + upsilon * x^2
    G <- G_fun(z1)
    if (p_max != 1) G <- p_max * G
    H <- F_fun(z2)
    cbind(pi1 = (1 - G) * (1 - H), pi2 = G * (1 - H), pi3 = H)
  }

  structure(
    list(theta = theta, model = model, kappa = kappa, upsilon = upsilon,
         p_max = p_max, tox_link = tox_link,
         in_class = kappa == 0 && upsilon == 0 && p_max == 1 &&
                    tox_link == "logit",
         probs = probs),
    class = "cr_truth")
}

#' Smallest x at which f falls from positive to non-positive, or NA
.first_crossing <- function(f, grid) {
  v <- f(grid)
  i <- which(v[-length(v)] > 0 & v[-1] <= 0)[1]
  if (is.na(i)) return(NA_real_)
  if (v[i + 1] == 0) return(grid[i + 1])
  stats::uniroot(f, c(grid[i], grid[i + 1]), tol = 1e-10)$root
}

#' True target doses of any mechanism, from its pi(x) curves
#'
#'   MinED  smallest dose at which pi1 falls to Delta
#'   MTD    smallest dose at which pi3 rises to Gamma
#'   OBD    argmax of pi2
#' "Smallest" matters only for non-monotone truths (quadratic terms).
#'
#' get_target_doses() does the same for the four working models from their
#' formulae. It stays the plug-in estimator; its default uniroot() tolerance
#' means the two agree to about 1e-4, not to machine precision.
#'
#' @return named numeric(3) c(MinED, OBD, MTD); NA for a target that has no
#'         solution inside [lower, upper]
targets_from_truth <- function(truth, Gamma = 0.2, Delta = 0.2,
                               lower = -15, upper = 20) {
  grid <- seq(lower, upper, length.out = 2001)
  pi_k <- function(x, k) unname(truth$probs(x)[, k])

  mined <- .first_crossing(function(x) pi_k(x, "pi1") - Delta, grid)
  mtd   <- .first_crossing(function(x) Gamma - pi_k(x, "pi3"), grid)

  p2  <- pi_k(grid, "pi2")
  i   <- which.max(p2)
  obd <- if (length(i) != 1 || i == 1L || i == length(grid) || p2[i] <= 0) {
    NA_real_                              # no interior maximum in the range
  } else {
    stats::optimize(function(x) pi_k(x, "pi2"), c(grid[i - 1], grid[i + 1]),
                    maximum = TRUE, tol = 1e-10)$maximum
  }

  c(MinED = mined, OBD = obd, MTD = mtd)
}
