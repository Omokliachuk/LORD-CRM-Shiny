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
  # A model entry (list with G, e.g. M3_SMOOTH) is taken as it stands.
  entry <- if (is.list(model) && is.function(model$G)) model
  if (is.null(entry) &&
      (!is.character(model) || length(model) != 1 || !model %in% names(CR_MODELS)))
    stop("model of the truth must be one of: ",
         paste(names(CR_MODELS), collapse = ", "), ".")
  if (!isTRUE(is.finite(kappa)) || !isTRUE(is.finite(upsilon)))
    stop("kappa and upsilon must be finite numbers.")
  if (!isTRUE(p_max > 0 && p_max <= 1))
    stop("p_max must lie in (0, 1].")

  theta <- unname(as.numeric(theta))
  G_fun <- if (is.null(entry)) CR_MODELS[[model]]$G else entry$G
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


# =============================================================================
# Analytic efficiency and safety of a design built at the wrong theta
# =============================================================================
# No simulation here: these are properties of the design and the true theta.
# They use solve_dlord() and dlord_logdet() from dose_sim_v2.R.

# A design dose counts as above the MTD only beyond this margin: the solver's
# top dose sits on the nominal MTD up to rounding.
.MTD_EPS <- 1e-6

#' D-efficiency of a design when theta_true holds
#'
#'   eff = (|M(design, theta_true)| / |M(oracle, theta_true)|)^(1/4)
#'
#' where the oracle is the D-LORD solved at theta_true. A design that doses
#' above the true MTD can reach eff > 1, because it is not bound by the
#' restriction the oracle obeys. eff_in_range removes that advantage: the doses
#' above the true MTD are dropped and the weights of the rest renormalised.
#' It therefore falls in one step as a dose crosses the true MTD.
#' eff_capped instead moves those doses down to the true MTD and keeps their
#' weights: it is continuous in theta_true. Which of the two a paper reports is
#' the authors' choice.
#'
#' @param design list(x, rho)
#' @return list(eff, eff_in_range, eff_capped, oracle). eff_in_range is 0 when a
#'   single dose is left (singular information) and NA when none is.
d_efficiency <- function(design, theta_true, x_L, Gamma = 0.2, model = "M1",
                         oracle = NULL, x_U = Inf) {
  if (is.null(oracle))
    oracle <- solve_dlord(theta_true, x_L, Gamma, model, x_U = x_U)
  eff_of <- function(x, rho) {
    exp((dlord_logdet(x, rho, theta_true, model) - oracle$logdet) / 4)
  }

  top  <- min(oracle$mtd, x_U, oracle$upper)           # XR = [x_L, top]
  keep <- design$x >= x_L - .MTD_EPS & design$x <= top + .MTD_EPS
  in_range <- if (!any(keep)) {
    NA_real_
  } else if (sum(keep) < 2) {
    0
  } else {
    eff_of(design$x[keep], design$rho[keep] / sum(design$rho[keep]))
  }

  capped_x <- pmin(design$x, top)
  capped <- if (length(unique(capped_x)) < 2) 0 else eff_of(capped_x, design$rho)

  list(eff = eff_of(design$x, design$rho), eff_in_range = in_range,
       eff_capped = capped, oracle = oracle)
}

#' Large-sample limit of the working-model fit
#'
#' The theta a fit of `model` converges to when trials follow `design` and the
#' data come from `truth`: maximum likelihood on the expected outcome
#' proportions. Efficacy and toxicity are fitted separately, as the likelihood
#' factorises.
#'
#' @param truth  "cr_truth" from make_truth()
#' @param design list(x, rho)
#' @return numeric(4)
working_limit <- function(truth, design, model = "M1") {
  m <- resolve_model(model)
  if (is.na(m$glm_link))
    stop("working_limit() is not available for the exponential link yet.")
  P <- unname(truth$probs(design$x))
  w <- design$rho
  x <- design$x
  # quasibinomial: same estimates as binomial, no complaint about fractions
  fit <- function(yes, no, link)
    unname(stats::coef(stats::glm(cbind(yes, no) ~ x,
                                  family = stats::quasibinomial(link),
                                  control = list(epsilon = 1e-12, maxit = 100))))
  c(fit(w * P[, 2], w * P[, 1], m$glm_link),
    fit(w * P[, 3], w * (P[, 1] + P[, 2]),
        if (is.null(m$tox)) "logit" else m$tox$link))
}

#' What a design does to patients under the true mechanism
#'
#' @param design list(x, rho)
#' @param truth  "cr_truth" from make_truth()
#' @param n      Trial size, for the expected number above the MTD
#' @return list(true_mtd, share_above, exp_tox, max_ptox, n_above). true_mtd is
#'   NA when toxicity does not cross Gamma inside the search range; share_above
#'   is then the allocation whose toxicity probability exceeds Gamma.
design_safety <- function(design, truth, Gamma = 0.2, n = NULL) {
  true_mtd <- targets_from_truth(truth, Gamma = Gamma)[["MTD"]]
  ptox     <- unname(truth$probs(design$x)[, "pi3"])
  above    <- if (is.na(true_mtd)) ptox > Gamma else
                design$x > true_mtd + .MTD_EPS
  share    <- sum(design$rho[above])
  list(true_mtd    = true_mtd,
       share_above = share,
       exp_tox     = sum(design$rho * ptox),
       max_ptox    = max(ptox),
       n_above     = if (is.null(n)) NULL else n * share)
}

#' Efficiency and safety as one component of the true theta moves
#'
#' The design is fixed at theta_nom. For each component j in `which` and each
#' entry of `pct`, the truth is theta_nom with theta_j multiplied by (1 + pct).
#' A truth for which no D-LORD exists (possible under M3) gives a row with NA
#' efficiencies.
#'
#' @return data.frame(param, pct, true_mtd, eff, eff_in_range, share_above,
#'   exp_tox, eff_capped)
deff_profile <- function(theta_nom, x_L, Gamma = 0.2, model = "M1",
                         pct = seq(-0.3, 0.3, by = 0.05), which = 1:4) {
  design <- solve_dlord(theta_nom, x_L, Gamma, model)
  grid   <- expand.grid(pct = pct, j = which)

  rows <- Map(function(p, j) {
    theta_t    <- theta_nom
    theta_t[j] <- theta_t[j] * (1 + p)
    safety <- design_safety(design, make_truth(theta_t, model), Gamma)
    eff <- tryCatch(
      d_efficiency(design, theta_t, x_L, Gamma, model),
      error = function(e) list(eff = NA_real_, eff_in_range = NA_real_,
                               eff_capped = NA_real_))
    data.frame(param = paste0("theta", j), pct = p,
               true_mtd = safety$true_mtd,
               eff = eff$eff, eff_in_range = eff$eff_in_range,
               share_above = safety$share_above, exp_tox = safety$exp_tox,
               eff_capped = eff$eff_capped)
  }, grid$pct, grid$j)

  do.call(rbind, rows)
}

#' One panel per theta component: efficiency against its relative error
#'
#' Points are filled red where the design puts patients above the true MTD.
plot_deff_profile <- function(df) {
  measures <- c(eff = "As designed",
                eff_capped = "Doses capped at the true MTD",
                eff_in_range = "Doses above the true MTD removed")
  long <- do.call(rbind, lapply(names(measures), function(m) {
    data.frame(param = df$param, pct = df$pct, measure = measures[[m]],
               value = df[[m]],
               unsafe = factor(df$share_above > 0, levels = c(FALSE, TRUE),
                               labels = c("No", "Yes")))
  }))
  long <- long[!is.na(long$value), ]

  ggplot(long, aes(x = pct, y = value)) +
    geom_line(aes(linetype = measure)) +
    geom_point(aes(colour = unsafe), size = 2) +
    facet_wrap(~ param) +
    scale_x_continuous(labels = function(v) sprintf("%+.0f%%", 100 * v)) +
    scale_colour_manual(values = c(No = "grey30", Yes = "#c0392b"),
                        drop = FALSE) +
    labs(x = "True value relative to nominal", y = "D-efficiency",
         linetype = NULL, colour = "Patients above true MTD") +
    theme_bw() +
    theme(legend.position = "bottom", legend.box = "vertical")
}


# =============================================================================
# Wiring helpers: which truth, what it is scored against, what to say about it
# =============================================================================
# The server calls these; they take plain values so they can be tested without
# a session.

#' The mechanism that generates the data for working model mk
#'
#' With differs = FALSE the other arguments are ignored: the truth is theta_nom
#' under mk, which is what the app simulated before there was a choice.
#' true_model = "SAME" means the truth uses whichever link is being fitted.
build_truth <- function(theta_nom, mk, differs = FALSE, theta_true = theta_nom,
                        true_model = "SAME", kappa = 0, upsilon = 0,
                        p_max = 1, tox_link = "logit") {
  if (!isTRUE(differs)) return(make_truth(theta_nom, mk))
  make_truth(theta_true,
             if (identical(true_model, "SAME")) mk else true_model,
             kappa = kappa, upsilon = upsilon, p_max = p_max,
             tox_link = tox_link)
}

#' What the estimates of working model mk are scored against
#'
#' @return list(theta, targets, true_targets, comparable). `targets` is always
#'   the true c(MinED, OBD, MTD). `true_targets` is what to hand compute_oc():
#'   NULL with the panel off, so that call stays exactly main's. `comparable`
#'   says whether the fitted theta and the true theta mean the same thing.
truth_reference <- function(truth, differs, theta_nom, mk, Gamma, Delta) {
  if (!isTRUE(differs)) {
    return(list(theta = theta_nom,
                targets = get_target_doses(theta_nom, Gamma, Delta, model = mk),
                true_targets = NULL, comparable = TRUE))
  }
  tt <- targets_from_truth(truth, Gamma = Gamma, Delta = Delta)
  list(theta = truth$theta, targets = tt, true_targets = tt,
       comparable = truth$in_class && identical(truth$model, mk))
}

# The paper's names for the three doses; the engine says MinED.
.target_names <- c(MinED = "MED", OBD = "OBD", MTD = "MTD")

#' NULL, or a message naming the true target doses that could not be solved
unsolved_targets_message <- function(targets, mk) {
  missing <- names(targets)[is.na(targets)]
  if (!length(missing)) return(NULL)
  sprintf(paste0("%s: true %s could not be solved between ln dose -15 and 20. ",
                 "Change the truth (CR Model tab)."),
          mk, paste(.target_names[missing], collapse = " and "))
}

#' One sentence on what a design does to patients under the truth
safety_note <- function(design, truth, Gamma = 0.2, n, label) {
  s <- design_safety(design, truth, Gamma = Gamma, n = n)
  mtd <- if (is.na(s$true_mtd)) "no true MTD in range" else
           sprintf("true MTD (%.2f)", s$true_mtd)
  sprintf(paste0("%s: under the true mechanism %.1f%% of patients (about %d of ",
                 "%d) are at doses above the %s; expected toxicity rate %.1f%%."),
          label, 100 * s$share_above, as.integer(round(s$n_above)),
          as.integer(n), mtd, 100 * s$exp_tox)
}

#' One line describing the truths of a run, for the report; NULL without any
#'
#' @param truths named list of "cr_truth", one per working model
describe_truth <- function(truths) {
  if (is.null(truths)) return(NULL)
  first <- truths[[1]]
  links <- vapply(truths, function(t) t$model, character(1))
  link  <- if (length(truths) > 1 && identical(unname(links), names(truths))) {
    "efficacy link: the fitted model's"
  } else paste("efficacy link", paste(unique(links), collapse = ", "))
  num <- function(x) paste(vapply(x, format, character(1)), collapse = ", ")
  paste0(c(
    sprintf("θ = (%s)", num(first$theta)),
    link,
    paste("toxicity link", first$tox_link),
    if (first$kappa != 0)   paste("κ =", format(first$kappa)),
    if (first$upsilon != 0) paste("υ =", format(first$upsilon)),
    if (first$p_max != 1)   paste("plateau p_max =", format(first$p_max))
  ), collapse = "; ")
}
