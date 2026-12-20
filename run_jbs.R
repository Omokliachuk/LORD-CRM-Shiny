# run_jbs.R — data for the draft of Sections 5-7, computed with the app's engine
# =============================================================================
# Writes the csv files that the draft's table and figure scripts read, under the
# draft's settings:
#   * every patient is randomised to a design dose (not fixed n_k)
#   * a trial is accepted if both slopes are positive and MED, OBD and MTD all
#     lie in [-8.176, 12.740] on the log-dose scale
#   * design doses stay in [x_L, min(x_U, MTD)]
# FMLE starts at theta0, as in the app. M3 is computed as in the draft, with the
# smoothed link M3_SMOOTH (JBS$m3_link <- "exact" gives the paper's formula,
# under which some truths of Section 6.1 have no D-optimal design).
#
#   Rscript run_jbs.R <output dir> [M1,M2,M4] [N_sim]
#
# M3 is left out by default: the paper and the draft use different exponential
# links, and which one the paper keeps is not decided.
# =============================================================================

JBS <- list(
  theta0 = c(0.855, 0.566, -5.768, 1.0),
  x_L    = -1.204,
  x_U    = 5.768,
  Gamma  = 0.2,
  Delta  = 0.2,
  window = c(-1.204, 5.768) + c(-1, 1) * (5.768 + 1.204),
  seed   = 12345,
  m3_link = "smooth"
)
JBS_NAMES <- c(M1 = "Logistic", M2 = "Probit", M3 = "Exponential",
               M4 = "NegExtreme")

# The engine's model for one of the study's labels
.jbs_model <- function(mk)
  if (identical(mk, "M3") && JBS$m3_link == "smooth") M3_SMOOTH else mk

.jbs_csv <- function(x, out, file) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(out, file)
  con  <- if (grepl("\\.gz$", file)) gzfile(path, "w") else path
  utils::write.csv(x, con, row.names = FALSE, quote = FALSE)
  if (inherits(con, "connection")) close(con)
}

.jbs_lord <- function(theta, model)
  solve_dlord(theta, JBS$x_L, JBS$Gamma, .jbs_model(model), x_U = JBS$x_U)

.jbs_data <- function(design, truth, n_sizes, N_sim, seed, stream = NULL)
  pregenerate_datasets(N_sim, n_sizes, design$x, design$rho, truth$theta,
                       model = truth$model, seed = seed, truth = truth,
                       allocation = "random", stream = stream)

.jbs_fit <- function(method, sim, design, model, n_cores)
  run_simulation(method, sim_data = sim, x_k = design$x,
                 theta_start = JBS$theta0, Gamma = JBS$Gamma, Delta = JBS$Delta,
                 stability_lim = Inf, window = JBS$window, n_cores = n_cores,
                 model = .jbs_model(model))

.jbs_estimates <- function(fit) {
  e <- fit[c(paste0("theta", 1:4), "MinED", "OBD", "MTD")]
  names(e)[1:4] <- c("a1", "b1", "a2", "b2")
  e
}

# -----------------------------------------------------------------------------
# Section 5 (and Table 1): the D-LORDs at theta0, MLE against FMLE
jbs_section5 <- function(out, models = c("M1", "M2", "M4"), N_sim = 5000,
                         n_sizes = c(30, 45, 60, 90), n_cores = NULL) {
  th  <- JBS$theta0
  xs  <- c(-1.204, -0.233, 0.916, 2.015, 2.996, 3.689, 4.382, 5.075, 5.768)
  lords <- setNames(lapply(models, .jbs_lord, theta = th), models)
  head_cols <- function(mk) data.frame(scenario = "A", model = mk)

  .jbs_csv(data.frame(dose = xs), out, "x_grid.csv")
  .jbs_csv(do.call(rbind, lapply(models, function(mk)
    cbind(head_cols(mk), theta1 = th[1], theta2 = th[2], theta3 = th[3],
          theta4 = th[4], description = JBS_NAMES[[mk]]))), out,
    "true_params.csv")
  .jbs_csv(do.call(rbind, lapply(models, function(mk)
    data.frame(scenario = "A", target = c("MinED", "OBD", "MTD"), model = mk,
               value = unname(get_target_doses(th, JBS$Gamma, JBS$Delta, .jbs_model(mk))),
               description = JBS_NAMES[[mk]]))), out, "target_doses.csv")
  .jbs_csv(do.call(rbind, lapply(models, function(mk) {
    d <- lords[[mk]]
    data.frame(scenario = "A", model = mk, x = d$x, w = d$rho, lb = JBS$x_L,
               ub = min(d$mtd, JBS$x_U), get_max = d$max_phi,
               description = JBS_NAMES[[mk]])
  })), out, "designs.csv")

  unif <- uniform_design(th, JBS$x_L, JBS$Gamma)
  eff  <- function(design, t)
    d_efficiency(design, th, JBS$x_L, JBS$Gamma, .jbs_model(t),
                 oracle = lords[[t]])$eff
  .jbs_csv(do.call(rbind, c(
    lapply(models, function(w) data.frame(design = w, true_model = models,
      efficiency = vapply(models, function(t) eff(lords[[w]], t), numeric(1)))),
    list(data.frame(design = "Uniform", true_model = models,
      efficiency = vapply(models, function(t) eff(unif, t), numeric(1))))
  )), out, "cross_efficiency_same_theta.csv")

  mle <- sep <- list()
  for (mk in models) {
    d   <- lords[[mk]]
    sim <- .jbs_data(d, make_truth(th, .jbs_model(mk)), n_sizes, N_sim, JBS$seed)
    for (method in c("MLE", "FMLE")) {
      fit <- .jbs_fit(method, sim, d, mk, n_cores)
      mle[[length(mle) + 1]] <- cbind(
        .jbs_estimates(fit), method = method, scenario = "A", model = mk,
        description = JBS_NAMES[[mk]], nsbj = paste0("n=", fit$n))
    }
    sep[[mk]] <- data.frame(
      separated = vapply(sim, function(ds) sum(vapply(ds, function(z)
        .is_separated(z$x, z$n1 + z$n2, z$n3) ||
          .is_separated(z$x, z$n1, z$n2), logical(1))), integer(1)),
      nsim = N_sim, scenario = "A", model = mk, description = JBS_NAMES[[mk]],
      nsbj = paste0("n=", n_sizes))
  }
  .jbs_csv(do.call(rbind, mle), out, "mle.csv")
  .jbs_csv(do.call(rbind, sep), out, "separation.csv")
  invisible(out)
}

# -----------------------------------------------------------------------------
# One block of trials for the robustness studies: the draft's columns, with the
# pi_* columns the TRUE probabilities at the estimated doses. All sample sizes
# come from one stream, so their trials share no draws; rows are ordered by
# sample size, then trial.
.jbs_trials <- function(design, truth, model, n_sizes, N_sim, seed, n_cores,
                        stream = NULL) {
  sim  <- .jbs_data(design, truth, n_sizes, N_sim, seed, stream)
  fit  <- .jbs_fit("FMLE", sim, design, model, n_cores)
  est  <- .jbs_estimates(fit)
  tt   <- targets_from_truth(truth, Gamma = JBS$Gamma, Delta = JBS$Delta)
  at   <- function(dose, k) {
    p <- rep(NA_real_, length(dose))
    i <- !is.na(dose)
    p[i] <- unname(truth$probs(dose[i])[, k])
    p
  }
  above <- design$x > tt[["MTD"]] + 1e-6
  sets  <- unlist(unname(sim), recursive = FALSE)
  stopifnot(identical(as.integer(fit$n),
                      rep(as.integer(n_sizes), each = N_sim)))
  cbind(sim = rep(seq_len(N_sim), length(n_sizes)), signif(cbind(
    est,
    n_tox       = vapply(sets, function(z) sum(z$n3), numeric(1)),
    n_above_mtd = vapply(sets, function(z)
                    sum((z$n1 + z$n2 + z$n3)[above]), numeric(1)),
    n_eff       = vapply(sets, function(z) sum(z$n2), numeric(1)),
    pi1_at_MinED = at(est$MinED, 1),
    pi2_at_OBD   = at(est$OBD, 2),
    pi3_at_MTD   = at(est$MTD, 3),
    pi2_max      = unname(truth$probs(tt[["OBD"]])[, 2])), 6))
}

# Section 6.1: the design is built at theta0, the truth is a corner of
# theta0 * (1 +/- delta)
jbs_grid <- function(delta) {
  s <- rbind(0, as.matrix(expand.grid(c(-1, 1), c(-1, 1), c(-1, 1), c(-1, 1))))
  th <- sweep(1 + delta * s, 2, JBS$theta0, "*")
  colnames(s)  <- paste0("s", 1:4)
  colnames(th) <- paste0("theta", 1:4)
  data.frame(id = seq_len(17), delta = delta, s, th, row.names = NULL)
}

jbs_param <- function(out, models = c("M1", "M2", "M4"),
                      deltas = c(0.1, 0.2, 0.3), ids = 1:17, delta_sim = 0.2,
                      n_sim_param = 60, N_sim = 5000, n_cores = NULL) {
  grid <- do.call(rbind, lapply(deltas, jbs_grid))
  .jbs_csv(grid, out, "robust_param_grid.csv")
  theta_of <- function(delta, id)
    unname(unlist(jbs_grid(delta)[id, paste0("theta", 1:4)]))
  key <- function(mk, delta, id) paste(mk, delta, id)

  lords <- list()
  for (mk in models) for (dl in deltas) for (j in ids)
    lords[[key(mk, dl, j)]] <- .jbs_lord(theta_of(dl, j), mk)

  designs <- targets <- eff <- list()
  for (mk in models) for (dl in deltas) for (j in ids) {
    th_j  <- theta_of(dl, j)
    truth <- make_truth(th_j, .jbs_model(mk))
    ref   <- lords[[key(mk, dl, j)]]
    designs[[length(designs) + 1]] <- data.frame(
      model = mk, delta = dl, id = j, x = ref$x, w = ref$rho, lb = JBS$x_L,
      ub = min(ref$mtd, JBS$x_U), get_max = ref$max_phi,
      description = JBS_NAMES[[mk]])
    tt <- targets_from_truth(truth, Gamma = JBS$Gamma, Delta = JBS$Delta)
    targets[[length(targets) + 1]] <- data.frame(
      model = mk, delta = dl, id = j, MinED = tt[["MinED"]], OBD = tt[["OBD"]],
      MTD = tt[["MTD"]], description = JBS_NAMES[[mk]])
    unif <- uniform_design(JBS$theta0, JBS$x_L, JBS$Gamma)
    for (i in c(ids, 0)) {
      d <- if (i == 0) unif else {
        # design i is built at theta_i, whether or not i is also a truth here
        lords[[key(mk, dl, i)]]
      }
      s <- design_safety(d, truth, Gamma = JBS$Gamma)
      eff[[length(eff) + 1]] <- data.frame(
        model = mk, delta = dl, true_id = j, design_id = i,
        design = if (i == 0) "Uniform" else "LORD",
        efficiency = d_efficiency(d, th_j, JBS$x_L, JBS$Gamma, .jbs_model(mk),
                                  oracle = ref)$eff,
        max_tox = s$max_ptox, exp_tox = s$exp_tox, w_above_mtd = s$share_above,
        description = JBS_NAMES[[mk]])
    }
  }
  .jbs_csv(do.call(rbind, designs), out, "robust_param_designs.csv")
  .jbs_csv(do.call(rbind, targets), out, "robust_param_targets.csv")
  .jbs_csv(do.call(rbind, eff), out, "robust_param_efficiency.csv")

  unif <- uniform_design(JBS$theta0, JBS$x_L, JBS$Gamma)
  for (mk in models) {
    nominal <- .jbs_lord(JBS$theta0, mk)
    res <- list()
    for (j in ids) {
      message(sprintf("parameter study: %s, truth %d", mk, j))
      truth <- make_truth(theta_of(delta_sim, j), .jbs_model(mk))
      configs <- list(Nominal = nominal,
                      Oracle  = lords[[key(mk, delta_sim, j)]], Uniform = unif)
      if (j == 1) configs$Oracle <- NULL        # nominal is the oracle there
      for (cf in names(configs)) {
        # one stream per truth: separate between truths, shared by the designs
        # and models, so that their differences are paired
        res[[length(res) + 1]] <- cbind(
          suppressMessages(.jbs_trials(configs[[cf]], truth, mk, n_sim_param,
                                       N_sim, JBS$seed, n_cores, stream = j)),
          config = cf, model = mk, delta = delta_sim, true_id = j,
          nsbj = n_sim_param)
      }
    }
    .jbs_csv(do.call(rbind, res), out,
             sprintf("robust_param_sim_%s.csv.gz", mk))
  }
  invisible(out)
}

# -----------------------------------------------------------------------------
# Section 6.2: truth with probit efficacy and probit toxicity at theta0, working
# model M1 (logit, logit) at the same theta0
jbs_form <- function(out, N_sim = 5000, n_sizes = c(30, 60, 90),
                     n_cores = NULL) {
  th     <- JBS$theta0
  truth  <- make_truth(th, "M2", tox_link = "probit")
  m_true <- with_tox_link("M2", "probit")
  d_true <- .jbs_lord(th, m_true)
  d_work <- .jbs_lord(th, "M1")
  d_on_work <- solve_dlord(th, JBS$x_L, JBS$Gamma, m_true,
                           x_U = min(d_work$mtd, JBS$x_U))
  unif <- uniform_design(th, JBS$x_L, JBS$Gamma)

  xs <- seq(JBS$x_L, JBS$x_U, length.out = 300)
  curve_of <- function(tr, label)
    data.frame(x = xs, model = label, tr$probs(xs))
  .jbs_csv(rbind(curve_of(truth, "Truth (probit/probit)"),
                 curve_of(make_truth(th, "M1"), "Working (logit/logit)")),
           out, "robust_form_probabilities.csv")

  design_rows <- function(d, label)
    data.frame(design = label, x = d$x, w = d$rho, lb = JBS$x_L,
               ub = min(d$mtd, JBS$x_U), get_max = d$max_phi)
  .jbs_csv(rbind(
    design_rows(d_true, "D-LORD under the truth (probit/probit)"),
    design_rows(d_work, "D-LORD under the working model (logit/logit)")),
    out, "robust_form_designs.csv")
  .jbs_csv(data.frame(design = "D-optimal under the truth on the working X_R",
                      x = d_on_work$x, w = d_on_work$rho,
                      get_max = d_on_work$max_phi),
           out, "robust_form_designs_extra.csv")

  th_lim <- working_limit(truth, d_work, "M1")
  tox_at <- function(x) unname(truth$probs(x)[, "pi3"])
  eff_at <- function(x) unname(truth$probs(x)[, "pi2"])
  pi2_max <- eff_at(get_target_doses(th, JBS$Gamma, JBS$Delta, m_true)[["OBD"]])
  row_of <- function(label, theta, model) {
    tt <- get_target_doses(theta, JBS$Gamma, JBS$Delta, model)
    data.frame(model = label, theta1 = theta[1], theta2 = theta[2],
               theta3 = theta[3], theta4 = theta[4], MinED = tt[["MinED"]],
               OBD = tt[["OBD"]], MTD = tt[["MTD"]],
               pi2_true_at_OBD_rel = eff_at(tt[["OBD"]]) / pi2_max,
               pi3_true_at_MTD = tox_at(tt[["MTD"]]))
  }
  .jbs_csv(rbind(
    row_of("Truth: probit/probit at theta0", th, m_true),
    row_of("Working model: logit/logit at theta0 (used to build the design)",
           th, "M1"),
    row_of("Limit of the working-model fit under the working D-LORD", th_lim,
           "M1")), out, "robust_form_table.csv")

  eff_row <- function(label, d) {
    s <- design_safety(d, truth, Gamma = JBS$Gamma)
    data.frame(design = label,
               efficiency = d_efficiency(d, th, JBS$x_L, JBS$Gamma, m_true,
                                         oracle = d_true)$eff,
               top_dose = max(d$x), max_tox = s$max_ptox, exp_tox = s$exp_tox,
               w_above_mtd = s$share_above)
  }
  .jbs_csv(rbind(
    eff_row("Working D-LORD (logit/logit at theta0)", d_work),
    eff_row("Uniform (5 doses on working X_R)", unif),
    eff_row("D-optimal under the truth on the working X_R", d_on_work),
    eff_row("Oracle D-LORD (probit/probit at theta0)", d_true)),
    out, "robust_form_efficiency.csv")

  schemes <- list(
    Oracle          = list(d_true, m_true),
    DesignMisspec   = list(d_work, m_true),
    AnalysisMisspec = list(d_true, "M1"),
    FullMisspec     = list(d_work, "M1"))
  res <- list()
  # one seed for the four schemes: they share their random numbers
  for (s in names(schemes)) {
    message(sprintf("functional form: %s", s))
    res[[length(res) + 1]] <- cbind(
      suppressMessages(.jbs_trials(schemes[[s]][[1]], truth, schemes[[s]][[2]],
                                   n_sizes, N_sim, JBS$seed, n_cores)),
      config = s, nsbj = rep(n_sizes, each = N_sim))
  }
  .jbs_csv(do.call(rbind, res), out, "robust_form_sim.csv.gz")
  invisible(out)
}

# -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  suppressWarnings(suppressPackageStartupMessages({
    library(tidyverse); library(doParallel); library(foreach)
    library(detectseparation)
  }))
  source("dose_sim_v2.R"); source("robustness.R")
  args   <- commandArgs(TRUE)
  out    <- if (length(args) >= 1) args[1] else "jbs_data"
  models <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else
              c("M1", "M2", "M4")
  N_sim  <- if (length(args) >= 3) as.integer(args[3]) else 5000L
  t0 <- Sys.time()
  step <- function(what) message(sprintf("== %s done, %.1f min", what,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  jbs_section5(out, models, N_sim = N_sim); step("Section 5")
  jbs_form(out, N_sim = N_sim);             step("Section 6.2")
  jbs_param(out, models, N_sim = N_sim);    step("Section 6.1")
}
