# paper_sim.R — data for Figures 3-8 and Tables 2-4 (Sections 5-7 of the paper)
# =============================================================================
# The work is split into units, one folder each:
#   s5_M1 ... s5_M4    Section 5:   D-LORD at theta0, MLE and FMLE
#   s61_M1 ... s61_M4  Section 6.1: misspecified nominal parameters
#   s62                Section 6.2: misspecified links
# A unit is self-contained and seeded, so units can run on different machines in
# any order. A finished unit has a manifest.dcf with its settings and code
# version; it is skipped on the next run unless one of them changed.
#
#   Rscript paper_sim.R --out <dir> [--units s5_M1,s62] [--nsim 5000]
#                       [--cores 16] [--seed 12345] [--code-id <commit>] [--force]
#                       [--settings settings.rds]   replaces PAPER below
#
# Settings of the paper:
#   * every patient is randomised to a design dose (complete randomisation)
#   * a trial is accepted if both slopes are positive and MED, OBD and MTD all
#     lie in [-8.176, 12.740] on the log-dose scale
#   * design doses stay in [x_L, min(x_U, MTD)]
# Trial files keep every trial. `fail` is 0 for an accepted one, 1 if there is
# no estimate, 2 if a slope is not positive, 3 if a target dose is missing or
# outside the window; estimates of rejected (2, 3) trials are kept.
# M3 is the Cauchy link G(z) = 1/2 + atan(z)/pi (m3_link = "cauchy", the
# default): smooth, with a positive density everywhere, so the usual regularity
# conditions hold and every truth of Section 6.1 has a D-optimal design.
# The original exponential link 1 - exp(-z), z > 0 (m3_link = "exact") has a kink
# at z = 0 and a support that depends on the parameters: under it some truths of
# Section 6.1 have no D-optimal design (their rows are left empty), and the
# penalised likelihood has no finite maximum in a trial with no success at the
# lowest dose (column eff_low). m3_link = "smooth" gives M3_SMOOTH instead.
# =============================================================================

PAPER <- list(
  theta0    = c(0.855, 0.566, -5.768, 1.0),
  x_L       = -1.204,
  x_U       = 5.768,
  Gamma     = 0.2,
  Delta     = 0.2,
  window    = c(-1.204, 5.768) + c(-1, 1) * (5.768 + 1.204),
  seed      = 12345,
  m3_link   = "cauchy",
  tox_link  = "logit",   # working toxicity link
  work_eff  = "M1",      # working efficacy link of the misspecified-model study
  true_tox  = "probit",  # true links of that study
  true_eff  = "M2",
  n_s5      = c(30, 45, 60, 90),
  deltas    = c(0.1, 0.2, 0.3),
  delta_sim = 0.2,
  n_s61     = 60,
  n_s62     = c(30, 60, 90),
  stream_s62 = 100    # L'Ecuyer stream of 6.2; 6.1 takes 1..17, one per truth
)
PAPER_MODELS <- c("M1", "M2", "M3", "M4")

paper_units <- function()
  c(paste0("s5_", PAPER_MODELS), paste0("s61_", PAPER_MODELS), "s62")

# The engine's model for one of the paper's labels
# M3 is the exponential link (m3_link "exact", or "smooth" for the draft's
# smoothed version) or, as a candidate replacement, the Cauchy link ("cauchy").
.paper_model <- function(mk, settings = PAPER) {
  if (!settings$m3_link %in% c("exact", "smooth", "cauchy"))
    stop("m3_link must be exact, smooth or cauchy.", call. = FALSE)
  # a resolved model already carries its links
  if (is.list(mk)) return(mk)
  m <- if (!identical(mk, "M3")) mk
       else switch(settings$m3_link, smooth = M3_SMOOTH, cauchy = "M3C", mk)
  tox <- .tox_of(settings)
  if (tox == "logit") m else with_tox_link(m, tox)
}

# a setting that sets saved before it existed do not have
.set <- function(settings, k) if (is.null(settings[[k]])) PAPER[[k]] else settings[[k]]
.tox_of <- function(settings) .set(settings, "tox_link")

# a link pair as the tables write it: toxicity/efficacy
PAPER_LINK_NAMES <- c(logit = "logit", probit = "probit", cauchit = "cauchy",
                      cloglog = "cloglog")
PAPER_EFF_NAMES <- c(M1 = "logit", M2 = "probit", M3 = "cauchy", M4 = "cloglog")
paper_pair_name <- function(tox, eff)
  paste0(PAPER_LINK_NAMES[[tox]], "/", PAPER_EFF_NAMES[[eff]])

# The engine's keys for the four models of the paper: M3 becomes "M3C" under
# the Cauchy link, and M1, M2, M4 stay as they are
paper_model_keys <- function(settings = PAPER)
  vapply(PAPER_MODELS, function(mk) {
    if (mk == "M3" && settings$m3_link == "cauchy") "M3C" else mk
  }, character(1), USE.NAMES = FALSE)

.paper_lord <- function(theta, model, settings = PAPER)
  solve_dlord(theta, settings$x_L, settings$Gamma,
              .paper_model(model, settings), x_U = settings$x_U)

# The largest sensitivity-function residual a design may carry and still be
# called optimal by the General Equivalence Theorem. Every design in the paper's
# runs certifies below 1.6e-6; the two that used to sit at 1.9e-2 (M3C, id 8, at
# delta 0.2 and 0.3) came from the first-order pass stopping before its fourth
# support point reached w_tol, and are now refused rather than reported.
GET_TOL <- 1e-5

# Fail the unit rather than write an uncertified design into it. .with_retry()
# reruns the unit; a persistent failure stops the run with the design named.
.paper_check_get <- function(label, d) {
  if (is.null(d) || is.null(d$max_phi) || is.na(d$max_phi)) return(invisible(NULL))
  if (d$max_phi > GET_TOL)
    stop(sprintf("GET certificate failed for %s: max sensitivity %.3e > %.0e",
                 label, d$max_phi, GET_TOL), call. = FALSE)
  invisible(NULL)
}

# The design at theta, or NULL when there is none: M3 with its threshold inside
# the dose range, or an MTD at or below x_L. Any other error is a real one.
.paper_lord_or_null <- function(theta, model, settings = PAPER)
  tryCatch(.paper_lord(theta, model, settings),
           dlord_illposed = function(e) NULL,
           error = function(e)
             if (grepl("no restricted domain", conditionMessage(e))) NULL
             else stop(e))

# theta0 and the 16 corners theta0 * (1 +/- delta)
paper_grid <- function(delta, theta0 = PAPER$theta0) {
  s  <- rbind(0, as.matrix(expand.grid(c(-1, 1), c(-1, 1), c(-1, 1), c(-1, 1))))
  th <- sweep(1 + delta * s, 2, theta0, "*")
  colnames(s)  <- paste0("s", 1:4)
  colnames(th) <- paste0("theta", 1:4)
  data.frame(id = seq_len(17), delta = delta, s, th, row.names = NULL)
}

# -----------------------------------------------------------------------------
# Simulated trials of one design under one truth, analysed with `model`.
# One row per method, sample size and trial. All sample sizes come from one
# stream, so they share no draws.
.paper_trials <- function(design, truth, model, n_sizes, N_sim, settings,
                          n_cores, methods = "FMLE", stream = NULL) {
  sim <- pregenerate_datasets(N_sim, n_sizes, design$x, design$rho, truth$theta,
                              model = truth$model, seed = settings$seed,
                              truth = truth, allocation = "random",
                              stream = stream)
  sets <- unlist(unname(sim), recursive = FALSE)
  tt   <- targets_from_truth(truth, Gamma = settings$Gamma,
                             Delta = settings$Delta)
  # a true MTD outside the search range has no value; then a dose is above it
  # exactly when its toxicity probability exceeds Gamma (as in design_safety())
  above <- if (is.na(tt[["MTD"]]))
    unname(truth$probs(design$x)[, "pi3"]) > settings$Gamma
  else design$x > tt[["MTD"]] + 1e-6
  count <- function(f) vapply(sets, f, numeric(1))
  data_cols <- data.frame(
    n_tox       = count(function(z) sum(z$n3)),
    n_eff       = count(function(z) sum(z$n2)),
    n_above_mtd = count(function(z) sum((z$n1 + z$n2 + z$n3)[above])),
    sep_tox     = count(function(z) .is_separated(z$x, z$n1 + z$n2, z$n3)),
    sep_eff     = count(function(z) .is_separated(z$x, z$n1, z$n2)),
    eff_low     = count(function(z) z$n2[which.min(z$x)]))
  at <- function(dose, k) {
    p <- rep(NA_real_, length(dose))
    i <- !is.na(dose)
    if (any(i)) p[i] <- unname(truth$probs(dose[i])[, k])
    p
  }
  one <- function(method) {
    # retried here, so that a lost worker costs one scenario and not the unit
    fit <- .with_retry(function()
      run_simulation(method, sim_data = sim, x_k = design$x,
                     theta_start = settings$theta0,
                     Gamma = settings$Gamma, Delta = settings$Delta,
                     stability_lim = Inf, window = settings$window,
                     n_cores = n_cores, model = model, keep_rejected = TRUE))
    stopifnot(identical(as.integer(fit$n),
                        rep(as.integer(n_sizes), each = N_sim)))
    est <- fit[c(paste0("theta", 1:4), "MinED", "OBD", "MTD")]
    names(est)[1:4] <- c("a1", "b1", "a2", "b2")
    data.frame(method = method, n = fit$n,
               sim = rep(seq_len(N_sim), length(n_sizes)), fail = fit$fail,
               signif(est, 8), data_cols,
               pi1_at_MinED = signif(at(fit$MinED, 1), 8),
               pi2_at_OBD   = signif(at(fit$OBD, 2), 8),
               pi3_at_MTD   = signif(at(fit$MTD, 3), 8),
               pi2_max      = unname(truth$probs(tt[["OBD"]])[, 2]),
               row.names = NULL)
  }
  do.call(rbind, lapply(methods, one))
}

.paper_design_rows <- function(d, settings)
  data.frame(x = d$x, w = d$rho, lb = settings$x_L,
             ub = if (is.null(d$upper)) min(d$mtd, settings$x_U) else d$upper,
             get_max = d$max_phi)

# -----------------------------------------------------------------------------
# Section 5: the D-LORD at theta0, MLE against FMLE
paper_s5 <- function(mk, N_sim, settings, n_cores) {
  th    <- settings$theta0
  model <- .paper_model(mk, settings)
  d     <- .paper_lord(th, mk, settings)
  .paper_check_get(sprintf("%s accuracy design at theta0", mk), d)
  truth  <- make_truth(th, model, tox_link = .tox_of(settings))
  trials <- .paper_trials(d, truth, model, settings$n_s5,
                          N_sim, settings, n_cores,
                          methods = c("MLE", "FMLE"))
  tg <- get_target_doses(th, settings$Gamma, settings$Delta, model)
  list(design  = .paper_design_rows(d, settings),
       targets = data.frame(MinED = tg[["MinED"]], OBD = tg[["OBD"]],
                            MTD = tg[["MTD"]]),
       trials  = trials[setdiff(names(trials), c("pi1_at_MinED", "pi2_at_OBD",
                                                 "pi3_at_MTD", "pi2_max"))])
}

# -----------------------------------------------------------------------------
# Section 6.1: the design is built at theta0, the truth is a corner of
# theta0 * (1 +/- delta). `ids` and `deltas` are smaller only in tests.
paper_s61 <- function(mk, N_sim, settings, n_cores, ids = 1:17,
                      deltas = settings$deltas) {
  model    <- .paper_model(mk, settings)
  theta_of <- function(delta, id)
    unname(unlist(paper_grid(delta, settings$theta0)[id, paste0("theta", 1:4)]))
  key <- function(delta, id) paste(delta, id)

  lords <- list()
  for (dl in unique(c(deltas, settings$delta_sim))) for (j in unique(c(1, ids))) {
    lords[[key(dl, j)]] <- .paper_lord_or_null(theta_of(dl, j), mk, settings)
    .paper_check_get(sprintf("%s design at delta %.2f id %d", mk, dl, j),
                     lords[[key(dl, j)]])
  }
  unif <- uniform_design(settings$theta0, settings$x_L, settings$Gamma,
                         x_U = settings$x_U, model = model)
  tox    <- .tox_of(settings)
  # the simulated size of the difference is always among those evaluated
  deltas <- sort(unique(c(deltas, settings$delta_sim)))

  designs <- targets <- eff <- list()
  for (dl in deltas) for (j in ids) {
    th_j  <- theta_of(dl, j)
    truth <- make_truth(th_j, model, tox_link = tox)
    ref   <- lords[[key(dl, j)]]
    if (!is.null(ref))
      designs[[length(designs) + 1]] <-
        cbind(delta = dl, id = j, .paper_design_rows(ref, settings))
    tt <- targets_from_truth(truth, Gamma = settings$Gamma,
                             Delta = settings$Delta)
    targets[[length(targets) + 1]] <- data.frame(
      delta = dl, id = j, MinED = tt[["MinED"]], OBD = tt[["OBD"]],
      MTD = tt[["MTD"]])
    for (i in c(ids, 0)) {            # design i is built at theta_i; 0: uniform
      d <- if (i == 0) unif else lords[[key(dl, i)]]
      if (is.null(d)) next
      s <- design_safety(d, truth, Gamma = settings$Gamma)
      eff[[length(eff) + 1]] <- data.frame(
        delta = dl, true_id = j, design_id = i,
        design = if (i == 0) "Uniform" else "LORD",
        # no efficiency without a D-optimal design to compare with
        efficiency = if (is.null(ref)) NA_real_ else
          d_efficiency(d, th_j, settings$x_L, settings$Gamma, model,
                       oracle = ref, x_U = settings$x_U)$eff,
        max_tox = s$max_ptox, exp_tox = s$exp_tox, w_above_mtd = s$share_above)
    }
  }

  dl      <- settings$delta_sim
  nominal <- .paper_lord(settings$theta0, mk, settings)
  trials  <- list()
  for (j in ids) {
    message(sprintf("parameter study: %s, truth %d", mk, j))
    truth   <- make_truth(theta_of(dl, j), model, tox_link = tox)
    configs <- list(Nominal = nominal,
                    Oracle = .paper_lord_or_null(theta_of(dl, j), mk, settings),
                    Uniform = unif)
    if (j == 1) configs$Oracle <- NULL          # nominal is the oracle there
    configs <- Filter(Negate(is.null), configs)
    for (cf in names(configs)) {
      # one stream per truth: separate between truths, shared by the designs
      # (and by the models), so that their differences are paired
      t <- suppressMessages(.paper_trials(configs[[cf]], truth, model,
                                          settings$n_s61, N_sim, settings,
                                          n_cores, stream = j))
      trials[[length(trials) + 1]] <-
        cbind(delta = dl, true_id = j, config = cf,
              t[setdiff(names(t), c("pi1_at_MinED", "pi2_at_OBD",
                                    "pi3_at_MTD", "pi2_max"))])
    }
  }
  list(designs    = do.call(rbind, designs),
       targets    = do.call(rbind, targets),
       efficiency = do.call(rbind, eff),
       trials     = do.call(rbind, trials))
}

# -----------------------------------------------------------------------------
# Section 6.2: truth and working model differ in their links, at the same theta0.
# The defaults are the paper's: probit/probit truth, logit/logit working model.
paper_s62 <- function(N_sim, settings, n_cores) {
  th     <- settings$theta0
  t_tox  <- .set(settings, "true_tox")
  t_eff  <- .set(settings, "true_eff")
  w_eff  <- .set(settings, "work_eff")
  w_tox  <- .tox_of(settings)
  eff_of <- function(mk)
    .paper_model(mk, modifyList(settings, list(tox_link = "logit")))
  truth  <- make_truth(th, eff_of(t_eff), tox_link = t_tox)
  m_true <- with_tox_link(eff_of(t_eff), t_tox)
  m_work <- .paper_model(w_eff, settings)
  d_true <- .paper_lord(th, m_true, settings)
  d_work <- .paper_lord(th, w_eff, settings)
  d_on_work <- solve_dlord(th, settings$x_L, settings$Gamma, m_true,
                           x_U = min(d_work$mtd, settings$x_U))
  unif <- uniform_design(th, settings$x_L, settings$Gamma,  # on the working X_R
                         x_U = settings$x_U, model = m_work)

  eff_row <- function(label, d) {
    s <- design_safety(d, truth, Gamma = settings$Gamma)
    data.frame(design = label,
               efficiency = d_efficiency(d, th, settings$x_L, settings$Gamma,
                                         m_true, oracle = d_true)$eff,
               top_dose = max(d$x), max_tox = s$max_ptox, exp_tox = s$exp_tox,
               w_above_mtd = s$share_above)
  }
  design_rows <- function(label, d)
    cbind(design = label, .paper_design_rows(d, settings))
  designs <- list("Oracle D-LORD" = d_true, "Working D-LORD" = d_work,
                  "D-optimal for the truth on the working X_R" = d_on_work,
                  "Uniform on the working X_R" = unif[c("x", "rho", "mtd")])
  designs[[4]]$max_phi <- NA_real_
  for (lab in names(designs)) .paper_check_get(sprintf("s62 %s", lab), designs[[lab]])

  tox_at  <- function(x) unname(truth$probs(x)[, "pi3"])
  eff_at  <- function(x) unname(truth$probs(x)[, "pi2"])
  pi2_max <- eff_at(get_target_doses(th, settings$Gamma, settings$Delta,
                                     m_true)[["OBD"]])
  model_row <- function(label, theta, model) {
    tt <- get_target_doses(theta, settings$Gamma, settings$Delta, model)
    data.frame(model = label, theta1 = theta[1], theta2 = theta[2],
               theta3 = theta[3], theta4 = theta[4], MinED = tt[["MinED"]],
               OBD = tt[["OBD"]], MTD = tt[["MTD"]],
               pi2_true_at_OBD_rel = eff_at(tt[["OBD"]]) / pi2_max,
               pi3_true_at_MTD = tox_at(tt[["MTD"]]))
  }
  models <- rbind(
    model_row(paste("Truth:", paper_pair_name(t_tox, t_eff)), th, m_true),
    model_row(paste("Working:", paper_pair_name(w_tox, w_eff), "at theta0"),
              th, m_work),
    model_row("Working: limit theta*",
              working_limit(truth, d_work, m_work), m_work))

  schemes <- list(
    Oracle          = list(d_true, m_true),
    DesignMisspec   = list(d_work, m_true),
    AnalysisMisspec = list(d_true, m_work),
    FullMisspec     = list(d_work, m_work))
  trials <- list()
  # one seed for the four schemes: they share their random numbers
  for (s in names(schemes)) {
    message(sprintf("functional form: %s", s))
    trials[[length(trials) + 1]] <- cbind(config = s, suppressMessages(
      .paper_trials(schemes[[s]][[1]], truth, schemes[[s]][[2]], settings$n_s62,
                    N_sim, settings, n_cores, stream = settings$stream_s62)))
  }
  list(models     = models,
       designs    = do.call(rbind, Map(design_rows, names(designs), designs)),
       efficiency = do.call(rbind, Map(eff_row, names(designs), designs)),
       trials     = do.call(rbind, trials))
}

# -----------------------------------------------------------------------------
# Runs f(), again if it fails: a parallel worker is now and then lost ("error
# reading from connection"). Each try starts from the seed, so a retry gives
# the same numbers.
.with_retry <- function(f, tries = 3) {
  for (i in seq_len(tries)) {
    r <- tryCatch(list(value = f()), error = function(e) e)
    if (!inherits(r, "error")) return(r$value)
    message(sprintf("attempt %d of %d failed: %s", i, tries,
                    conditionMessage(r)))
  }
  stop(r)
}

# A fingerprint of the source files, so that an edit that was never committed
# still counts as a change. library() lines are left out: the servers load the
# tidyverse's parts in place of the meta-package.
.paper_source_id <- function(files) {
  if (!length(files) || !all(file.exists(files))) return("unknown")
  text <- unlist(lapply(files, readLines, warn = FALSE))
  text <- text[!grepl("^\\s*library\\(", text)]
  tmp  <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  writeLines(text, con, sep = "\n")
  close(con)
  unname(tools::md5sum(tmp))
}

# What a unit's numbers depend on, as text
.paper_stamp <- function(unit, N_sim, settings, code_id, source, ids, deltas) {
  s61 <- startsWith(unit, "s61_")
  s62 <- unit == "s62"
  # not format(): it pads, and read.dcf() drops leading blanks
  num <- function(x) paste(sprintf("%.10g", x), collapse = " ")
  c(unit = unit, N_sim = as.character(N_sim), seed = as.character(settings$seed),
    theta0 = num(settings$theta0), x_L = num(settings$x_L),
    x_U = num(settings$x_U), Gamma = num(settings$Gamma),
    Delta = num(settings$Delta), window = num(settings$window),
    m3_link = settings$m3_link, tox_link = .tox_of(settings),
    work_eff = if (s62) .set(settings, "work_eff") else "-",
    true_tox = if (s62) .set(settings, "true_tox") else "-",
    true_eff = if (s62) .set(settings, "true_eff") else "-",
    delta_sim = if (s61) num(settings$delta_sim) else "-",
    code_id = code_id, source = source,
    ids = if (s61) num(ids) else "-", deltas = if (s61) num(deltas) else "-")
}

.paper_write <- function(res, dir) {
  for (nm in names(res)) {
    if (nm == "trials") {
      con <- gzfile(file.path(dir, "trials.csv.gz"), "w")
      utils::write.csv(res[[nm]], con, row.names = FALSE)
      close(con)
    } else {
      utils::write.csv(res[[nm]], file.path(dir, paste0(nm, ".csv")),
                       row.names = FALSE)
    }
  }
}

paper_run <- function(out, units = paper_units(), N_sim = 5000, n_cores = NULL,
                      seed = PAPER$seed, code_id = "unknown", force = FALSE,
                      ids = 1:17, deltas = PAPER$deltas, record_host = FALSE,
                      source_files = c("dose_sim_v2.R", "robustness.R",
                                       "paper_sim.R", "native/fmle_fast.c")) {
  unknown <- setdiff(units, paper_units())
  if (length(unknown)) stop("unknown unit: ", paste(unknown, collapse = ", "))
  settings <- PAPER
  settings$seed <- seed
  for (unit in units) {
    # `out` is one folder, or one per study, named s5, s61 and s62
    dir      <- file.path(if (is.null(names(out))) out
                          else out[[sub("_.*", "", unit)]], unit)
    manifest <- file.path(dir, "manifest.dcf")
    stamp    <- .paper_stamp(unit, N_sim, settings, code_id,
                             .paper_source_id(source_files), ids, deltas)
    if (!force && file.exists(manifest)) {
      old <- read.dcf(manifest, all = FALSE)[1, ]
      if (identical(unname(old[names(stamp)]), unname(stamp))) {
        message(sprintf("== %s: already done", unit))
        next
      }
    }
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    unlink(manifest)                      # no manifest, no finished unit
    t0    <- Sys.time()
    study <- sub("_.*", "", unit)
    mk    <- sub(".*_", "", unit)
    res <- .with_retry(function() switch(study,
      s5  = paper_s5(mk, N_sim, settings, n_cores),
      s61 = paper_s61(mk, N_sim, settings, n_cores, ids = ids, deltas = deltas),
      s62 = paper_s62(N_sim, settings, n_cores)))
    .paper_write(res, dir)
    # A saved set can end up in the public repository, so by default the
    # manifest keeps the R version and the date only: no machine name, no time
    # of day with its time zone. --host opts in for a local run.
    write.dcf(rbind(c(stamp,
      r_version = R.version.string,
      host = if (record_host) Sys.info()[["nodename"]] else "not recorded",
      workers = as.character(if (is.null(n_cores)) NA else n_cores),
      started = format(t0, if (record_host) "%Y-%m-%d %H:%M:%S %Z" else "%Y-%m-%d"),
      finished = format(Sys.time(),
                        if (record_host) "%Y-%m-%d %H:%M:%S %Z" else "%Y-%m-%d"))),
      manifest)
    message(sprintf("== %s done, %.1f min", unit,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  invisible(out)
}

# -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  suppressWarnings(suppressPackageStartupMessages({
    library(tidyverse); library(doParallel); library(foreach)
    library(detectseparation)
  }))
  source("dose_sim_v2.R"); source("robustness.R")
  args <- commandArgs(TRUE)
  opt <- function(name, default) {
    i <- match(paste0("--", name), args)
    if (is.na(i)) default else args[i + 1]
  }
  rds <- opt("settings", NA)
  if (!is.na(rds)) PAPER <- readRDS(rds)
  code_id <- opt("code-id", tryCatch(
    system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE),
    error = function(e) "unknown", warning = function(w) "unknown"))
  # the app's settings file lists jobs, one per set of links; each is a run of
  # its own with its own settings and folders
  jobs <- PAPER$jobs
  if (is.null(jobs))
    jobs <- list(list(settings = PAPER, out = opt("out", "results/paper"),
      units = strsplit(opt("units", paste(paper_units(), collapse = ",")),
                       ",")[[1]]))
  for (job in jobs) {
    PAPER <- job$settings
    paper_run(job$out, units = job$units,
              N_sim = as.integer(opt("nsim", "5000")),
              n_cores = { k <- opt("cores", NA); if (is.na(k)) NULL else as.integer(k) },
              seed = as.integer(opt("seed", PAPER$seed)),
              code_id = code_id, force = "--force" %in% args,
              record_host = "--host" %in% args)
  }
}
