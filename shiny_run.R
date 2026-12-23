# shiny_run.R — inputs and the shipped results of the view-only app
# =============================================================================
# This branch runs no simulations. Every figure and table is drawn from
# data/, which build_view_data.R made from finished 5,000-trial runs. The only
# inputs are the link functions; everything else is fixed at APP_DEFAULTS.
# Needs paper_sim.R.
# =============================================================================

APP_DEFAULTS <- list(
  theta1 = PAPER$theta0[1], theta2 = PAPER$theta0[2],
  theta3 = PAPER$theta0[3], theta4 = PAPER$theta0[4],
  Gamma = PAPER$Gamma, Delta = PAPER$Delta, x_L = PAPER$x_L, x_U = PAPER$x_U,
  n_acc = paste(PAPER$n_s5, collapse = ", "), n_par = PAPER$n_s61,
  n_mod = paste(PAPER$n_s62, collapse = ", "),
  nsim = 5000, seed = PAPER$seed,
  tox_link = PAPER$tox_link, eff = PAPER_MODELS,
  deltas = paste(PAPER$deltas, collapse = ", "), delta_sim = PAPER$delta_sim,
  true_tox = PAPER$true_tox, true_eff = PAPER$true_eff)

# The choices of the link inputs, as the page names them
APP_TOX <- c("M1: Logistic" = "logit", "M2: Probit" = "probit",
             "M3: Cauchy" = "cauchit", "M4: NegExtr" = "cloglog")
APP_TRUE_EFF <- c("M1: Logistic" = "M1", "M2: Probit" = "M2",
                  "M3: Cauchy" = "M3", "M4: NegExtr" = "M4")
APP_EFF <- APP_TRUE_EFF

# The three studies behind the result steps, and the order they are run in:
# the slow one last, so that the others appear early
APP_PARTS <- list(s5  = paste0("s5_", PAPER_MODELS),
                  s62 = "s62",
                  s61 = paste0("s61_", PAPER_MODELS))
APP_UNITS <- unlist(APP_PARTS, use.names = FALSE)

# A selection is every ticked toxicity link with every ticked efficacy link.
# The engine computes one such pair ("cell") at a time.
app_models <- function(s)
  if (is.null(s$eff) || identical(s$eff, "All")) PAPER_MODELS else s$eff

app_units <- function(s) {
  m <- app_models(s)
  list(s5 = paste0("s5_", m), s62 = "s62", s61 = paste0("s61_", m))
}

# The engine's settings for one cell. `work` is the working efficacy link of
# the misspecified-model study, the only study that has one of its own.
app_cell <- function(s, tox, work = "M1") {
  s$tox_link <- tox
  s$work_eff <- work
  s
}

# The range in which target doses are searched, for the truth and for every
# estimate (get_target_doses(), targets_from_truth()). An acceptance window
# that leaves it would turn acceptable estimates into missing ones.
APP_SEARCH <- c(-15, 20)

# ---- inputs -----------------------------------------------------------------
.app_choice <- function(x, choices, default, label) {
  if (is.null(x)) return(default)
  if (length(x) != 1 || !x %in% choices)
    stop(label, " is not one of the choices.", call. = FALSE)
  unname(x)
}

# The ticked boxes of one list, in the order of the list. No entry at all means
# the default; an entry with nothing ticked is an error.
.app_ticked <- function(inp, key, choices, default, label) {
  if (!key %in% names(inp)) return(default)
  x <- inp[[key]]
  if (!length(x))
    stop("Tick at least one ", label, ".", call. = FALSE)
  if (!all(x %in% choices))
    stop("Each ", label, " must be one of the choices.", call. = FALSE)
  unname(choices[choices %in% x])
}

.app_deltas <- function(x) {
  parts <- strsplit(trimws(paste(x, collapse = ",")), "[,; ]+")[[1]]
  v <- suppressWarnings(as.numeric(parts))
  if (!length(v) || length(v) > 3 || any(!is.finite(v)) || any(v <= 0) ||
      any(v >= 1))
    stop("\u03b4 for D-efficiency: give up to 3 values between 0 and 1.",
         call. = FALSE)
  sort(unique(v))
}

.app_number <- function(x, label) {
  if (length(x) != 1 || !is.numeric(x) || !is.finite(x))
    stop(label, " needs a number.", call. = FALSE)
  as.numeric(x)
}

.app_sizes <- function(x, label, max_values = 6) {
  parts <- strsplit(trimws(paste(x, collapse = ",")), "[,; ]+")[[1]]
  v <- suppressWarnings(as.numeric(parts))
  if (!length(v) || length(v) > max_values || any(!is.finite(v)) ||
      any(v != round(v)) || any(v < 5) || any(v > 2000))
    stop(label, ": give each sample size as a whole number from 5 to 2000",
         if (max_values > 1) paste0(", up to ", max_values, " of them"), ".",
         call. = FALSE)
  as.numeric(sort(unique(v)))
}

# The settings of one run, from the page's inputs
app_settings <- function(inp) {
  s <- PAPER
  s$theta0 <- vapply(1:4, function(i)
    .app_number(inp[[paste0("theta", i)]], paste0("\u03b8", i)), numeric(1))
  if (s$theta0[2] <= 0 || s$theta0[4] <= 0)
    stop("The slopes \u03b82 and \u03b84 must be positive.", call. = FALSE)
  for (k in c("Gamma", "Delta")) {
    s[[k]] <- .app_number(inp[[k]], if (k == "Gamma") "\u0393" else "\u0394")
    if (s[[k]] <= 0 || s[[k]] >= 1)
      stop("\u0393 and \u0394 must be between 0 and 1.", call. = FALSE)
  }
  s$x_L <- .app_number(inp$x_L, "The lowest dose")
  s$x_U <- .app_number(inp$x_U, "The highest dose")
  if (s$x_U <= s$x_L)
    stop("The highest dose must be above the lowest dose.", call. = FALSE)
  # an estimated target dose further than one range outside the doses under
  # study is not accepted
  s$window <- c(s$x_L, s$x_U) + c(-1, 1) * (s$x_U - s$x_L)
  s$seed   <- .app_number(inp$seed, "The seed")
  # the run reads it as a 32-bit integer
  if (s$seed != round(s$seed) || s$seed < 0 || s$seed > 2147483647)
    stop("The seed must be a whole number from 0 to 2147483647.", call. = FALSE)
  s$n_s5   <- .app_sizes(inp$n_acc, "Sample sizes")
  s$n_s61  <- .app_sizes(inp$n_par, "Sample size for misspecified parameters",
                         max_values = 1)
  s$n_s62  <- .app_sizes(inp$n_mod, "Sample sizes for a misspecified model")
  s$tox_link <- .app_ticked(inp, "tox_link", APP_TOX, PAPER$tox_link,
                            "toxicity link")
  # "All" is how sets saved earlier name all four
  if (identical(inp[["eff"]], "All")) inp$eff <- PAPER_MODELS
  s$eff      <- .app_ticked(inp, "eff", APP_EFF, PAPER_MODELS, "efficacy link")
  s$work_eff <- NULL                               # set per cell, app_cell()
  s$true_tox <- .app_choice(inp$true_tox, APP_TOX, PAPER$true_tox,
                            "The true toxicity link")
  s$true_eff <- .app_choice(inp$true_eff, APP_TRUE_EFF, PAPER$true_eff,
                            "The true efficacy link")
  if (!is.null(inp$deltas)) s$deltas <- .app_deltas(inp$deltas)
  if (!is.null(inp$delta_sim)) {
    s$delta_sim <- .app_number(inp$delta_sim, "\u03b4 for simulated trials")
    if (s$delta_sim <= 0 || s$delta_sim >= 1)
      stop("\u03b4 must be between 0 and 1.", call. = FALSE)
  }
  s
}

.app_targets <- function(s, tox, m) {
  key <- setNames(paper_model_keys(s), PAPER_MODELS)[[m]]
  get_target_doses(s$theta0, s$Gamma, s$Delta, with_tox_link(key, tox))
}

# A reason why the dose range leaves nothing to design on, or NULL
app_range_problem <- function(s, links = s$tox_link) {
  if (s$window[1] < APP_SEARCH[1] || s$window[2] > APP_SEARCH[2])
    return(paste0(
      "Estimated target doses are accepted within one dose range outside the ",
      "doses under study, here ", format(round(s$window[1], 2)), " to ",
      format(round(s$window[2], 2)), ". Target doses are only searched from ",
      APP_SEARCH[1], " to ", APP_SEARCH[2],
      " (log-dose), the search range. Narrow the dose range."))
  for (t in links) {
    mtd <- .app_targets(s, t, app_models(s)[1])[["MTD"]]
    if (!is.finite(mtd) || mtd <= s$x_L)
      return(sprintf(paste0(
        "The MTD%s is %.2f, not above the lowest dose (%.2f), so no dose is ",
        "left for a design. Change \u03b83, \u03b84, \u0393 or the lowest ",
        "dose."),
        if (length(links) > 1) paste(" with", PF_TOX_NAME[[t]], "toxicity")
        else "", mtd, s$x_L))
  }
  NULL
}

# What a run can go ahead with but should be read with care
app_design_notes <- function(s) {
  rows <- list()
  for (t in s$tox_link) for (m in app_models(s))
    rows[[paste0(m, if (length(s$tox_link) > 1)
      paste(" with", PF_TOX_NAME[[t]], "toxicity"))]] <- .app_targets(s, t, m)
  rows[[paste("the true links",
              pf_link_names(paper_pair_name(s$true_tox, s$true_eff)))]] <-
    .app_targets(s, s$true_tox, s$true_eff)
  said <- function(n, which) paste(sprintf("%s %.2f", which,
    rows[[n]][sub("MED", "MinED", which)]), collapse = ", ")

  notes <- character(0)
  lost <- names(rows)[vapply(rows, anyNA, logical(1))]
  if (length(lost))
    notes <- c(notes, paste0("A target dose could not be found for ",
                             paste(lost, collapse = ", "), "."))
  rows <- rows[!names(rows) %in% lost]

  tol <- 1e-6
  bad <- names(rows)[vapply(rows, function(x)
    x[["MinED"]] > x[["OBD"]] + tol || x[["OBD"]] > x[["MTD"]] + tol,
    logical(1))]
  if (length(bad))
    notes <- c(notes, paste0(
      "MED \u2264 OBD \u2264 MTD does not hold for ",
      paste(bad, collapse = ", "), " (", bad[1], ": ",
      said(bad[1], c("MED", "OBD", "MTD")),
      "). A run is still possible; read the target-dose results with care."))

  mtd <- vapply(rows, function(x) x[["MTD"]], numeric(1))
  high <- unique(sprintf("%.2f", mtd[mtd > s$x_U]))
  if (length(high))
    notes <- c(notes, sprintf(
      "The MTD (%s) is above the highest dose (%.2f), so no design dose reaches it.",
      paste(high, collapse = ", "), s$x_U))

  out <- unlist(lapply(names(rows), function(n) {
    x <- rows[[n]][c("MinED", "OBD")]
    which <- c("MED", "OBD")[x < s$x_L | x > s$x_U]
    if (length(which)) paste0(n, ": ", said(n, which))
  }))
  if (length(out))
    notes <- c(notes, paste0("Target doses outside the doses under study \u2014 ",
                             paste(out, collapse = "; "), "."))
  notes
}

# A reason why no run is possible at the nominal values, or NULL
app_design_problem <- function(s) {
  why <- app_range_problem(s, unique(c(s$tox_link, s$true_tox)))
  if (!is.null(why)) return(why)
  keys <- setNames(paper_model_keys(s), PAPER_MODELS)
  models <- list()
  for (t in s$tox_link) for (m in app_models(s))
    models[[paste0(m, if (length(s$tox_link) > 1)
      paste(" with", PF_TOX_NAME[[t]], "toxicity"))]] <-
      with_tox_link(keys[[m]], t)
  models[[paste("the true links",
               pf_link_names(paper_pair_name(s$true_tox, s$true_eff)))]] <-
    with_tox_link(keys[[s$true_eff]], s$true_tox)
  bad <- names(models)[vapply(models, function(m)
    is.null(tryCatch(.paper_lord_or_null(s$theta0, m, s),
                     dlord_uncertified = function(e) NULL)), logical(1))]
  if (!length(bad)) return(NULL)
  paste0("No D-optimal design exists at these values for ",
         paste(bad, collapse = ", "),
         ". Change the model values or the dose range.")
}

# D-optimal designs for the ticked models under one toxicity link, M3 being the
# link the settings name
app_designs <- function(s, tox = s$tox_link[1])
  solve_dlord_all(s$theta0, s$x_L, s$Gamma,
                  paper_model_keys(s)[PAPER_MODELS %in% app_models(s)],
                  x_U = s$x_U, tox = tox)

# ---- the shipped results ------------------------------------------------------
app_data_root <- function() getOption("lord.data", "data")

# Every piece of a selection and where it is: one row per study and pair
app_plan <- function(s, root = app_data_root()) {
  one <- function(part, tox, eff) {
    key <- if (part == "s62")
      paste0(tox, "_", eff, "__", s$true_tox, "_", s$true_eff) else tox
    data.frame(part = part, tox = tox, eff = eff,
               unit = if (part == "s62") "s62" else paste0(part, "_", eff),
               dir  = file.path(root, part, key))
  }
  do.call(rbind, lapply(names(APP_PARTS), function(p)
    do.call(rbind, lapply(s$tox_link, function(t)
      do.call(rbind, lapply(app_models(s), function(e) one(p, t, e)))))))
}

# A saved manifest keeps the R version and the date, not the machine's name or
# the time of day with its time zone
app_anonymise <- function(dir) {
  for (f in list.files(dir, "^manifest\\.dcf$", recursive = TRUE,
                       full.names = TRUE)) {
    m <- read.dcf(f)
    if ("host" %in% colnames(m)) m[, "host"] <- "not recorded"
    for (k in intersect(c("started", "finished"), colnames(m)))
      m[, k] <- substr(m[, k], 1, 10)
    write.dcf(m, f)
  }
  invisible(dir)
}

.app_pct <- function(x) sprintf("%.0f%%", 100 * x)

# Only the original exponential link (m3_link "exact") has trials with no finite
# maximum and designs that do not exist; the Cauchy link, the default, has neither.
.app_exact_m3 <- function(d) identical(d$m3_link, "exact")

.app_no_maximum <- paste(
  "The penalised likelihood then has no finite maximum, and the FMLE used is",
  "where the search from the nominal values stopped.")

app_note_accuracy <- function(d) {
  if (!.app_exact_m3(d)) return(NULL)
  t <- d$s5$M3$trials
  if (is.null(t)) return(NULL)
  t <- t[t$method == "FMLE", ]
  if (!length(t$eff_low)) return(NULL)
  share <- vapply(split(t$eff_low == 0, t$n), mean, numeric(1))
  if (!any(share > 0)) return(NULL)
  paste0("M3: the share of trials with no success at the lowest dose is ",
         paste0(.app_pct(share), " (n = ", names(share), ")", collapse = ", "),
         ". ", .app_no_maximum)
}

# Cells of the misspecified-model study in which no trial was accepted, and a
# true OBD that does not exist: both leave empty entries
# A remark that holds for one of several working pairs names it. That nothing is
# misspecified is said only when every working pair is the truth; `complete` is
# FALSE while ticked pairs are still missing from the results.
app_note_model <- function(d, complete = TRUE) {
  cells <- if (is.null(d$cells)) list(d) else d$cells
  out <- unique(unlist(lapply(cells, function(x)
    .app_note_pair(x, if (!is.null(d$cells)) pf_link_names(.pf_pair(x))))))
  same <- vapply(cells, function(x) {
    links <- sub("^\\S+: (\\S+).*", "\\1", x$s62$models$model[1:2])
    identical(links[1], links[2])
  }, logical(1))
  if (complete && all(same))
    out <- c(out, paste0("The truth and the working model have the same links, ",
                         "so nothing is misspecified."))
  if (length(out)) out else NULL
}

.app_note_pair <- function(d, pair = NULL) {
  out <- character(0)
  s <- sec62_simulation(d)
  none <- s[!is.na(s$pr_acc) & s$pr_acc == 0, ]
  if (nrow(none))
    out <- c(out, paste0(
      if (is.null(pair)) "For " else
        paste0("For the working pair ", pair, " (toxicity/efficacy), for "),
      paste0(none$scheme, " at n = ", none$n, collapse = "; "),
      " no trial was accepted. Their errors and efficiencies are left empty."))
  obd <- d$s62$models$OBD[1]
  if (is.na(obd))
    out <- c(out, paste0(
      "The true OBD is not inside the search range, so the OBD results are ",
      "left empty."))
  out
}

app_note_parameters <- function(d) {
  out <- character(0)
  for (m in names(d$s61)) {
    u <- d$s61[[m]]
    all_ids <- unique(u$targets[c("delta", "id")])
    missing <- all_ids[!paste(all_ids$delta, all_ids$id) %in%
                         paste(u$designs$delta, u$designs$id), ]
    if (!nrow(missing)) next
    by <- split(missing$id, missing$delta)
    out <- c(out, paste0(
      "No D-optimal design exists under ", m, " for the true set(s) ",
      paste0(vapply(by, paste, character(1), collapse = ", "),
             " (\u03b4 = ", names(by), ")", collapse = "; "),
      ". Efficiency and oracle results are left empty there."))
  }
  t <- d$s61$M3$trials
  if (.app_exact_m3(d) && length(t$eff_low) && any(t$eff_low == 0))
    out <- c(out, paste0(
      "M3: ", .app_pct(mean(t$eff_low == 0)), " of these trials had no ",
      "success at the lowest dose. ", .app_no_maximum))
  if (length(out)) out else NULL
}

