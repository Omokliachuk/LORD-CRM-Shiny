# shiny_run.R — inputs, result folders and the background run of the app
# =============================================================================
# The page holds one set of inputs. Each set has its own folder of results
# (app_run_dir), filled by paper_sim.R in a separate R process, so a run never
# overwrites another and the page stays usable while it works.
# Needs paper_sim.R.
# =============================================================================

APP_DEFAULTS <- list(
  theta1 = PAPER$theta0[1], theta2 = PAPER$theta0[2],
  theta3 = PAPER$theta0[3], theta4 = PAPER$theta0[4],
  Gamma = PAPER$Gamma, Delta = PAPER$Delta, x_L = PAPER$x_L, x_U = PAPER$x_U,
  n_acc = paste(PAPER$n_s5, collapse = ", "), n_par = PAPER$n_s61,
  n_mod = paste(PAPER$n_s62, collapse = ", "),
  nsim = 500, seed = PAPER$seed,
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

# Results are kept by their inputs and by the engine's own fingerprint; a commit
# that leaves the engine alone must not make them look out of date
APP_CODE_ID <- "app"
APP_SOURCES <- c("dose_sim_v2.R", "robustness.R", "paper_sim.R",
                  "native/fmle_fast.c")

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

app_check_nsim <- function(nsim) {
  if (length(nsim) != 1 || !is.numeric(nsim) || !is.finite(nsim) ||
      nsim != round(nsim) || nsim < 1 || nsim > 100000)
    stop("Give the number of trials, from 1 to 100000.", call. = FALSE)
  as.integer(nsim)
}

app_check_cores <- function(cores) {
  # empty means the run's own default
  if (is.null(cores) || (length(cores) == 1 && is.na(cores)))
    return(NA_integer_)
  most <- parallel::detectCores()
  if (is.na(most)) most <- Inf
  if (length(cores) != 1 || !is.numeric(cores) || cores != round(cores) ||
      cores < 1 || cores > most)
    stop("CPU cores: give a whole number from 1 to ", most,
         ", or leave it empty.", call. = FALSE)
  as.integer(cores)
}

# The target doses at the model values under one pair of links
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

# ---- result folders -----------------------------------------------------------
app_root <- function() getOption("lord.results", "results/app")

.APP_KEYS <- c("theta0", "Gamma", "Delta", "x_L", "x_U", "window", "seed",
               "m3_link", "tox_link")
.APP_PART_KEYS <- list(s5 = "n_s5", s61 = c("n_s61", "deltas", "delta_sim"),
                       s62 = c("n_s62", "work_eff", "true_tox", "true_eff"))

# `part` is a study of one cell, or "all" for the whole set of inputs
app_run_id <- function(s, nsim, part = "all") {
  keys <- c(.APP_KEYS, if (part == "all")
                         c(setdiff(unlist(.APP_PART_KEYS), "work_eff"), "eff")
                       else .APP_PART_KEYS[[part]])
  text <- c(part, deparse(s[sort(unname(keys))], control = "digits17"),
            as.character(as.integer(nsim)), .paper_source_id(APP_SOURCES))
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(text, tmp)
  substr(unname(tools::md5sum(tmp)), 1, 16)
}

# The folder of each study, for the first ticked pair
app_run_dir <- function(root, s, nsim) {
  cell <- app_cell(s, s$tox_link[1], app_models(s)[1])
  vapply(setNames(names(APP_PARTS), names(APP_PARTS)), function(p)
    file.path(root, app_run_id(cell, nsim, p)), character(1))
}

# Every piece of a selection and where it is kept: one row per study and pair,
# in the order they are run
app_plan <- function(root, s, nsim) {
  one <- function(part, tox, eff) {
    model <- part == "s62"
    cell  <- app_cell(s, tox, if (model) eff else "M1")
    data.frame(part = part, tox = tox, eff = eff,
               unit = if (model) "s62" else paste0(part, "_", eff),
               dir  = file.path(root, app_run_id(cell, nsim, part)))
  }
  do.call(rbind, lapply(names(APP_PARTS), function(p)
    do.call(rbind, lapply(s$tox_link, function(t)
      do.call(rbind, lapply(app_models(s), function(e) one(p, t, e)))))))
}

.app_made <- function(plan)
  vapply(seq_len(nrow(plan)), function(i)
    .app_is_cell(file.path(plan$dir[i], plan$unit[i]), plan$part[i],
                 plan$tox[i], plan$eff[i]), logical(1))

# Which studies are complete
app_done <- function(plan) {
  made <- .app_made(plan)
  vapply(setNames(names(APP_PARTS), names(APP_PARTS)), function(p)
    all(made[plan$part == p]), logical(1))
}

# The rows that can be shown: accuracy and parameters once a study is complete,
# the misspecified model pair by pair
app_ready <- function(plan) {
  done <- app_done(plan)
  plan[.app_made(plan) & (plan$part == "s62" | done[plan$part]), ]
}

# ---- the background run ---------------------------------------------------------
# One at a time, shared by every page of this app process
APP_JOBS <- new.env()

app_run_args <- function(dir, nsim, cores, units = APP_UNITS) {
  c("paper_sim.R", "--out", dir, "--nsim", as.character(app_check_nsim(nsim)),
    "--units", paste(units, collapse = ","),
    "--settings", file.path(dir, "settings.rds"), "--code-id", APP_CODE_ID,
    if (isTRUE(is.finite(cores)))
      c("--cores", as.character(max(1L, as.integer(cores)))))
}

app_running <- function()
  !is.null(APP_JOBS$current) && APP_JOBS$current$proc$is_alive()

# The job folder holds the settings and the log; the results go to the studies'
# own folders
app_job_dir <- function(root, s, nsim)
  file.path(root, paste0("job-", app_run_id(s, nsim)))

# The plan as paper_sim.R runs it: the rows that share a folder are one job
app_jobs <- function(s, plan) {
  lapply(unname(split(plan, factor(plan$dir, unique(plan$dir)))), function(g)
    list(settings = app_cell(s, g$tox[1],
                             if (g$part[1] == "s62") g$eff[1] else "M1"),
         units = g$unit, out = setNames(g$dir[1], g$part[1])))
}

app_start <- function(root, s, nsim, cores) {
  if (app_running()) stop("A run is already going. Stop it first.",
                          call. = FALSE)
  dir   <- app_job_dir(root, s, nsim)
  plan  <- app_plan(root, s, nsim)
  args  <- app_run_args(dir, nsim, cores, plan$unit)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  s$jobs <- app_jobs(s, plan)
  saveRDS(s, file.path(dir, "settings.rds"))
  exe <- file.path(R.home("bin"),
                   if (.Platform$OS.type == "windows") "Rscript.exe"
                   else "Rscript")
  proc <- processx::process$new(exe, args, stdout = file.path(dir, "run.log"),
                                stderr = "2>&1", cleanup_tree = TRUE)
  APP_JOBS$current <- list(proc = proc, dir = dir, units = plan$unit,
                           tox = if (length(s$tox_link) > 1) plan$tox)
  invisible(dir)
}

app_stop <- function() {
  if (app_running()) APP_JOBS$current$proc$kill_tree()
  invisible()
}

# The log of a run, in words
app_progress <- function(lines, units = APP_UNITS, tox = NULL) {
  done <- sum(grepl("^== \\S+:? (done|already done)", lines))
  last <- utils::tail(grep("^(== |parameter study|functional form)", lines,
                           value = TRUE), 1)
  if (!length(last)) return("Starting.")
  count <- sprintf("%d of %d parts done.", done, length(units))
  if (done >= length(units)) return(count)
  now <- if (startsWith(last, "parameter study")) {
    at <- regmatches(last, regexec("parameter study: (\\S+), truth (\\d+)", last))[[1]]
    sprintf("Misspecified parameters, model %s, set %s of 17", at[2], at[3])
  } else if (startsWith(last, "functional form")) {
    "Misspecified model"
  } else {
    unit <- units[done + 1]
    if (startsWith(unit, "s5_"))
      paste0("Accuracy, model ", sub("s5_", "", unit))
    else if (unit == "s62") "Misspecified model"
    else paste0("Misspecified parameters, model ", sub("s61_", "", unit))
  }
  if (!is.null(tox))
    now <- paste0(now, ", ", PF_TOX_NAME[[tox[done + 1]]], " toxicity")
  paste0(count, " Now: ", now, ".")
}

# ---- what the M3 results leave out, in words ------------------------------------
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

# ---- saved results ---------------------------------------------------------------
# A saved set is the data of a finished run (the unit folders of paper_sim.R) and
# the inputs that made it, nothing drawn: every figure and table is built again
# when the set is opened. Opening copies the data to the folder that belongs to
# those inputs, so the page then shows it like any run of its own.
app_saved_root <- function() getOption("lord.saved", "saved")

# The page's inputs for a settings list
app_inputs_of <- function(s, nsim) list(
  theta1 = s$theta0[1], theta2 = s$theta0[2], theta3 = s$theta0[3],
  theta4 = s$theta0[4], Gamma = s$Gamma, Delta = s$Delta,
  x_L = s$x_L, x_U = s$x_U,
  n_acc = paste(s$n_s5, collapse = ", "), n_par = s$n_s61,
  n_mod = paste(s$n_s62, collapse = ", "), nsim = nsim, seed = s$seed,
  tox_link = s$tox_link, eff = s$eff,
  deltas = paste(s$deltas, collapse = ", "), delta_sim = s$delta_sim,
  true_tox = s$true_tox, true_eff = s$true_eff)

app_save_name <- function(x) {
  x <- if (length(x) == 1 && !is.na(x)) trimws(x) else ""
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9 ._-]{0,59}$", x) || grepl("\\.\\.", x))
    stop("Give a name of 1 to 60 letters, digits, spaces, dots, hyphens or ",
         "underscores, starting with a letter or a digit.", call. = FALSE)
  x
}

.app_manifest <- function(dir, unit)
  as.list(read.dcf(file.path(dir, unit, "manifest.dcf"))[1, ])

# Do the data in the run folders belong to these settings? The manifests hold
# the values the run was made with; the sample sizes are read from the trials.
# Manifests written before the links could be chosen have the paper's.
.app_said <- function(m, k, default) if (is.null(m[[k]])) default else m[[k]]

# is the unit in `dir` the one of this cell
.app_is_cell <- function(dir, part, tox, eff) {
  if (!file.exists(file.path(dir, "manifest.dcf"))) return(FALSE)
  m <- as.list(read.dcf(file.path(dir, "manifest.dcf"))[1, ])
  identical(.app_said(m, "tox_link", "logit"), tox) &&
    (part != "s62" || identical(.app_said(m, "work_eff", "M1"), eff))
}

app_data_matches <- function(plan, s, nsim) {
  same <- function(a, b) length(a) == length(b) && all(abs(a - b) < 1e-9)
  num <- function(x) as.numeric(strsplit(x, " ")[[1]])
  sizes <- list(s5 = s$n_s5, s61 = s$n_s61, s62 = s$n_s62)
  for (i in seq_len(nrow(plan))) {
    p <- plan$part[i]; u <- plan$unit[i]
    m <- .app_manifest(plan$dir[i], u)
    ok <- identical(as.integer(m$N_sim), as.integer(nsim)) &&
      same(as.numeric(m$seed), s$seed) && same(num(m$theta0), s$theta0) &&
      same(as.numeric(m$x_L), s$x_L) && same(as.numeric(m$x_U), s$x_U) &&
      same(as.numeric(m$Gamma), s$Gamma) && same(as.numeric(m$Delta), s$Delta) &&
      same(num(m$window), s$window) &&
      .app_is_cell(file.path(plan$dir[i], u), p, plan$tox[i], plan$eff[i])
    if (ok && p == "s61")
      ok <- same(as.numeric(.app_said(m, "delta_sim", "0.2")), s$delta_sim)
    if (ok && p == "s62")
      ok <- identical(.app_said(m, "true_tox", "probit"), s$true_tox) &&
        identical(.app_said(m, "true_eff", "M2"), s$true_eff)
    if (!ok) return(FALSE)
    f <- file.path(plan$dir[i], u, "trials.csv")
    if (!file.exists(f)) f <- paste0(f, ".gz")
    if (!same(sort(unique(utils::read.csv(f)$n)), sizes[[p]])) return(FALSE)
  }
  TRUE
}

# Where a row of the plan is kept inside a saved set. One pair is kept as sets
# always were, run/<unit>; further links get a folder of their own.
.app_saved_sub <- function(plan, i) {
  if (plan$part[i] == "s62") {
    if (sum(plan$part == "s62") > 1)
      file.path(paste("s62", plan$tox[i], plan$eff[i], sep = "_"), "s62")
    else "s62"
  } else if (length(unique(plan$tox)) > 1) file.path(plan$tox[i], plan$unit[i])
  else plan$unit[i]
}

# A saved set may be passed on: its manifests keep the R version and the date,
# not the machine's name or the time of day with its time zone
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

app_save <- function(name, plan, s, nsim, root = app_saved_root(),
                     overwrite = FALSE) {
  name <- app_save_name(name)
  nsim <- app_check_nsim(nsim)
  rows <- app_ready(plan)
  if (!all(names(APP_PARTS) %in% rows$part))
    stop("Only complete results can be saved, and this run is not complete.",
         call. = FALSE)
  if (!app_data_matches(rows, s, nsim))
    stop("The results in this folder do not match the inputs, so they are not ",
         "saved.", call. = FALSE)
  target <- file.path(root, name)
  if (dir.exists(target) && !overwrite)
    stop("A saved set called '", name, "' already exists.", call. = FALSE)
  dir.create(root, showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(root, paste0(".saving-", basename(tempfile())))
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  ok <- vapply(seq_len(nrow(rows)), function(i) {
    to <- dirname(file.path(tmp, "run", .app_saved_sub(rows, i)))
    dir.create(to, showWarnings = FALSE, recursive = TRUE)
    file.copy(file.path(rows$dir[i], rows$unit[i]), to, recursive = TRUE)
  }, logical(1))
  if (!all(ok)) stop("The results could not be copied.", call. = FALSE)
  app_anonymise(tmp)
  saveRDS(list(name = name, inputs = app_inputs_of(s, nsim), nsim = nsim,
               saved = Sys.time()), file.path(tmp, "saved.rds"))
  unlink(target, recursive = TRUE)
  if (!file.rename(tmp, target))
    stop("The saved set could not be put in place.", call. = FALSE)
  invisible(target)
}

app_saved_list <- function(root = app_saved_root()) {
  none <- data.frame(name = character(0), nsim = integer(0),
                     saved = as.POSIXct(character(0)))
  if (!dir.exists(root)) return(none)
  names <- list.dirs(root, full.names = FALSE, recursive = FALSE)
  names <- names[!startsWith(names, ".") &
                   file.exists(file.path(root, names, "saved.rds"))]
  if (!length(names)) return(none)
  info <- lapply(names, function(n) readRDS(file.path(root, n, "saved.rds")))
  out <- data.frame(name = names,
                    nsim = vapply(info, function(i) as.integer(i$nsim), 1L),
                    saved = do.call(c, lapply(info, function(i) i$saved)))
  out[order(out$name != "paper", out$name), , drop = FALSE]
}

# Opens a saved set: its data go to the folder of its inputs, and the inputs
# are returned for the page to show. A set need not hold every pair of the
# misspecified model: those saved before all combinations were run hold one.
app_open <- function(name, saved_root = app_saved_root(),
                     results_root = app_root()) {
  f <- file.path(saved_root, name, "saved.rds")
  if (!nzchar(name) || !file.exists(f))
    stop("There is no saved set called '", name, "'.", call. = FALSE)
  x <- readRDS(f)
  run <- file.path(saved_root, name, "run")
  # inputs a set saved earlier does not record are the paper's
  inp <- x$inputs
  for (k in setdiff(names(APP_DEFAULTS), names(inp)))
    inp[[k]] <- APP_DEFAULTS[[k]]
  if (identical(inp$eff, "All")) inp$eff <- PAPER_MODELS
  inp$nsim <- as.integer(x$nsim)
  s <- app_settings(inp)
  plan <- app_plan(results_root, s, inp$nsim)
  # the folder of each row's data in the set, "" if it has none
  from <- vapply(seq_len(nrow(plan)), function(i) {
    places <- unique(file.path(run, c(.app_saved_sub(plan, i),
      if (plan$part[i] == "s62")
        file.path(paste("s62", plan$tox[i], plan$eff[i], sep = "_"), "s62")
      else file.path(plan$tox[i], plan$unit[i]),
      plan$unit[i])))
    hit <- Filter(function(d)
      .app_is_cell(d, plan$part[i], plan$tox[i], plan$eff[i]), places)
    if (length(hit)) hit[[1]] else ""
  }, character(1))
  if (any(!nzchar(from) & plan$part != "s62") ||
      !any(nzchar(from) & plan$part == "s62"))
    stop("The saved set '", name, "' is not complete.", call. = FALSE)
  for (i in which(nzchar(from))) {
    to <- file.path(plan$dir[i], plan$unit[i])
    if (file.exists(file.path(to, "manifest.dcf"))) next
    unlink(to, recursive = TRUE)
    dir.create(plan$dir[i], showWarnings = FALSE, recursive = TRUE)
    if (!file.copy(from[i], plan$dir[i], recursive = TRUE))
      stop("The saved results could not be copied.", call. = FALSE)
  }
  inp
}

# What the page says of the results shown. The machines, versions and times stay
# in the manifests of the set.
app_saved_info <- function(plan) {
  rows <- app_ready(plan)
  n <- .app_manifest(rows$dir[1], rows$unit[1])$N_sim
  sprintf("%s trials per scenario.", n)
}

# ---- history and log ----------------------------------------------------------
# Undo and redo over the inputs. record() takes the inputs one action changed;
# step() returns the inputs to set, or NULL when there is nothing left.
app_history <- function(max = 100) {
  past <- list(); future <- list(); now <- list()
  differs <- function(a, b, keys) keys[vapply(keys, function(k)
    !identical(as.character(a[[k]]), as.character(b[[k]])), logical(1))]
  list(
    record = function(values) {
      fresh <- setdiff(names(values), names(now))
      now[fresh] <<- values[fresh]
      if (!length(differs(now, values, names(values)))) return(FALSE)
      past <<- utils::head(c(list(now), past), max)
      future <<- list()
      now[names(values)] <<- values
      TRUE
    },
    step = function(direction) {
      from <- if (direction == "undo") past else future
      if (!length(from)) return(NULL)
      target <- from[[1]]
      if (direction == "undo") {
        past <<- past[-1]
        future <<- c(list(now), future)
      } else {
        future <<- future[-1]
        past <<- c(list(now), past)
      }
      changed <- differs(now, target, names(target))
      now <<- target
      target[changed]
    },
    clear = function() { past <<- list(); future <<- list() })
}

# "M1-M4", or "M1, M3"
.app_range <- function(i) {
  if (length(i) > 2 && all(diff(i) == 1))
    return(paste0("M", i[1], "\u2013M", i[length(i)]))
  paste0("M", i, collapse = ", ")
}

app_said_links <- function(s)
  paste("efficacy", .app_range(match(s$eff, APP_EFF)), "\u00d7 toxicity",
        .app_range(match(s$tox_link, APP_TOX)))
