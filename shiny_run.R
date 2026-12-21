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
  nsim = 500, seed = PAPER$seed)

# The three studies behind the result steps, and the order they are run in:
# the slow one last, so that the others appear early
APP_PARTS <- list(s5  = paste0("s5_", PAPER_MODELS),
                  s62 = "s62",
                  s61 = paste0("s61_", PAPER_MODELS))
APP_UNITS <- unlist(APP_PARTS, use.names = FALSE)

# Results are kept by their inputs and by the engine's own fingerprint; a commit
# that leaves the engine alone must not make them look out of date
APP_CODE_ID <- "app"
APP_SOURCES <- c("dose_sim_v2.R", "robustness.R", "paper_sim.R")

# The range in which target doses are searched, for the truth and for every
# estimate (get_target_doses(), targets_from_truth()). An acceptance window
# that leaves it would turn acceptable estimates into missing ones.
APP_SEARCH <- c(-15, 20)

# ---- inputs -----------------------------------------------------------------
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
  s
}

app_check_nsim <- function(nsim) {
  if (length(nsim) != 1 || !is.numeric(nsim) || !is.finite(nsim) ||
      nsim != round(nsim) || nsim < 1 || nsim > 100000)
    stop("Give the number of trials, from 1 to 100000.", call. = FALSE)
  as.integer(nsim)
}

# A reason why no run is possible at the nominal values, or NULL
app_design_problem <- function(s) {
  if (s$window[1] < APP_SEARCH[1] || s$window[2] > APP_SEARCH[2])
    return(paste0(
      "Estimated target doses are accepted within one dose range outside the ",
      "doses under study, here ", format(round(s$window[1], 2)), " to ",
      format(round(s$window[2], 2)), ". Target doses are only searched from ",
      APP_SEARCH[1], " to ", APP_SEARCH[2],
      " (log-dose), the search range. Narrow the dose range."))
  models <- c(setNames(as.list(paper_model_keys(s)), PAPER_MODELS),
              list("probit/probit" = with_tox_link("M2", "probit")))
  bad <- names(models)[vapply(models, function(m)
    is.null(.paper_lord_or_null(s$theta0, m, s)), logical(1))]
  if (!length(bad)) return(NULL)
  paste0("No D-optimal design exists at these values for ",
         paste(bad, collapse = ", "),
         ". Change the model values or the dose range.")
}

# D-optimal designs for the four models, M3 being the link the settings name
app_designs <- function(s)
  solve_dlord_all(s$theta0, s$x_L, s$Gamma, paper_model_keys(s), x_U = s$x_U)

# ---- result folders -----------------------------------------------------------
app_root <- function() getOption("lord.results", "results/app")

app_run_id <- function(s, nsim) {
  text <- c(deparse(s[sort(names(s))], control = "digits17"),
            as.character(as.integer(nsim)), .paper_source_id(APP_SOURCES))
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(text, tmp)
  substr(unname(tools::md5sum(tmp)), 1, 16)
}

app_run_dir <- function(root, s, nsim) file.path(root, app_run_id(s, nsim))

# Which studies are complete in a folder
app_done <- function(dir)
  vapply(APP_PARTS, function(units)
    all(file.exists(file.path(dir, units, "manifest.dcf"))), logical(1))

# ---- the background run ---------------------------------------------------------
# One at a time, shared by every page of this app process
APP_JOBS <- new.env()

app_run_args <- function(dir, nsim, cores) {
  c("paper_sim.R", "--out", dir, "--nsim", as.character(app_check_nsim(nsim)),
    "--units", paste(APP_UNITS, collapse = ","),
    "--settings", file.path(dir, "settings.rds"), "--code-id", APP_CODE_ID,
    if (isTRUE(is.finite(cores)))
      c("--cores", as.character(max(1L, as.integer(cores)))))
}

app_running <- function()
  !is.null(APP_JOBS$current) && APP_JOBS$current$proc$is_alive()

app_start <- function(dir, s, nsim, cores) {
  if (app_running()) stop("A run is already going. Stop it first.",
                          call. = FALSE)
  args <- app_run_args(dir, nsim, cores)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(s, file.path(dir, "settings.rds"))
  exe <- file.path(R.home("bin"),
                   if (.Platform$OS.type == "windows") "Rscript.exe"
                   else "Rscript")
  proc <- processx::process$new(exe, args, stdout = file.path(dir, "run.log"),
                                stderr = "2>&1", cleanup_tree = TRUE)
  APP_JOBS$current <- list(proc = proc, dir = dir)
  invisible(dir)
}

app_stop <- function() {
  if (app_running()) APP_JOBS$current$proc$kill_tree()
  invisible()
}

# The log of a run, in words
app_progress <- function(lines) {
  done <- sum(grepl("^== \\S+:? (done|already done)", lines))
  last <- utils::tail(grep("^(== |parameter study|functional form)", lines,
                           value = TRUE), 1)
  if (!length(last)) return("Starting.")
  count <- sprintf("%d of %d parts done.", done, length(APP_UNITS))
  if (done >= length(APP_UNITS)) return(count)
  now <- if (startsWith(last, "parameter study")) {
    at <- regmatches(last, regexec("parameter study: (\\S+), truth (\\d+)", last))[[1]]
    sprintf("Misspecified parameters, model %s, set %s of 17", at[2], at[3])
  } else if (startsWith(last, "functional form")) {
    "Misspecified model"
  } else {
    unit <- APP_UNITS[done + 1]
    if (startsWith(unit, "s5_"))
      paste0("Accuracy, model ", sub("s5_", "", unit))
    else if (unit == "s62") "Misspecified model"
    else paste0("Misspecified parameters, model ", sub("s61_", "", unit))
  }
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
app_note_model <- function(d) {
  out <- character(0)
  s <- sec62_simulation(d)
  none <- s[!is.na(s$pr_acc) & s$pr_acc == 0, ]
  if (nrow(none))
    out <- c(out, paste0(
      "For ", paste0(none$scheme, " at n = ", none$n, collapse = "; "),
      " no trial was accepted. Their errors and efficiencies are left empty."))
  obd <- d$s62$models$OBD[1]
  if (is.na(obd))
    out <- c(out, paste0(
      "The true OBD is not inside the search range, so the OBD results are ",
      "left empty."))
  if (length(out)) out else NULL
}

app_note_parameters <- function(d) {
  out <- character(0)
  for (m in PAPER_MODELS) {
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
