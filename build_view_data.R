# build_view_data.R — the data of the view-only app, from finished runs
# =============================================================================
# usage:  Rscript build_view_data.R <runs dir> [cores]
# <runs dir> holds s5/<tox>_<eff>/s5_<eff>, s61/<tox>_<eff>/s61_<eff> and
# s62/<tox>_<work>__<truetox>_<trueeff>/s62, as paper_sim.R wrote them.
#
# The trial rows (about 1 GB) are replaced by the summary the figures and tables
# are drawn from. The summaries are computed by the app's own functions, so the
# view-only app shows what the full app would show for the same runs.
# =============================================================================
args <- commandArgs(TRUE)
src <- normalizePath(args[1], winslash = "/")
cores <- if (length(args) > 1) as.integer(args[2]) else 1L
here <- getwd()

one <- function(folder, src, here) {
  setwd(here)
  if (!exists("load_paper")) {
    suppressWarnings(suppressPackageStartupMessages(source("shiny_deps.R")))
    for (f in c("dose_sim_v2.R", "robustness.R", "paper_sim.R", "paper_figs.R",
                "shiny_run.R")) source(f)
  }
  study <- dirname(folder); key <- basename(folder)
  unit <- list.files(file.path(src, folder))
  stopifnot(length(unit) == 1)
  eff <- sub("^[^_]+_", "", unit)
  d <- load_paper(file.path(src, folder), parts = study,
                  models = if (study == "s62") PF_MODELS else eff)
  summary <- switch(study, s5 = sec5_summary(d), s61 = sec61_simulation(d),
                    s62 = sec62_simulation(d))
  # the app reads all efficacy models of one toxicity link from one folder
  place <- if (study == "s62") key else sub("_.*$", "", key)
  to <- file.path("data", study, place, unit)
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  from <- file.path(src, folder, unit)
  keep <- setdiff(list.files(from), c("trials.csv", "trials.csv.gz"))
  stopifnot(file.copy(file.path(from, keep), to, overwrite = TRUE))
  utils::write.csv(summary, file.path(to, "summary.csv"), row.names = FALSE)
  app_anonymise(to)
  TRUE
}

folders <- unlist(lapply(c("s5", "s61", "s62"), function(s)
  file.path(s, list.files(file.path(src, s)))))
unlink("data", recursive = TRUE)
if (cores > 1) {
  cl <- parallel::makeCluster(cores)
  done <- parallel::parLapplyLB(cl, folders, one, src = src, here = here)
  parallel::stopCluster(cl)
} else done <- lapply(folders, one, src = src, here = here)
cat(sum(unlist(done)), "of", length(folders), "units written to data/\n")
