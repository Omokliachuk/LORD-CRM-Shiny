# =============================================================================
# shiny_deps.R - install missing packages, then attach every one the app needs
# =============================================================================
# Sourced by app.R as its FIRST statement, before any other source() call. That
# ordering is the whole point of the file: dose_sim_v2.R attaches its own
# packages on its first line, so a missing one there would abort source() before
# anything could react. Hence the full set is declared here, the engine's four
# included. The engine keeps its own library() calls - it is also sourced
# standalone by the headless check scripts - and they are no-ops once a package
# is already attached.
#
# Nothing is exported: the two vectors below are the file's own, and app.R only
# needs the side effects (packages installed, packages attached).
#
# Load order: FIRST. Nothing here depends on any other project file, and it uses
# base R only, so it runs on a machine with nothing installed but R itself.
# =============================================================================

local({

  REQUIRED_PKGS <- c(
    "shiny", "DT", "rhandsontable", "shinybusy",   # app shell
    "tidyverse", "ggplot2", "dplyr",               # wrangling and plots
    "doParallel", "foreach",                       # parallel backend
    "detectseparation",                            # MLE existence oracle
    # Reads and writes the per-scenario output cache in Outputs/. shiny already
    # imports it, so this is never the package that triggers an install - it is
    # declared because the app calls jsonlite:: directly, and a dependency you
    # rely on but do not name is one upstream change away from breaking.
    "jsonlite"
  )
  # Not required to simulate, only to produce extras: cowplot improves the
  # multi-panel PNG downloads, and rmarkdown/knitr/pagedown render the per-run
  # PDF report. Every call site guards them with requireNamespace(), so failing
  # to install any of them costs that one feature and nothing else - which is
  # why they are here rather than above, where a failure aborts the launch.
  #
  # pagedown drives headless Chrome (or Edge) over CSS Paged Media instead of
  # going through LaTeX, and pulls chromote + websocket in itself. That is the
  # whole reason the report needs no TeX distribution; see report_render() in
  # shiny_server.R.
  # ragg is what Shiny already uses to draw plots when it is installed, and it
  # is the only device here whose font fallback covers the subscript digits in
  # the plot subtitles - so listing it keeps the report's figures identical to
  # the ones on screen rather than peppered with empty boxes.
  OPTIONAL_PKGS <- c("cowplot", "rmarkdown", "knitr", "pagedown", "ragg")

  have <- function(p) requireNamespace(p, quietly = TRUE)
  need <- REQUIRED_PKGS[!vapply(REQUIRED_PKGS, have, logical(1))]
  want <- OPTIONAL_PKGS[!vapply(OPTIONAL_PKGS, have, logical(1))]

  # Nothing to do is the usual case: return before touching repos, .libPaths()
  # or the network, so a fully provisioned machine pays nothing for this file.
  if (length(need) > 0 || length(want) > 0) {

    # With no CRAN mirror set, install.packages() opens an interactive chooser,
    # which hangs a headless launch. Pin one only if the user has not already.
    repo <- getOption("repos")["CRAN"]
    if (length(repo) == 0 || is.na(repo) || !nzchar(repo) ||
        identical(unname(repo), "@CRAN@")) {
      options(repos = c(CRAN = "https://cloud.r-project.org"))
    }

    # install.packages() needs a writable library. R's own fallback is to ask
    # "create a personal library?", which again a headless launch cannot answer,
    # so create it here instead.
    lib <- .libPaths()[1]
    if (file.access(lib, mode = 2) != 0) {
      personal <- Sys.getenv("R_LIBS_USER")
      if (nzchar(personal)) {
        dir.create(personal, recursive = TRUE, showWarnings = FALSE)
        .libPaths(c(personal, .libPaths()))
        lib <- personal
      }
    }

    if (length(need) > 0) {
      message("Installing missing package(s): ", paste(need, collapse = ", "),
              "\n  into ", lib, "\n  this runs once and may take a few minutes.")
      try(install.packages(need, lib = lib), silent = TRUE)
      still <- need[!vapply(need, have, logical(1))]
      if (length(still) > 0) {
        stop("Could not install: ", paste(still, collapse = ", "),
             ".\nInstall them by hand, then relaunch:\n  install.packages(c(",
             paste(sprintf('"%s"', still), collapse = ", "), "))",
             call. = FALSE)
      }
    }

    # Optional: report and carry on, never stop.
    if (length(want) > 0) {
      message("Installing optional package(s): ", paste(want, collapse = ", "))
      try(install.packages(want, lib = lib), silent = TRUE)
      lost <- want[!vapply(want, have, logical(1))]
      if (length(lost) > 0) {
        message("Optional package(s) unavailable, continuing without: ",
                paste(lost, collapse = ", "))
      }
    }
  }

  # Attached unconditionally, installed just now or already present. Done here
  # rather than left to each file so a missing package surfaces with its own
  # name at launch, instead of midway through a source().
  suppressPackageStartupMessages({
    library(shiny)
    library(DT)
    library(rhandsontable)
    library(shinybusy)
    library(tidyverse)
    library(ggplot2)
    library(dplyr)
    library(doParallel)
    library(foreach)
    library(detectseparation)
    library(jsonlite)
  })
})
