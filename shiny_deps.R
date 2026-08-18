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
# Nothing is exported: the vectors below are the file's own, and app.R only
# needs the side effects (packages installed, packages attached).
#
# Load order: FIRST. Nothing here depends on any other project file, and it uses
# base R only, so it runs on a machine with nothing installed but R itself.
#
# -----------------------------------------------------------------------------
# WHY THIS FILE CHECKS MORE THAN "IS IT INSTALLED"
#
# A package can be installed and still be unusable, because ITS OWN dependency
# is too old. That is not hypothetical: this app shipped with `servr 0.33`
# (which declares `xfun (>= 0.58)`) sitting next to `xfun 0.56`, and the result
# was that the app launched perfectly, ran a full simulation, rendered the
# report, and only then died inside pagedown::chrome_print() - which calls
# servr::random_port() - with
#
#     namespace 'xfun' 0.56 is already loaded, but >= 0.58 is required
#
# a message naming a package this codebase never mentions. install.packages()
# had done nothing wrong: it resolved `servr` to the current CRAN version and
# left `xfun` at the binary that was already there. A different PC is simply a
# fresh roll of that dice, which is why this looked like a "it broke when I
# moved it" bug.
#
# So the checks here come in three layers:
#
#   1. INSTALLED  - is the package on disk at all.
#   2. SATISFIED  - are the version floors in its own DESCRIPTION met. This is
#                   done by READING DESCRIPTION files, never by loading, for the
#                   reason in the next paragraph.
#   3. LOADABLE   - does requireNamespace() actually succeed. The only test that
#                   is conclusive, but it must come last.
#
# Layer 2 exists because layer 3 has a trap: a failed requireNamespace() leaves
# the TOO-OLD dependency loaded in the session. Installing the fix then cannot
# take effect until R restarts, so a check that leads with requireNamespace()
# can diagnose the problem but can never repair it on the same launch. Reading
# DESCRIPTION touches no namespace, so the repair still works first time.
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
  # going through LaTeX. That is the whole reason the report needs no TeX
  # distribution; see report_generate() in shiny_server.R.
  # ragg is what Shiny already uses to draw plots when it is installed, and it
  # is the only device here whose font fallback covers the subscript digits in
  # the plot subtitles - so listing it keeps the report's figures identical to
  # the ones on screen rather than peppered with empty boxes.
  #
  # servr and websocket are pagedown's, not ours, and are named here for the
  # same reason jsonlite is named above: chrome_print() calls servr::random_port
  # DIRECTLY, so servr's health is our problem whether or not we import it.
  # requireNamespace("pagedown") succeeds while servr is broken, because
  # pagedown's own namespace loads fine and servr is only reached at print time.
  OPTIONAL_PKGS <- c("cowplot", "rmarkdown", "knitr", "pagedown", "ragg",
                     "servr", "websocket")

  ALL_PKGS <- c(REQUIRED_PKGS, OPTIONAL_PKGS)

  # ---- Layer 1 and 2: on-disk checks that load nothing ---------------------
  ver <- function(p) tryCatch(utils::packageVersion(p), error = function(e) NULL)

  # The names of `p`'s declared dependencies that are absent, or present below
  # the version floor `p` asks for. Reads DESCRIPTION; loads no namespace.
  unmet_deps <- function(p) {
    d <- tryCatch(utils::packageDescription(p), error = function(e) NULL)
    if (!is.list(d)) return(character(0))
    spec <- c(d[["Depends"]], d[["Imports"]])
    spec <- spec[!is.na(spec) & nzchar(spec)]
    if (length(spec) == 0) return(character(0))
    entries <- trimws(unlist(strsplit(paste(spec, collapse = ","), ",")))
    bad <- character(0)
    for (e in entries[nzchar(entries)]) {
      m    <- regexec("^([A-Za-z][A-Za-z0-9._]*)[^(]*(\\(\\s*>=\\s*([^)]+)\\))?", e)
      part <- regmatches(e, m)[[1]]
      nm   <- if (length(part) >= 2) part[2] else ""
      floor_ <- if (length(part) >= 4) trimws(part[4]) else NA_character_
      # R itself is not something this file can install.
      if (!nzchar(nm) || identical(nm, "R")) next
      have <- ver(nm)
      if (is.null(have)) { bad <- c(bad, nm); next }
      if (!is.na(floor_) && nzchar(floor_) &&
          utils::compareVersion(as.character(have), floor_) < 0) {
        bad <- c(bad, nm)
      }
    }
    unique(bad)
  }

  # "" when healthy, otherwise why not. Never loads the package.
  ailment <- function(p) {
    if (is.null(ver(p))) return("not installed")
    u <- unmet_deps(p)
    if (length(u) > 0) return(paste0("needs a newer ", paste(u, collapse = ", ")))
    ""
  }

  status <- vapply(ALL_PKGS, ailment, character(1))
  sick   <- ALL_PKGS[nzchar(status)]
  # The unmet dependencies themselves, named explicitly in the install set. It
  # is not enough to reinstall the package that complained: `servr` was already
  # current, and it was `xfun` that had to move.
  culprits <- unique(unlist(lapply(ALL_PKGS, function(p)
    if (is.null(ver(p))) character(0) else unmet_deps(p))))
  todo <- unique(c(sick, culprits))

  # Nothing to do is the usual case: return before touching repos, .libPaths()
  # or the network, so a fully provisioned machine pays nothing for this file.
  if (length(todo) > 0) {

    for (p in sick) message("Dependency problem: ", p, " - ", status[[p]], ".")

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

    message("Installing/updating package(s): ", paste(todo, collapse = ", "),
            "\n  into ", lib, "\n  this may take a few minutes.")
    try(install.packages(todo, lib = lib), silent = TRUE)

    # Re-checked on disk, still without loading, so this reports what the NEXT
    # launch will see rather than what this session happens to have cached.
    left <- ALL_PKGS[nzchar(vapply(ALL_PKGS, ailment, character(1)))]
    if (length(left) > 0) {
      message("Still unresolved after install: ", paste(left, collapse = ", "),
              ".\n  Try install.packages(c(",
              paste(sprintf('"%s"', left), collapse = ", "),
              ")) by hand, or update.packages(ask = FALSE).",
              # The commonest reason an install "succeeds" and changes nothing.
              # Windows will not replace a DLL that any process has open, and
              # install.packages() reports that as a WARNING ("cannot remove
              # prior installation of package 'x'" / "restored 'x'"), not an
              # error - so the install looks fine and the version does not move.
              # Worth saying out loud: this app spawns parallel workers, so the
              # machine can easily have several R processes holding the file.
              if (.Platform$OS.type == "windows")
                "\n  On Windows a package cannot be replaced while another R
  process has it loaded, and install.packages() reports that only as a
  warning. Close every other R/RStudio session (and any running copy of
  this app), then relaunch." else "")
    }
  }

  # ---- Layer 3: the conclusive test ---------------------------------------
  # requireNamespace() is the only check that proves a package will actually
  # work. It comes last precisely because it is the one with side effects.
  loadable <- function(p) isTRUE(suppressWarnings(
    suppressMessages(requireNamespace(p, quietly = TRUE))))

  dead_req <- REQUIRED_PKGS[!vapply(REQUIRED_PKGS, loadable, logical(1))]
  if (length(dead_req) > 0) {
    stop("Cannot start: required package(s) will not load: ",
         paste(dead_req, collapse = ", "),
         ".\nIf they ARE installed this is a version conflict - run",
         "\n  update.packages(ask = FALSE)\nthen restart R and relaunch.",
         call. = FALSE)
  }

  # Optional failures are REPORTED LOUDLY BUT NEVER FATAL. Refusing to start
  # because cowplot is missing would be a worse failure than the silent one this
  # file exists to prevent: the simulation, which is the point of the app, needs
  # none of these. What matters is that the user learns at LAUNCH which feature
  # is unavailable, instead of after a multi-minute run.
  dead_opt <- OPTIONAL_PKGS[!vapply(OPTIONAL_PKGS, loadable, logical(1))]
  if (length(dead_opt) > 0) {
    lost <- character(0)
    if (any(c("rmarkdown", "knitr", "pagedown", "servr", "websocket") %in% dead_opt))
      lost <- c(lost, "the per-run PDF report")
    if ("cowplot" %in% dead_opt) lost <- c(lost, "multi-panel PNG downloads")
    if ("ragg"    %in% dead_opt) lost <- c(lost, "subscript glyphs in plot subtitles")
    message("\n*** Optional package(s) unavailable: ",
            paste(dead_opt, collapse = ", "), "\n*** Unavailable this session: ",
            paste(lost, collapse = "; "),
            "\n*** The app runs normally otherwise.",
            if (length(todo) > 0)
              "\n*** Some were just installed - RESTART R, because the old
*** version is already loaded in this session." else "",
            "\n")
  }

  # ---- Report toolchain: the parts that are not R packages ----------------
  # pandoc and a Chromium-family browser are the other two links in the report
  # chain, and neither is installable from here. Reported at launch for the same
  # reason as the above: this is the check that would have turned "it broke when
  # I moved PCs" into one line in the log. Entirely guarded - a machine missing
  # every optional package still reaches the end of this file.
  if (length(dead_opt) == 0) {
    pandoc  <- tryCatch(rmarkdown::pandoc_available(), error = function(e) FALSE)
    browser <- tryCatch(pagedown::find_chrome(), error = function(e) NULL)
    if (!isTRUE(pandoc))
      message("Note: pandoc not on PATH. The app also looks inside the copies ",
              "shipping with RStudio and Quarto at report time; if neither is ",
              "installed, the PDF report will be skipped with a message.")
    if (is.null(browser) || !nzchar(browser))
      message("Note: no Chrome/Chromium/Edge found. The PDF report will fall ",
              "back to writing HTML into Reports/.")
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
    # jsonlite is DELIBERATELY NOT ATTACHED, though it is required and installed
    # above. It exports validate(), which masks shiny::validate() when attached
    # after shiny — and every validate(need(...)) in the app then throws
    # "is.character(txt) is not TRUE" or "unused argument (need(...))", taking
    # out the two analytic figures that need no run at all. The app only ever
    # calls jsonlite:: namespaced (the Outputs cache codec), so attaching it buys
    # nothing. If it ever must be attached, attach it BEFORE shiny.
  })
})
