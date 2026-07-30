# =============================================================================
# app.R — Shiny wrapper for dose_sim_v2.R
# =============================================================================
# Place this file in the same directory as dose_sim_v2.R, then:
#   shiny::runApp()
#
# Required packages:
#   shiny, DT, rhandsontable, shinybusy
#   plus whatever dose_sim_v2.R already needs
#     (tidyverse, doParallel, foreach, detectseparation)
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(DT)
  library(rhandsontable)
  library(shinybusy)
  library(ggplot2)
  library(dplyr)
})

# ---------------------------------------------------------------------------
# Load order matters and is not alphabetical, which is why these are explicit
# source() calls rather than Shiny's auto-sourced R/ directory:
#   dose_sim_v2.R  -> engine (CR_MODELS, default_worker_cores, solvers, plots)
#   shiny_const.R  -> defaults + model_choices, built FROM CR_MODELS
#   shiny_ui.R     -> `ui`, evaluated at load time, reads those constants
#   shiny_server.R -> `server`, a function definition only
#
# local = TRUE on every call: Shiny evaluates app.R in a private environment,
# not .GlobalEnv. echo = FALSE keeps the console clean (echo is per-call and
# is not inherited from however app.R itself was sourced).
# ---------------------------------------------------------------------------
# Source the simulation engine (execution block is gated by `if (FALSE)`,
# so this only defines functions).
source("dose_sim_v2.R", local = TRUE, echo = FALSE, print.eval = TRUE, keep.source = TRUE)
source("shiny_const.R",  local = TRUE, echo = FALSE)
source("shiny_ui.R",     local = TRUE, echo = FALSE)
source("shiny_server.R", local = TRUE, echo = FALSE)

# ──────────────────────────────────────────────────────────────
# Surface reactive errors in the UI. NOTE: warn = 1 (print warnings), NOT
# warn = 2 — the latter converts every benign ggplot "removed N rows" warning
# (blank/out-of-range data points) into a fatal render error, which is too
# brittle for an interactive app. Warnings still appear in the console/log.
# Set to 2 temporarily if you need to hunt a specific warning during debugging.
if (packageVersion("shiny") >= "1.7") {
  options(shiny.printReactiveErrors = TRUE)
}
options(warn = 1)
# ──────────────────────────────────────────────────────────────


shinyApp(ui, server)
