# =============================================================================
# app.R — Shiny wrapper for dose_sim_v2.R
# =============================================================================
# Place this file in the same directory as dose_sim_v2.R, then:
#   shiny::runApp()
#
# Missing packages are installed on first launch; the list lives in
# shiny_deps.R, sourced immediately below.
# =============================================================================

# Dependencies first, before anything else in this file: it installs whatever is
# missing and attaches the lot, so the source() calls further down cannot fail
# on a package that was never there. Uses base R only, hence safe to source on a
# machine with nothing but R installed.
source("shiny_deps.R", local = TRUE, echo = FALSE)

# ---------------------------------------------------------------------------
# EXTRA_OUTPUTS — show the output tabs that have no counterpart in the paper's
# Sections 1-3.
#
#   TRUE   every tab.
#   FALSE  paper-only: hides "Theta plots", "Target plots",
#          "π curves - empirical" and "Log", leaving the eight tabs that
#          reproduce Figures 1-8 plus the OC table (whose summaries the paper
#          places in its Supplementary Materials).
#
# Read by shiny_ui.R when the tabset is built and by shiny_server.R, which
# drops the hidden "π curves - empirical" tab's `band_range` slider from the
# undo history and the scenario format — the widget does not exist in that
# configuration, so tracking it would record a NULL.
#
# Defined HERE rather than in shiny_const.R because it must exist before
# shiny_ui.R is sourced, and shiny_const.R is itself one of the sourced files.
# (The acceptance rule lives in dose_sim_v2.R instead: it changes what the
# engine computes, not what the app displays.)
EXTRA_OUTPUTS <- FALSE

# ---------------------------------------------------------------------------
# Load order matters and is not alphabetical, which is why these are explicit
# source() calls rather than Shiny's auto-sourced R/ directory:
#   shiny_deps.R   -> packages (already sourced at the top; must precede all)
#   dose_sim_v2.R  -> engine (CR_MODELS, default_worker_cores, solvers, plots)
#   robustness.R   -> the true mechanism, when it differs from the design model
#   paper_figs.R   -> Figures 3-8 and Tables 2-4 of Sections 5-7
#   shiny_paper.R  -> the page that shows them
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
source("robustness.R",  local = TRUE, echo = FALSE)
source("shiny_const.R",  local = TRUE, echo = FALSE)
source("paper_figs.R",   local = TRUE, echo = FALSE)
source("shiny_paper.R",  local = TRUE, echo = FALSE)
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
