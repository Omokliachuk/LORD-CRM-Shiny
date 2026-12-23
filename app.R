# =============================================================================
# app.R — the view-only Shiny app (no simulations are run)
# =============================================================================
# From this folder:  shiny::runApp()
# Missing packages are installed on first launch; the list is in shiny_deps.R.
# =============================================================================

# Dependencies first: it installs what is missing and attaches the lot, so the
# source() calls below cannot fail on a package that was never there.
source("shiny_deps.R", local = TRUE, echo = FALSE)

# Explicit source() calls, because the order matters:
#   dose_sim_v2.R  -> engine (models, design solver, estimators, design plots)
#   robustness.R   -> the true mechanism, when it differs from the design's
#   paper_sim.R    -> the simulation studies behind the result steps
#   paper_figs.R   -> their figures and tables
#   shiny_run.R    -> inputs and the shipped results
#   shiny_ui.R     -> `ui`
#   shiny_server.R -> `appServer`
source("dose_sim_v2.R", local = TRUE, echo = FALSE, keep.source = TRUE)
for (file in c("robustness.R", "paper_sim.R", "paper_figs.R", "shiny_run.R",
               "shiny_ui.R", "shiny_server.R"))
  source(file, local = TRUE, echo = FALSE)

# errors in reactives are printed to the console; warnings stay warnings
options(shiny.printReactiveErrors = TRUE, warn = 1)

shinyApp(ui, appServer)
