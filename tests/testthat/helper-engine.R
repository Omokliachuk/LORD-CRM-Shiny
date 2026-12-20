# Loads the engine for the tests the way app.R does: into a private environment,
# not .GlobalEnv, so run_simulation()'s worker packing is exercised too.
suppressWarnings(suppressPackageStartupMessages({
  library(tidyverse)
  library(doParallel)
  library(foreach)
  library(detectseparation)
}))

source("../../dose_sim_v2.R", local = TRUE)
if (file.exists("../../robustness.R")) source("../../robustness.R", local = TRUE)

# Scenario A nominal vector.
TH0 <- c(0.855, 0.566, -5.768, 1.0)

# run_simulation() reports each block with message(); keep test output readable.
sim_quiet <- function(...) suppressMessages(run_simulation(...))

# The fixture's pipeline on the CURRENT engine. tests/make_baseline.R runs the
# same steps on main's engine; change one only together with the other.
baseline_inputs <- function(mk) {
  d   <- solve_dlord(TH0, x_L = -1.20, Gamma = 0.2, model = mk)
  sim <- pregenerate_datasets(N_sim = 200, n_sizes = c(30, 60), x_k = d$x,
                              rho_k = d$rho, theta_true = TH0, model = mk,
                              seed = 42)
  list(d = d, sim = sim)
}
baseline_pipeline <- function(mk) {
  inp <- baseline_inputs(mk); d <- inp$d; sim <- inp$sim
  bind_rows(lapply(c("MLE", "FMLE"), function(m) {
    sim_quiet(m, sim_data = sim, x_k = d$x, theta_start = TH0,
              Gamma = 0.2, Delta = 0.2, stability_lim = 30, n_cores = 2,
              model = mk)
  }))
}

# The one place this branch is meant to differ from main: main's M3 MLE stopped
# at infeasible estimates (see test-estimation.R). Drops those rows, and only
# those, before a comparison with a fixture produced by main's engine.
without_m3_mle <- function(x) {
  if (!is.data.frame(x) || !all(c("model", "method") %in% names(x))) return(x)
  x[!(x$model == "M3" & x$method == "MLE"), ]
}
