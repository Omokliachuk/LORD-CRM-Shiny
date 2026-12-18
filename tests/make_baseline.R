# Writes tests/testthat/fixtures/baseline.rds from the engine AS IT WAS ON main,
# whatever is checked out now: the engine is read out of git at BASE_COMMIT.
# Run from LORD-CRM-Shiny/:  Rscript tests/make_baseline.R
# Regenerating it is only right if the intended reference behaviour changes.
BASE_COMMIT <- "5d34310"
OUT <- "tests/testthat/fixtures/baseline.rds"

suppressWarnings(suppressPackageStartupMessages({
  library(tidyverse)
  library(doParallel)
  library(foreach)
  library(detectseparation)
}))

src <- tempfile(fileext = ".R")
stopifnot(system2("git", c("show", paste0(BASE_COMMIT, ":dose_sim_v2.R")),
                  stdout = src) == 0)
main <- new.env(parent = globalenv())
sys.source(src, envir = main)

th  <- c(0.855, 0.566, -5.768, 1.0)
out <- list()
oc  <- list()
for (mk in c("M1", "M3", "M4")) {
  d   <- main$solve_dlord(th, x_L = -1.20, Gamma = 0.2, model = mk)
  sim <- main$pregenerate_datasets(N_sim = 200, n_sizes = c(30, 60), x_k = d$x,
                                   rho_k = d$rho, theta_true = th, model = mk,
                                   seed = 42)
  out[[mk]] <- bind_rows(lapply(c("MLE", "FMLE"), function(m) {
    suppressMessages(main$run_simulation(
      m, sim_data = sim, x_k = d$x, theta_true = th, Gamma = 0.2, Delta = 0.2,
      stability_lim = 30, n_cores = 2, model = mk))
  }))
  oc[[mk]] <- main$compute_oc(out[[mk]], th, 0.2, 0.2, model = mk)
}

dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
saveRDS(c(out, list(oc = oc)), OUT)
for (mk in names(out))
  cat(sprintf("%s: %d rows, %d accepted\n", mk, nrow(out[[mk]]),
              sum(out[[mk]]$exists == 1)))
cat("written:", OUT, "\n")
