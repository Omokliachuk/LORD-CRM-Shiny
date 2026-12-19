# Writes tests/testthat/fixtures/server_baseline.rds: what main's SERVER stores
# after a run, with main's engine. Run from LORD-CRM-Shiny/:
#   Rscript tests/make_server_baseline.R
# Reads main through git, so it gives the same fixture from any checkout.
suppressWarnings(suppressPackageStartupMessages({
  library(tidyverse); library(doParallel); library(foreach)
  library(detectseparation); library(testthat)
  library(shiny); library(DT); library(rhandsontable); library(shinybusy)
}))

MAIN <- "5d34310"
main_env <- new.env(parent = globalenv())
main_env$EXTRA_OUTPUTS <- FALSE
for (f in c("dose_sim_v2.R", "shiny_const.R", "shiny_server.R")) {
  path <- file.path(tempdir(), paste0("main_", f))
  writeLines(system2("git", c("show", paste0(MAIN, ":", f)), stdout = TRUE),
             path, useBytes = TRUE)
  sys.source(path, envir = main_env, keep.source = FALSE)
}

helper <- new.env(parent = globalenv())
src <- readLines("tests/testthat/helper-server.R")
# Only the two helper functions; the app files come from main above.
start <- grep("^app_inputs <- function", src)
eval(parse(text = src[(start - 1):length(src)]), envir = helper)

cases <- list(
  single  = list(),
  uniform = list(run_uniform = TRUE),
  compare = list(cr_model = "COMPARE", N_sim = 40, n_vals = "30",
                 run_uniform = TRUE)
)
base <- lapply(cases, function(x) {
  r <- helper$run_app(do.call(helper$app_inputs, x), srv = main_env$server)
  list(combined = r$combined, oc = r$oc, true_targets = r$true_targets,
       cmp_oc = r$cmp$oc_all, cmp_rmse = r$cmp$rmse_all,
       design_oc = r$design_cmp$oc_all, design_rmse = r$design_cmp$rmse_all)
})
dir.create("tests/testthat/fixtures", showWarnings = FALSE, recursive = TRUE)
saveRDS(base, "tests/testthat/fixtures/server_baseline.rds", version = 2)
print(sapply(base, function(b) c(rows = nrow(b$combined), oc = nrow(b$oc),
                                 design = NROW(b$design_oc))))
