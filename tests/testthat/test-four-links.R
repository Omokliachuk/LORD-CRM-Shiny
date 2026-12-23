# The engine has four efficacy links, and M3 is the Cauchy link.
suppressWarnings(suppressPackageStartupMessages(library(tidyverse)))
for (f in c("dose_sim_v2.R", "robustness.R", "paper_sim.R"))
  source(file.path("../..", f), local = TRUE)

test_that("the registry holds the four links and nothing else", {
  expect_identical(names(CR_MODELS), c("M1", "M2", "M3", "M4"))
  expect_identical(CR_MODELS$M3$label, "Cauchy")
  expect_identical(CR_MODELS$M3$glm_link, "cauchit")
  expect_identical(CR_MODELS$M3$G(1.5), stats::pcauchy(1.5))
  expect_null(PAPER$m3_link)
})

test_that("nothing of the dropped link is left in what is shipped", {
  files <- file.path("../..", c("app.R", list.files("../..", "^shiny_.*\\.R$"),
    "dose_sim_v2.R", "robustness.R", "paper_sim.R", "paper_figs.R",
    "run_study.R", "native/fmle_fast.c", "README.md", "docs/CHANGES.md"))
  dropped <- paste0("M3C|M3_SMOOTH|m3_link|fit_eff_optim|z_lower|z_search|",
                    "[Ee]xponential link|\"Exponential|M3 exponential")
  for (f in files[file.exists(files)]) {
    hit <- grep(dropped, readLines(f, warn = FALSE, encoding = "UTF-8"))
    expect_identical(hit, integer(0), label = paste(basename(f), "lines"))
  }
})
