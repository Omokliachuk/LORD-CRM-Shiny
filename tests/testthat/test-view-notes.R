suppressWarnings(suppressPackageStartupMessages(library(tidyverse)))
for (f in c("dose_sim_v2.R", "robustness.R", "paper_sim.R", "paper_figs.R",
            "shiny_run.R"))
  source(file.path("../..", f), local = TRUE)

# the misspecified-model results of a selection, from the shipped data
view_s62 <- function(tox, eff) {
  s <- app_settings(modifyList(APP_DEFAULTS, list(tox_link = tox, eff = eff)))
  p <- app_plan(s, root = "../../data")
  load_cells(p[p$part == "s62", ])
}
same <- "same links, so nothing is misspecified"

test_that("with several working pairs the note names the pair that matches", {
  note <- app_note_model(view_s62(c("logit", "probit"), c("M1", "M2")))
  hit <- grep(same, note, value = TRUE)
  expect_length(hit, 1)
  expect_match(hit, "Probit/Probit", fixed = TRUE)
  expect_no_match(hit, "Logistic", fixed = TRUE)
})

test_that("with one working pair the note is the plain sentence", {
  note <- app_note_model(view_s62("probit", "M2"))
  expect_identical(grep(same, note, value = TRUE), paste0(
    "The truth and the working model have the same links, ",
    "so nothing is misspecified."))
})

test_that("no note when no working pair is the truth", {
  expect_length(grep(same, app_note_model(view_s62("logit", c("M1", "M3")))), 0)
})
