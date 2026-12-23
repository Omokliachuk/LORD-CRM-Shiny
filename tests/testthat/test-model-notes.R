suppressWarnings(suppressPackageStartupMessages(library(tidyverse)))
for (f in c("dose_sim_v2.R", "robustness.R", "paper_sim.R", "paper_figs.R",
            "shiny_run.R"))
  source(file.path("../..", f), local = TRUE)

# the notes read the accepted share and the two link pairs, nothing else
sec62_simulation <- function(d)
  data.frame(scheme = "Oracle", n = 30, pr_acc = d$s62$accepted)
cell <- function(work, accepted = 1) list(s62 = list(accepted = accepted,
  models = data.frame(model = c("True: probit/probit",
                                paste0("Working: ", work)), OBD = 1)))
several <- function(...) c(list(...)[[1]], list(cells = list(...)))
same <- "so nothing is misspecified"
plain <- paste("The truth and the working model have the same links,",
               "so nothing is misspecified.")

test_that("the note shows when every working pair is the truth", {
  expect_identical(app_note_model(cell("probit/probit")), plain)
})

test_that("no note when only some working pairs are the truth", {
  d <- several(cell("logit/logit"), cell("probit/probit"))
  expect_length(grep(same, app_note_model(d)), 0)
})

test_that("no note when no working pair is the truth", {
  expect_length(grep(same, app_note_model(cell("logit/logit"))), 0)
})

test_that("no note while ticked pairs are still missing from the results", {
  expect_length(grep(same, app_note_model(cell("probit/probit"),
                                          complete = FALSE)), 0)
})

test_that("a pair without accepted trials is named among several", {
  d <- several(cell("logit/logit"), cell("probit/logit", accepted = 0))
  expect_match(app_note_model(d), "working pair Probit/Logistic", fixed = TRUE)
})
