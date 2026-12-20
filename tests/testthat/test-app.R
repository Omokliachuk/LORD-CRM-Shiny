# The app: one set of inputs, four steps (design, accuracy, misspecified
# parameters, misspecified model), results kept per set of inputs.

library(shiny)
source("../../paper_sim.R", local = TRUE)
source("../../paper_figs.R", local = TRUE)
source("../../shiny_run.R", local = TRUE)
source("../../shiny_ui.R", local = TRUE)
source("../../shiny_server.R", local = TRUE)

base_in <- list(theta1 = 0.855, theta2 = 0.566, theta3 = -5.768, theta4 = 1,
                Gamma = 0.2, Delta = 0.2, x_L = -1.204, x_U = 5.768,
                n_acc = "30, 45, 60, 90", n_par = 60, n_mod = "30, 60, 90",
                nsim = 500, seed = 12345, cores = 2)
with_in <- function(...) modifyList(base_in, list(...))

test_that("the default inputs are the settings of the text, with original M3", {
  s <- app_settings(base_in)
  expect_equal(s$theta0, PAPER$theta0)
  expect_equal(s$window, c(-8.176, 12.740))
  expect_identical(s$m3_link, "exact")
  expect_equal(s$n_s5, c(30, 45, 60, 90))
  expect_equal(s$n_s61, 60)
  expect_equal(s$n_s62, c(30, 60, 90))
  expect_equal(APP_DEFAULTS$nsim, 500)
  expect_equal(app_settings(with_in(x_L = 0, x_U = 2))$window, c(-2, 4))
})

test_that("inputs that cannot be run are explained", {
  expect_error(app_settings(with_in(theta2 = -1)), "slope")
  expect_error(app_settings(with_in(theta1 = NA)), "number")
  expect_error(app_settings(with_in(Gamma = 1.2)), "between 0 and 1")
  expect_error(app_settings(with_in(x_U = -3)), "lowest dose")
  expect_error(app_settings(with_in(n_acc = "thirty")), "sample size")
  expect_error(app_settings(with_in(n_acc = "")), "sample size")
  expect_error(app_settings(with_in(n_mod = "30, 2")), "sample size")
  expect_error(app_check_nsim(0), "trials")
})

test_that("a set of inputs has its own folder, the same every time", {
  s <- app_settings(base_in)
  expect_identical(app_run_id(s, 500), app_run_id(app_settings(base_in), 500))
  expect_false(app_run_id(s, 500) == app_run_id(s, 600))
  expect_false(app_run_id(s, 500) ==
                 app_run_id(app_settings(with_in(Delta = 0.3)), 500))
})

test_that("nominal values without a design are refused, naming the model", {
  expect_null(app_design_problem(app_settings(base_in)))
  expect_match(app_design_problem(app_settings(with_in(theta1 = -0.5))), "M3")
})

test_that("progress is read from the log in plain words", {
  expect_identical(app_progress(character(0)), "Starting.")
  expect_match(app_progress("parameter study: M2, truth 5"),
               "Misspecified parameters.*M2.*5 of 17")
  expect_match(app_progress(c("== s5_M1 done, 0.1 min",
                              "== s5_M2 done, 0.1 min")),
               "2 of 9")
})

test_that("the run order puts the slow study last", {
  expect_setequal(APP_UNITS, paper_units())
  expect_identical(APP_UNITS[1:4], paste0("s5_M", 1:4))
  expect_identical(APP_UNITS[5], "s62")
})

test_that("the page has the four steps and no wording from a manuscript", {
  page <- as.character(ui)
  text <- gsub("<[^>]*>", " ", page)
  for (step in c("Design", "Accuracy", "Misspecified parameters",
                 "Misspecified model"))
    expect_match(text, step, fixed = TRUE)
  expect_false(grepl("Paper|Section|Figure|Table [0-9]|Simulator", text))
  expect_false(grepl("wrong", text, ignore.case = TRUE))
  expect_false(grepl("Scenario|Undo|Redo|report", text))
})

# one small run of every part, in the folder the app will look in
root <- withr::local_tempdir(.local_envir = testthat::teardown_env())
small <- with_in(nsim = 20)
local({
  s <- app_settings(small)
  dir <- app_run_dir(root, s, 20)
  old <- PAPER
  suppressMessages({
    paper_run(dir, setdiff(paper_units(), paste0("s61_M", 1:4)), N_sim = 20,
              n_cores = 2, code_id = APP_CODE_ID)
    paper_run(dir, paste0("s61_M", 1:4), N_sim = 20, n_cores = 2,
              code_id = APP_CODE_ID, ids = c(1, 4, 6), deltas = 0.2)
  })
})

test_that("the design step follows the inputs with no run", {
  withr::local_options(lord.results = withr::local_tempdir())
  testServer(appServer, {
    do.call(session$setInputs, base_in)
    session$elapse(1500)
    expect_true(!is.null(output$fig1$src))
    expect_true(!is.null(output$fig2$src))
    expect_match(output$s5_status$html, "Press Run")
    expect_error(output$fig3)
  })
})

test_that("results for these inputs appear, with every figure and table", {
  withr::local_options(lord.results = root)
  testServer(appServer, {
    do.call(session$setInputs, small)
    session$elapse(3000)
    for (f in paste0("fig", 1:8))
      expect_true(!is.null(output[[f]]$src), label = f)
    for (t in c("table2", "table3a", "table3b", "table4")) {
      expect_match(output[[t]], "<table", label = t)
      expect_match(readLines(output[[paste0(t, "_tex")]])[1], "tabular")
    }
    for (f in c("fig1", "fig3", "fig6", "fig8"))
      expect_gt(file.size(output[[paste0(f, "_pdf")]]), 1000, label = f)
    expect_match(output$s61_note$html, "No D-optimal design.*4")
    # other values: nothing stale is left on screen
    session$setInputs(Delta = 0.3)
    session$elapse(3000)
    expect_error(output$fig3)
    expect_match(output$s5_status$html, "Press Run")
  })
})
