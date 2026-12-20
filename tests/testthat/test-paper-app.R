# The "Paper (Sections 5-7)" page of the app.

source("../../paper_sim.R", local = TRUE)
source("../../paper_figs.R", local = TRUE)
source("../../shiny_paper.R", local = TRUE)
library(shiny)

res <- withr::local_tempdir(.local_envir = testthat::teardown_env())
suppressMessages({
  paper_run(res, c("s5_M1", "s5_M2", "s5_M3", "s5_M4", "s62"), N_sim = 20,
            n_cores = 2, code_id = "test")
  paper_run(res, c("s61_M1", "s61_M2", "s61_M3", "s61_M4"), N_sim = 20,
            n_cores = 2, code_id = "test", ids = c(1, 6, 10))
})

test_that("the status table says which units are finished", {
  empty <- withr::local_tempdir()
  s <- paper_status(empty)
  expect_identical(s$unit, paper_units_app)
  expect_true(all(s$state == "missing"))
  s <- paper_status(res)
  expect_true(all(s$state == "done"))
  expect_identical(s$N_sim[s$unit == "s5_M1"], "20")
})

test_that("an unfinished folder is reported, not drawn", {
  testServer(paperServer, {
    session$setInputs(dir = file.path(res, "nowhere"), load = 1)
    expect_match(output$message, "not finished")
    expect_error(output$fig3)
  })
})

test_that("a finished folder gives every figure, table and download", {
  testServer(paperServer, {
    session$setInputs(dir = res, load = 1)
    expect_match(output$message, "Loaded")
    for (f in paste0("fig", 3:8)) {
      expect_true(!is.null(output[[f]]$src), label = f)
      for (ext in c("png", "pdf"))
        expect_gt(file.size(output[[paste0(f, "_", ext)]]), 1000,
                  label = paste(f, ext))
    }
    for (t in c("table2", "table3a", "table3b", "table4")) {
      expect_match(output[[t]], "<table", label = t)
      expect_match(readLines(output[[paste0(t, "_tex")]])[1], "tabular")
      expect_gt(nrow(read.csv(output[[paste0(t, "_csv")]])), 2)
    }
    expect_gt(nrow(read.csv(output$sec5_csv)), 30)
  })
})

test_that("the run command quotes the folder and carries the settings", {
  a <- paper_run_args("C:/my results", nsim = 200, cores = 4)
  expect_identical(a, c("paper_sim.R", "--out", shQuote("C:/my results"),
                        "--nsim", "200", "--cores", "4"))
  expect_error(paper_run_args("x", nsim = 0, cores = 4), "trials")
  expect_error(paper_run_args("", nsim = 10, cores = 4), "folder")
})

test_that("the app's page has the paper tab next to the simulator", {
  app <- paste(readLines("../../app.R"), collapse = "\n")
  expect_match(app, 'source("paper_figs.R"', fixed = TRUE)
  expect_match(app, 'source("shiny_paper.R"', fixed = TRUE)
  ui <- paste(readLines("../../shiny_ui.R"), collapse = "\n")
  expect_match(ui, 'paperUI("paper")', fixed = TRUE)
  server <- paste(readLines("../../shiny_server.R"), collapse = "\n")
  expect_match(server, 'paperServer("paper")', fixed = TRUE)
})

test_that("an unknown core count is left to the script", {
  a <- paper_run_args("results/paper", nsim = 10, cores = NA)
  expect_false("--cores" %in% a)
  expect_false(anyNA(a))
})

test_that("opening the page shows the results without a button press", {
  testServer(paperServer, {
    session$setInputs(dir = res)
    expect_match(output$message, "Loaded")
    expect_true(!is.null(output$fig3$src))
    expect_match(output$table2, "<table")
  })
})
