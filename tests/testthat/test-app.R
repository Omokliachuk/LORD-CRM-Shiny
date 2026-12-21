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
# no page of these tests looks in a real saved folder
withr::local_options(lord.saved = withr::local_tempdir(.local_envir = testthat::teardown_env()),
                     .local_envir = testthat::teardown_env())

test_that("the default inputs are the settings of the text, with the Cauchy M3", {
  s <- app_settings(base_in)
  expect_equal(s$theta0, PAPER$theta0)
  expect_equal(s$window, c(-8.176, 12.740))
  expect_identical(s$m3_link, "cauchy")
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
  # the MTD below the lowest dose leaves every model without a design
  expect_match(app_design_problem(app_settings(with_in(theta3 = 2))),
               "M1, M2, M3, M4")
  # the original exponential link, when asked for, has the threshold problem
  s <- app_settings(with_in(theta1 = -0.5))
  expect_null(app_design_problem(s))
  s$m3_link <- "exact"
  expect_match(app_design_problem(s), "for M3\\.")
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

test_that("every figure and table has a sub-tab of its own", {
  panes <- htmltools::tagQuery(ui)$find(".tab-pane")$selectedTags()
  leaf <- Filter(function(p)
    length(htmltools::tagQuery(p)$find(".tab-pane")$selectedTags()) == 0,
    panes)
  has <- function(p, cls)
    length(htmltools::tagQuery(p)$find(cls)$selectedTags())
  # a sub-tab holds one picture, or one table, and not both
  for (p in leaf) {
    expect_lte(has(p, ".shiny-image-output"), 1)
    expect_lte(has(p, ".shiny-html-output.shiny-table-output") +
               has(p, ".shiny-image-output"), 2)
  }
  shown <- function(id) any(vapply(leaf, function(p)
    length(htmltools::tagQuery(p)$find(paste0("#", id))$selectedTags()) > 0,
    logical(1)))
  for (id in c(paste0("fig", 1:8), "table2", "table3a", "table3b", "table4"))
    expect_true(shown(id), label = paste(id, "is in a sub-tab"))
  # Table 3 has two parts and is one deliverable; table 4 and figure 8 are not
  in_same <- function(a, b) any(vapply(leaf, function(p)
    length(htmltools::tagQuery(p)$find(paste0("#", a))$selectedTags()) > 0 &&
    length(htmltools::tagQuery(p)$find(paste0("#", b))$selectedTags()) > 0,
    logical(1)))
  expect_true(in_same("table3a", "table3b"))
  expect_false(in_same("fig8", "table4"))
  expect_false(in_same("fig1", "fig2"))
  expect_false(in_same("fig3", "fig4"))
  text <- gsub("<[^>]*>", " ", as.character(ui))
  for (title in c("Probability curves, design doses and target doses",
                  "Sensitivity functions"))
    expect_match(text, title, fixed = TRUE)
})

test_that("the inputs are on two sub-tabs and Run is on both", {
  side <- htmltools::tagQuery(ui)$find("form.well")$selectedTags()
  expect_length(side, 1)
  q <- function(sel) htmltools::tagQuery(side[[1]])$find(sel)$selectedTags()
  text <- gsub("<[^>]*>", " ", paste(vapply(q(".nav > li > a"),
                                            as.character, ""), collapse = " "))
  expect_match(text, "Model values", fixed = TRUE)
  expect_match(text, "Simulation", fixed = TRUE)
  panes <- q(".tab-pane")
  expect_length(panes, 3)
  where <- function(id) as.integer(unname(which(vapply(panes, function(p)
    length(htmltools::tagQuery(p)$find(paste0("#", id))$selectedTags()) > 0,
    logical(1)))))
  for (id in c("theta1", "theta2", "theta3", "theta4", "Gamma", "Delta",
               "x_L", "x_U"))
    expect_identical(where(id), 1L, label = id)
  for (id in c("n_acc", "n_par", "n_mod", "nsim", "seed", "cores"))
    expect_identical(where(id), 3L, label = id)
  # Run and Stop do not sit inside either sub-tab
  for (id in c("run", "stop", "run_status"))
    expect_length(where(id), 0)
  expect_length(q("#run"), 1)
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
    # the Cauchy link has a design for every true set: nothing to report
    expect_false(grepl("No D-optimal", paste(output$s61_note$html, collapse = "")))
    # other values: nothing stale is left on screen
    session$setInputs(Delta = 0.3)
    session$elapse(3000)
    expect_error(output$fig3)
    expect_match(output$s5_status$html, "Press Run")
  })
})

test_that("the design tab uses the Cauchy link as M3", {
  s <- app_settings(base_in)
  des <- app_designs(s)
  expect_identical(names(des), c("M1", "M2", "M3C", "M4"))
  expect_equal(des$M3C$x[1], s$x_L)
  expect_equal(des$M3C$x, c(-1.204, 2.08, 4.382), tolerance = 1e-3)
  s$m3_link <- "exact"
  expect_identical(names(app_designs(s)), c("M1", "M2", "M3", "M4"))
})

test_that("the notes about the exponential link appear only for that link", {
  dir <- app_run_dir(root, app_settings(small), 20)
  d <- c(load_paper(dir[["s5"]], parts = "s5")[c("m3_link", "s5")],
         load_paper(dir[["s61"]], parts = "s61")["s61"])
  expect_identical(d$m3_link, "cauchy")
  d$s5$M3$trials$eff_low[d$s5$M3$trials$method == "FMLE"][1:5] <- 0
  d$s61$M3$trials$eff_low[1:5] <- 0
  expect_null(app_note_accuracy(d))
  expect_null(app_note_parameters(d))
  d$m3_link <- "exact"
  expect_match(app_note_accuracy(d), "no success at the lowest dose")
  expect_match(app_note_parameters(d), "no success at the lowest dose")
})

test_that("figures name M3 after the link the run used", {
  dir <- app_run_dir(root, app_settings(small), 20)
  d <- load_paper(dir[["s5"]], parts = "s5")
  lev <- function(d) levels(ggplot2::ggplot_build(fig3(d))$layout$layout$model)
  expect_true("M3: Cauchy" %in% lev(d))
  d$m3_link <- "exact"
  expect_true("M3: Exponential" %in% lev(d))
})

test_that("a cell with no accepted trial is empty and the page says so", {
  dir <- app_run_dir(root, app_settings(small), 20)
  d <- load_paper(dir[["s62"]], parts = "s62")
  expect_null(app_note_model(d))
  d$s62$trials$fail[d$s62$trials$n == 30 &
                      d$s62$trials$config == "DesignMisspec"] <- 1L
  cell <- table4(d)
  cell <- cell[cell$n == 30 & cell$scheme == "Misspecified design only", ]
  expect_true(is.na(cell$OBD_RE)); expect_false(is.nan(cell$OBD_RE))
  note <- app_note_model(d)
  expect_match(note, "n = 30")
  expect_match(note, "Misspecified design only")
  expect_match(note, "no trial was accepted")
})

test_that("every sub-tab says what it shows", {
  panes <- htmltools::tagQuery(ui)$find(".tab-pane")$selectedTags()
  leaf <- Filter(function(p)
    length(htmltools::tagQuery(p)$find(".tab-pane")$selectedTags()) == 0, panes)
  # the two input sub-tabs are not results
  has <- function(p, sel) length(htmltools::tagQuery(p)$find(sel)$selectedTags())
  res <- Filter(function(p)
    has(p, ".shiny-image-output") + has(p, ".shiny-table-output") > 0, leaf)
  expect_length(res, 11)
  for (p in res) {
    about <- htmltools::tagQuery(p)$find(".about")$selectedTags()
    expect_length(about, 1)
    txt <- gsub("<[^>]*>", "", as.character(about[[1]]))
    expect_gt(nchar(txt), 40)
  }
  text <- gsub("<[^>]*>", " ", as.character(ui))
  expect_false(grepl("wrong|Paper|Section|Figure|Table [0-9]|report", text))
})

test_that("tables have readable headings on screen", {
  dir <- app_run_dir(root, app_settings(small), 20)
  d <- load_paper(dir[["s5"]], parts = "s5")
  d$s61 <- load_paper(dir[["s61"]], parts = "s61")$s61
  d$s62 <- load_paper(dir[["s62"]], parts = "s62")$s62
  raw <- list(table2 = table2(d), table3a = table3(d)$models,
              table3b = table3(d)$designs, table4 = table4(d))
  for (k in names(raw)) {
    t <- table_display(k, raw[[k]])
    expect_identical(nrow(t), nrow(raw[[k]]), label = k)
    expect_false(any(grepl("_", names(t))), label = paste(k, "has code names"))
    expect_false(anyDuplicated(names(t)) > 0, label = paste(k, "duplicates"))
    num <- vapply(raw[[k]], is.numeric, logical(1))
    expect_identical(t[num], setNames(raw[[k]][num], names(t)[num]),
                     label = paste(k, "numbers untouched"))
    # no code spelling left in the text cells
    txt <- unlist(t[!num])
    expect_false(any(grepl("theta|X_R|_", txt)), label = paste(k, "text"))
  }
  expect_true("Working: logit/logit at \u03b80" %in%
                table_display("table3a", raw$table3a)$Model)
  expect_true("Pr(accepted)" %in% names(table_display("table4", raw$table4)))
  expect_true("D-eff. M1" %in% names(table_display("table2", raw$table2)))
  expect_error(table_display("nothing", raw$table4), "table")
})

# ---- saved results: data only, opened again by their inputs -------------------
test_that("a run's inputs can be rebuilt from its settings", {
  s <- app_settings(base_in)
  expect_identical(app_settings(app_inputs_of(s, 500)), s)
  s2 <- app_settings(with_in(Delta = 0.3, n_acc = "30, 60", n_par = 45,
                             n_mod = "60", seed = 7, x_U = 6))
  expect_identical(app_settings(app_inputs_of(s2, 100)), s2)
  expect_identical(app_inputs_of(s2, 100)$nsim, 100)
  expect_identical(app_inputs_of(s2, 100)$n_acc, "30, 60")
})

test_that("saved names are plain", {
  expect_identical(app_save_name("  paper run 1 "), "paper run 1")
  expect_identical(app_save_name("a_b-c.2"), "a_b-c.2")
  for (bad in c("", "   ", "a/b", "..", "a\\b", "x:y", strrep("a", 61)))
    expect_error(app_save_name(bad), "name", label = bad)
})

test_that("results are saved as data, listed, and opened again", {
  saved <- withr::local_tempdir()
  s <- app_settings(small)
  dir <- app_run_dir(root, s, 20)
  expect_identical(nrow(app_saved_list(saved)), 0L)
  app_save("small run", dir, s, 20, saved)
  lst <- app_saved_list(saved)
  expect_identical(lst$name, "small run")
  expect_identical(lst$nsim, 20L)
  # data only: nothing drawn is kept
  files <- list.files(file.path(saved, "small run"), recursive = TRUE)
  expect_false(any(grepl("\\.(png|pdf|tex)$", files)))
  expect_error(app_save("small run", dir, s, 20, saved), "already")
  expect_no_error(app_save("small run", dir, s, 20, saved, overwrite = TRUE))
  # incomplete results are not saved
  part <- withr::local_tempdir()
  file.copy(file.path(dir[["s5"]], "s5_M1"), part, recursive = TRUE)
  expect_error(app_save("part", part, s, 20, saved), "complete")
  # opened in an empty results folder: the folder of those inputs is filled
  fresh <- withr::local_tempdir()
  inp <- app_open("small run", saved, fresh)
  expect_equal(inp$theta1, small$theta1)
  expect_identical(inp$nsim, 20L)
  there <- app_run_dir(fresh, app_settings(inp), inp$nsim)
  expect_true(all(app_done(there)))
  expect_identical(readLines(file.path(there[["s5"]], "s5_M1", "manifest.dcf")),
                   readLines(file.path(dir[["s5"]], "s5_M1", "manifest.dcf")))
  expect_no_error(app_open("small run", saved, fresh))   # again: nothing breaks
  expect_error(app_open("nothing", saved, fresh), "no saved")
})

test_that("results that do not belong to their inputs are refused", {
  saved <- withr::local_tempdir()
  dir <- app_run_dir(root, app_settings(small), 20)
  expect_error(app_save("a", dir, app_settings(small), 25, saved), "do not match")
  expect_error(app_save("b", dir, app_settings(with_in(theta1 = 0.9)), 20, saved),
               "do not match")
  expect_error(app_save("c", dir, app_settings(with_in(n_acc = "30, 45")), 20, saved),
               "do not match")
})

test_that("a saved set says what made it", {
  dir <- app_run_dir(root, app_settings(small), 20)
  info <- app_saved_info(dir)
  expect_match(info, "20 trials")
  expect_match(info, APP_CODE_ID)
  expect_match(info, "with R [0-9]+\\.[0-9]+")
  expect_match(info, Sys.info()[["nodename"]], fixed = TRUE)
})

test_that("the page has the saved-results bar", {
  for (id in c("saved_sel", "saved_save", "saved_refresh"))
    expect_length(htmltools::tagQuery(ui)$find(paste0("#", id))$selectedTags(), 1)
  expect_match(gsub("<[^>]*>", " ", as.character(ui)), "Saved results", fixed = TRUE)
})

test_that("results are saved from the page and opened from it", {
  saved <- withr::local_tempdir()
  withr::local_options(lord.saved = saved, lord.results = root)
  testServer(appServer, {
    do.call(session$setInputs, small)
    session$elapse(3000)
    session$setInputs(saved_name = "from the page")
    session$setInputs(saved_confirm = 1)
  })
  expect_identical(app_saved_list(saved)$name, "from the page")
  # opened in a results folder that has nothing: the inputs' folder is filled
  fresh <- withr::local_tempdir()
  withr::local_options(lord.results = fresh)
  testServer(appServer, {
    session$setInputs(saved_sel = "from the page")
    there <- app_run_dir(fresh, app_settings(small), 20)
    expect_true(all(app_done(there)))
    do.call(session$setInputs, small)
    session$elapse(3000)
    expect_true(!is.null(output$fig3$src))
    expect_match(output$run_status$html, "trials per scenario")
  })
})

# ---- choosing the links -----------------------------------------------------------
test_that("the link inputs default to the paper's and are checked", {
  s <- app_settings(base_in)
  expect_identical(c(s$tox_link, s$eff, s$work_eff, s$true_tox, s$true_eff),
                   c("logit", "All", "M1", "probit", "M2"))
  expect_identical(app_models(s), paste0("M", 1:4))
  s <- app_settings(with_in(tox_link = "cauchit", eff = "M3", true_tox = "logit",
                            true_eff = "M4", deltas = "0.3, 0.1",
                            delta_sim = 0.1))
  expect_identical(app_models(s), "M3")
  expect_identical(s$work_eff, "M3")
  expect_equal(s$deltas, c(0.1, 0.3))
  expect_identical(app_settings(app_inputs_of(s, 20)), s)
  expect_error(app_settings(with_in(tox_link = "identity")), "toxicity link")
  expect_error(app_settings(with_in(eff = "M9")), "efficacy link")
  expect_error(app_settings(with_in(deltas = "1.5")), "between 0 and 1")
  expect_error(app_settings(with_in(delta_sim = 0)), "between 0 and 1")
  expect_null(app_design_problem(app_settings(with_in(tox_link = "cloglog",
                                                      true_tox = "cauchit"))))
})

test_that("a study is redone only when an input it depends on changes", {
  at <- function(...) app_run_dir("r", app_settings(with_in(...)), 20)
  a <- at()
  expect_identical(at(eff = "M3")[c("s5", "s61")], a[c("s5", "s61")])
  expect_false(at(eff = "M3")[["s62"]] == a[["s62"]])   # its working link
  expect_identical(at(eff = "M1"), a)
  expect_identical(at(true_tox = "logit")[c("s5", "s61")], a[c("s5", "s61")])
  expect_false(at(true_tox = "logit")[["s62"]] == a[["s62"]])
  expect_identical(at(delta_sim = 0.1)[c("s5", "s62")], a[c("s5", "s62")])
  expect_false(at(delta_sim = 0.1)[["s61"]] == a[["s61"]])
  expect_true(all(at(tox_link = "probit") != a))
})

test_that("picking one efficacy link of a finished run shows it without a run", {
  withr::local_options(lord.results = root)
  testServer(appServer, {
    do.call(session$setInputs, c(small, eff = "M3"))
    session$elapse(3000)
    # accuracy and misspecified parameters are there; its own misspecified-model
    # study is not
    for (f in c("fig1", "fig2", "fig3", "fig6", "fig7"))
      expect_true(!is.null(output[[f]]$src), label = f)
    expect_match(output$table2, "D-eff. M3")
    expect_false(grepl("D-eff. M1", output$table2, fixed = TRUE))
    expect_match(output$s62_status$html, "Press Run")
  })
})

test_that("a saved set from before the links could be chosen opens", {
  saved <- withr::local_tempdir()
  dir <- app_run_dir(root, app_settings(small), 20)
  app_save("old", dir, app_settings(small), 20, saved)
  f <- file.path(saved, "old", "saved.rds")
  x <- readRDS(f)
  x$inputs <- x$inputs[setdiff(names(x$inputs), c("tox_link", "eff", "deltas",
                                                  "delta_sim", "true_tox",
                                                  "true_eff"))]
  saveRDS(x, f)
  fresh <- withr::local_tempdir()
  inp <- app_open("old", saved, fresh)
  expect_identical(inp$eff, "All")
  expect_true(all(app_done(app_run_dir(fresh, app_settings(inp), 20),
                           app_settings(inp))))
})

test_that("a background run with other links writes each study to its folder", {
  res <- withr::local_tempdir()
  s <- app_settings(with_in(tox_link = "cauchit", eff = "M2", true_tox = "cloglog",
                            true_eff = "M4", n_acc = "30", n_mod = "30",
                            n_par = 30, deltas = "0.2"))
  root_dir <- getwd()
  withr::with_dir("../..", {
    app_start(res, s, 4, cores = 2)
    APP_JOBS$current$proc$wait(240000)
  })
  # the folder names carry the source files' fingerprint, read from the app's
  # own folder
  dirs <- withr::with_dir("../..", app_run_dir(res, s, 4))
  withr::with_dir("../..", expect_true(all(app_done(dirs, s))))
  d <- load_paper(dirs[["s62"]], parts = "s62")
  expect_identical(d$tox_link, "cauchit")
  expect_identical(table3(d)$models$model[1:2],
                   c("Truth: cloglog/cloglog", "Working: cauchy/probit at theta0"))
})
