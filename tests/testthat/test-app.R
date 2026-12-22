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
                nsim = 500, seed = 12345, cores = 2,
                tox_link = "logit", eff = paste0("M", 1:4))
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
               "not above the lowest dose")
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
  expect_false(grepl("Scenario|report", text))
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
  expect_true("Working: Logistic/Logistic at \u03b80" %in%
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
  plan <- app_plan(root, s, 20)
  expect_identical(nrow(app_saved_list(saved)), 0L)
  app_save("small run", plan, s, 20, saved)
  lst <- app_saved_list(saved)
  expect_identical(lst$name, "small run")
  expect_identical(lst$nsim, 20L)
  # data only: nothing drawn is kept
  files <- list.files(file.path(saved, "small run"), recursive = TRUE)
  expect_false(any(grepl("\\.(png|pdf|tex)$", files)))
  expect_error(app_save("small run", plan, s, 20, saved), "already")
  expect_no_error(app_save("small run", plan, s, 20, saved, overwrite = TRUE))
  # incomplete results are not saved
  part <- withr::local_tempdir()
  file.copy(file.path(dir[["s5"]], "s5_M1"), part, recursive = TRUE)
  some <- plan
  some$dir <- part
  expect_error(app_save("part", some, s, 20, saved), "complete")
  # opened in an empty results folder: the folder of those inputs is filled
  fresh <- withr::local_tempdir()
  inp <- app_open("small run", saved, fresh)
  expect_equal(inp$theta1, small$theta1)
  expect_identical(inp$nsim, 20L)
  there <- app_run_dir(fresh, app_settings(inp), inp$nsim)
  # one misspecified-model pair of the four was computed, and is what is kept
  opened <- app_plan(fresh, app_settings(inp), inp$nsim)
  expect_identical(unname(app_done(opened)), c(TRUE, FALSE, TRUE))
  # the same manifest, less the machine's name and the times of day
  kept <- function(d) grep("^(host|started|finished):", invert = TRUE,
    readLines(file.path(d[["s5"]], "s5_M1", "manifest.dcf")), value = TRUE)
  expect_identical(kept(there), kept(dir))
  expect_no_error(app_open("small run", saved, fresh))   # again: nothing breaks
  expect_error(app_open("nothing", saved, fresh), "no saved")
})

test_that("results that do not belong to their inputs are refused", {
  saved <- withr::local_tempdir()
  plan <- app_plan(root, app_settings(small), 20)
  expect_error(app_save("a", plan, app_settings(small), 25, saved), "do not match")
  expect_error(app_save("b", plan, app_settings(with_in(theta1 = 0.9)), 20, saved),
               "do not match")
  expect_error(app_save("c", plan, app_settings(with_in(n_acc = "30, 45")), 20,
                        saved), "do not match")
})

test_that("a saved set is described without the machine that made it", {
  info <- app_saved_info(app_plan(root, app_settings(small), 20))
  expect_identical(info, "20 trials per scenario.")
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
    # the set was saved with one misspecified-model pair of the four
    there <- app_plan(fresh, app_settings(small), 20)
    expect_true(all(app_done(there)[c("s5", "s61")]))
    do.call(session$setInputs, small)
    session$elapse(3000)
    expect_true(!is.null(output$fig3$src))
    expect_match(output$run_status$html, "trials per scenario")
  })
})

# ---- choosing the links -----------------------------------------------------------
test_that("the link inputs default to the paper's and are checked", {
  s <- app_settings(base_in)
  expect_identical(s$tox_link, "logit")
  expect_identical(s$eff, paste0("M", 1:4))
  expect_identical(c(s$true_tox, s$true_eff), c("probit", "M2"))
  expect_identical(app_settings(with_in(eff = "All"))$eff, paste0("M", 1:4))
  # several of each, always in the same order
  s <- app_settings(with_in(tox_link = c("cloglog", "cauchit"),
                            eff = c("M4", "M1"), true_tox = "logit",
                            true_eff = "M4", deltas = "0.3, 0.1",
                            delta_sim = 0.1))
  expect_identical(s$tox_link, c("cauchit", "cloglog"))
  expect_identical(s$eff, c("M1", "M4"))
  expect_equal(s$deltas, c(0.1, 0.3))
  expect_identical(app_settings(app_inputs_of(s, 20)), s)
  expect_error(app_settings(with_in(tox_link = "identity")), "toxicity link")
  expect_error(app_settings(with_in(eff = "M9")), "efficacy link")
  # nothing ticked is an error, not the default
  none <- base_in; none["tox_link"] <- list(NULL)
  expect_error(app_settings(none), "toxicity link")
  none <- base_in; none["eff"] <- list(NULL)
  expect_error(app_settings(none), "efficacy link")
  expect_error(app_settings(with_in(deltas = "1.5")), "between 0 and 1")
  expect_error(app_settings(with_in(delta_sim = 0)), "between 0 and 1")
  expect_null(app_design_problem(app_settings(with_in(tox_link = "cloglog",
                                                      true_tox = "cauchit"))))
})

test_that("a selection is every combination, each in the folder of its own", {
  at <- function(...) app_plan("r", app_settings(with_in(...)), 20)
  a <- at(tox_link = c("logit", "cauchit"), eff = c("M1", "M4"))
  expect_identical(nrow(a), 12L)                  # 2 x 2 pairs, three studies
  expect_identical(unique(a$part), c("s5", "s62", "s61"))
  expect_identical(paste(a$tox, a$eff)[a$part == "s62"],
                   c("logit M1", "logit M4", "cauchit M1", "cauchit M4"))
  # accuracy and parameters: one folder per toxicity link; model: one per pair
  expect_length(unique(a$dir[a$part == "s5"]), 2)
  expect_length(unique(a$dir[a$part == "s62"]), 4)
  # a cell is the same folder whatever else is ticked
  one <- at(tox_link = "cauchit", eff = "M4")
  expect_true(all(one$dir %in% a$dir))
  other <- at(tox_link = "cauchit", eff = "M4", true_tox = "logit")
  expect_identical(other$dir[other$part != "s62"], one$dir[one$part != "s62"])
  expect_false(other$dir[other$part == "s62"] == one$dir[one$part == "s62"])
})

test_that("a part of a finished run shows without a run", {
  withr::local_options(lord.results = root)
  testServer(appServer, {
    do.call(session$setInputs, modifyList(small, list(eff = "M3")))
    session$elapse(3000)
    for (f in c("fig1", "fig2", "fig3", "fig6", "fig7"))
      expect_true(!is.null(output[[f]]$src), label = f)
    expect_match(output$table2, "D-eff. M3")
    expect_false(grepl("D-eff. M1", output$table2, fixed = TRUE))
    # the misspecified-model pair of M3 was not computed
    expect_match(output$s62_status$html, "Press Run")
  })
})

test_that("the misspecified model shows the pairs it has and names the rest", {
  withr::local_options(lord.results = root)
  testServer(appServer, {
    do.call(session$setInputs, small)
    session$elapse(3000)
    expect_true(!is.null(output$fig8$src))
    expect_match(output$s62_note$html, "Not computed yet: Logistic/Probit")
  })
})

test_that("a saved set from before the links could be chosen opens", {
  saved <- withr::local_tempdir()
  app_save("old", app_plan(root, app_settings(small), 20), app_settings(small),
           20, saved)
  f <- file.path(saved, "old", "saved.rds")
  x <- readRDS(f)
  x$inputs <- x$inputs[setdiff(names(x$inputs), c("tox_link", "eff", "deltas",
                                                  "delta_sim", "true_tox",
                                                  "true_eff"))]
  saveRDS(x, f)
  fresh <- withr::local_tempdir()
  inp <- app_open("old", saved, fresh)
  expect_identical(inp$eff, paste0("M", 1:4))
  plan <- app_plan(fresh, app_settings(inp), 20)
  expect_identical(unname(app_done(plan)), c(TRUE, FALSE, TRUE))
  expect_identical(sum(app_ready(plan)$part == "s62"), 1L)
})

test_that("a background run of several links: every combination, shown together", {
  res <- withr::local_tempdir()
  saved <- withr::local_tempdir()
  s <- app_settings(with_in(tox_link = c("logit", "cauchit"), eff = c("M2", "M4"),
                            true_tox = "cloglog", true_eff = "M4", n_acc = "30",
                            n_mod = "30", n_par = 30, deltas = "0.2"))
  withr::with_dir("../..", {
    app_start(res, s, 4, cores = 2)
    APP_JOBS$current$proc$wait(600000)
  })
  # the folder names carry the source files' fingerprint, read from the app's
  # own folder
  plan <- withr::with_dir("../..", app_plan(res, s, 4))
  expect_true(all(app_done(plan)))

  d <- list(s5 = load_cells(plan[plan$part == "s5", ]),
            s61 = load_cells(plan[plan$part == "s61", ]),
            s62 = load_cells(plan[plan$part == "s62", ]))
  s5 <- sec5_summary(d$s5)
  expect_setequal(paste(s5$tox, s5$model),
                  c("logit M2", "logit M4", "cauchit M2", "cauchit M4"))
  s62 <- sec62_simulation(d$s62)
  expect_length(unique(paste(s62$tox, s62$working)), 4)

  t3 <- table3(d$s62)
  expect_identical(t3$models$model[1], "Truth: NegExtr/NegExtr")
  expect_identical(sum(startsWith(t3$models$model, "Truth")), 1L)
  expect_identical(nrow(t3$models), 9L)           # the truth, two rows a pair
  expect_identical(sum(startsWith(t3$designs$design, "Oracle")), 1L)
  expect_identical(nrow(t3$designs), 13L)         # the oracle, three a pair
  expect_false(anyDuplicated(t3$designs$design) > 0)
  t2 <- table2(d$s61)
  t4 <- table4(d$s62)
  expect_setequal(t2$tox, c("Logistic", "Cauchy"))
  expect_length(unique(t4$working), 4)
  for (k in c("table2", "table3a", "table3b", "table4")) {
    raw <- switch(k, table2 = t2, table3a = t3$models, table3b = t3$designs,
                  table4 = t4)
    shown <- table_display(k, raw)
    expect_false(any(grepl("_", names(shown))), label = k)
  }
  for (tex in list(tex_table2(t2), tex_table3a(t3$models),
                   tex_table3b(t3$designs), tex_table4(t4)))
    expect_true(any(grepl("tabular", tex)))

  figs <- list(fig3(d$s5), fig4(d$s5), fig5(d$s5), fig6(d$s61), fig7(d$s61),
               fig8(d$s62))
  for (i in seq_along(figs)) {
    f <- tempfile(fileext = ".png")
    expect_no_error(suppressWarnings(
      ggplot2::ggsave(f, figs[[i]], width = 16, height = 14, dpi = 60)))
    expect_gt(file.size(f), 2000)
  }

  # saved, opened elsewhere, and on the page
  app_save("many", plan, s, 4, saved)
  fresh <- withr::local_tempdir()
  inp <- withr::with_dir("../..", app_open("many", saved, fresh))
  expect_identical(inp$tox_link, c("logit", "cauchit"))
  again <- withr::with_dir("../..", app_plan(fresh, app_settings(inp), 4))
  expect_true(all(app_done(again)))
})

# ---- the size of the design pictures ------------------------------------------
# height in inches of a downloaded PNG (200 dpi), from its header
png_height <- function(file)
  sum(as.integer(readBin(file, "raw", 24)[21:24]) * 256^(3:0)) / 200

test_that("the design pictures are half as high for two efficacy links only", {
  withr::local_options(lord.results = withr::local_tempdir())
  testServer(appServer, {
    do.call(session$setInputs, base_in)
    session$elapse(1500)
    expect_equal(png_height(output$fig1_png), 10)
    session$setInputs(eff = c("M1", "M4"))
    session$elapse(1500)
    expect_equal(png_height(output$fig1_png), 5)
    expect_equal(png_height(output$fig2_png), 5)
    session$setInputs(eff = "M1")
    session$elapse(1500)
    expect_equal(png_height(output$fig1_png), 10)
    session$setInputs(eff = c("M1", "M2", "M4"), tox_link = c("logit", "cauchit"))
    session$elapse(1500)
    expect_equal(png_height(output$fig1_png), 20)
  })
})

# ---- the saved sets that come with the app --------------------------------------
test_that("the shipped sets open complete", {
  shipped <- normalizePath("../../saved")
  ticks <- list("paper" = paste0("M", 1:4), "paper - misspecified model" = "M1")
  for (name in names(ticks)) {
    fresh <- withr::local_tempdir()
    inp <- withr::with_dir("../..", app_open(name, shipped, fresh))
    expect_identical(inp$eff, ticks[[name]], label = name)
    expect_identical(inp$tox_link, "logit", label = name)
    expect_identical(inp$nsim, 5000L, label = name)
    plan <- withr::with_dir("../..", app_plan(fresh, app_settings(inp), 5000))
    expect_true(all(app_done(plan)), label = name)
  }
  expect_identical(app_saved_list(shipped)$name[1], "paper")
})

test_that("every link has one name, capitalised, wherever it is shown", {
  names <- c("M1: Logistic", "M2: Probit", "M3: Cauchy", "M4: NegExtr")
  expect_identical(base::names(APP_TOX), names)
  expect_identical(base::names(APP_TRUE_EFF), names)
  # figures spell the fourth one out
  long <- sub("NegExtr", "Negative Extreme", names)
  expect_identical(unname(PF_MODEL_LABEL), long)
  expect_identical(.model_facet("M4"), "M4: Negative Extreme")
  expect_identical(unname(PF_TOX_NAME), sub(".*: ", "", names))
  expect_identical(unname(PF_TOX_STRIP),
                   paste("Toxicity:", sub(".*: ", "", long)))
  expect_identical(pf_link_names("Working: cauchy/cloglog at theta0"),
                   "Working: Cauchy/NegExtr at theta0")
})

# ---- checks on the inputs -----------------------------------------------------
settings_with <- function(...) app_settings(modifyList(base_in, list(...)))

test_that("the paper's inputs raise no note, with any links", {
  s <- settings_with(tox_link = unname(APP_TOX))
  expect_null(app_range_problem(s))
  expect_identical(app_design_notes(s), character(0))
})

test_that("an MTD at or below the lowest dose is named as the reason", {
  s <- settings_with(theta3 = 0)
  expect_match(app_range_problem(s), "MTD is -1.39, not above the lowest dose")
  expect_match(app_design_problem(s), "not above the lowest dose")
})

test_that("a dose range wider than the search range is a range problem", {
  expect_match(app_range_problem(settings_with(x_L = -40, x_U = 40)),
               "search range")
})

test_that("target doses out of order or outside the doses are noted", {
  n <- app_design_notes(settings_with(theta1 = -6))
  expect_match(n, "MED \u2264 OBD \u2264 MTD does not hold", all = FALSE)
  n <- app_design_notes(settings_with(theta3 = -10))
  expect_match(n, "MTD \\(8.61, 9.16\\) is above the highest dose \\(5.77\\)",
               all = FALSE)
  n <- app_design_notes(settings_with(theta4 = 0.01))
  expect_match(n, "outside the doses under study.*OBD 15.54", all = FALSE)
})

test_that("CPU cores are a whole number the machine has, or empty", {
  expect_identical(app_check_cores(NA), NA_integer_)
  expect_identical(app_check_cores(1), 1L)
  for (bad in list(0, -3, 2.5, 1e6))
    expect_error(app_check_cores(bad), "CPU cores")
})

test_that("the page says at once what is wrong or doubtful in the inputs", {
  withr::local_options(lord.results = withr::local_tempdir())
  testServer(appServer, {
    said <- function() {
      session$elapse(1500)
      paste(as.character(output$input_notes$html), collapse = "")
    }
    do.call(session$setInputs, base_in)
    expect_false(grepl("alert", said()))
    session$setInputs(theta1 = -6)
    expect_match(said(), "alert-warning.*does not hold")
    session$setInputs(theta1 = base_in$theta1, theta2 = -1)
    expect_match(said(), "alert-danger.*must be positive")
    session$setInputs(theta2 = base_in$theta2, nsim = 0)
    expect_match(said(), "number of trials")
  })
})

# ---- undo, redo and the log ---------------------------------------------------
test_that("each change is one step back, a tick as much as a number", {
  h <- app_history()
  h$record(list(theta1 = 1))
  h$record(list(eff = c("M1", "M2")))
  expect_false(h$record(list(theta1 = 1)))             # nothing new
  h$record(list(eff = "M1"))
  h$record(list(theta1 = 2))
  expect_identical(h$step("undo"), list(theta1 = 1))
  expect_identical(h$step("undo"), list(eff = c("M1", "M2")))
  expect_null(h$step("undo"))
  expect_identical(h$step("redo"), list(eff = "M1"))
  h$record(list(theta1 = 3))                           # a new edit ends redo
  expect_null(h$step("redo"))
})

test_that("unticking everything, and several inputs at once, are one step", {
  h <- app_history()
  h$record(list(eff = "M1", nsim = 500))
  h$record(list(eff = NULL))
  expect_identical(h$step("undo"), list(eff = "M1"))
  h$record(list(eff = c("M1", "M4"), nsim = 5000L))    # a set opened
  expect_identical(h$step("undo"), list(eff = "M1", nsim = 500))
})

test_that("links are written as ranges", {
  s <- settings_with(eff = paste0("M", 1:4))
  expect_identical(app_said_links(s), "efficacy M1\u2013M4 \u00d7 toxicity M1")
  s <- settings_with(eff = c("M1", "M3"), tox_link = c("cauchit", "cloglog"))
  expect_identical(app_said_links(s), "efficacy M1, M3 \u00d7 toxicity M3, M4")
})

test_that("the page names no machine, and keeps a log of what happened", {
  withr::local_options(lord.results = withr::local_tempdir())
  testServer(appServer, {
    text <- function(x) paste(as.character(x$html), collapse = "")
    do.call(session$setInputs, base_in)
    session$elapse(1500)
    expect_match(text(output$app_log), "Starting up")
    expect_match(text(output$app_log), "No results yet")
    session$setInputs(undo = 1)
    expect_match(text(output$app_log), "Nothing to undo")
    session$setInputs(theta1 = 1)
    session$elapse(1500)
    session$setInputs(undo = 2)
    expect_match(text(output$app_log), "Undone: \u03b81")
  })
})

test_that("a saved set carries no machine name and no time of day", {
  saved <- withr::local_tempdir()
  app_save("a", app_plan(root, app_settings(small), 20), app_settings(small),
           20, saved)
  files <- list.files(saved, "manifest\\.dcf$", recursive = TRUE, full.names = TRUE)
  expect_gt(length(files), 0)
  for (f in files) {
    m <- read.dcf(f)
    expect_identical(unname(m[1, "host"]), "not recorded")
    expect_match(m[1, "finished"], "^[0-9]{4}-[0-9]{2}-[0-9]{2}$")
    expect_match(m[1, "r_version"], "^R version")
  }
})
