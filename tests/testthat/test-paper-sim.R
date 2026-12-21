# paper_sim.R produces the data behind Figures 3-8 and Tables 2-4: one folder
# per unit (study x model), trial-level files, resumable.

source("../../paper_sim.R", local = TRUE)

rd <- function(dir, unit, name) {
  f <- file.path(dir, unit, name)
  read.csv(if (file.exists(f)) f else paste0(f, ".gz"))
}
EXACT <- modifyList(PAPER, list(m3_link = "exact"))
# runs `code` with the paper's M3 set to the original exponential link
with_exact_m3 <- function(code) {
  old <- PAPER; PAPER <<- EXACT
  on.exit(PAPER <<- old)
  code
}
run <- function(out, units, N_sim = 6, ...)
  suppressMessages(paper_run(out, units = units, N_sim = N_sim, n_cores = 2,
                             code_id = "test", ...))

test_that("the units cover the three studies", {
  expect_setequal(paper_units(), c(paste0("s5_", c("M1", "M2", "M3", "M4")),
                                   paste0("s61_", c("M1", "M2", "M3", "M4")),
                                   "s62"))
})

test_that("a Section 5 unit has every trial, both methods, rejected ones kept", {
  out <- withr::local_tempdir()
  run(out, "s5_M1", N_sim = 40)
  t <- rd(out, "s5_M1", "trials.csv")
  expect_identical(nrow(t), 40L * 4L * 2L)
  expect_identical(names(t), c("method", "n", "sim", "fail", "a1", "b1", "a2",
    "b2", "MinED", "OBD", "MTD", "n_tox", "n_eff", "n_above_mtd", "sep_tox",
    "sep_eff", "eff_low"))
  expect_setequal(t$n, c(30, 45, 60, 90))
  # MLE has no estimate exactly when a sub-model is separated
  m <- t[t$method == "MLE", ]
  expect_identical(m$fail == 1, m$sep_tox == 1 | m$sep_eff == 1)
  expect_true(all(is.finite(t$a1[t$fail %in% c(2, 3)])))
  tg <- rd(out, "s5_M1", "targets.csv")
  expect_equal(tg$MTD, 4.381706, tolerance = 1e-5)
  expect_equal(nrow(rd(out, "s5_M1", "design.csv")), 3)
  info <- read.dcf(file.path(out, "s5_M1", "manifest.dcf"))[1, ]
  expect_identical(unname(info[c("unit", "N_sim", "code_id", "seed")]),
                   c("s5_M1", "40", "test", "12345"))
})

test_that("a finished unit is not run again, unless settings or code change", {
  out  <- withr::local_tempdir()
  stamp <- function() file.mtime(file.path(out, "s5_M2", "manifest.dcf"))
  run(out, "s5_M2")
  first <- stamp()
  Sys.sleep(1.1); run(out, "s5_M2");              expect_identical(stamp(), first)
  Sys.sleep(1.1); run(out, "s5_M2", N_sim = 7);   expect_gt(stamp(), first)
  again <- stamp()
  Sys.sleep(1.1)
  suppressMessages(paper_run(out, "s5_M2", N_sim = 7, n_cores = 2,
                             code_id = "other"))
  expect_gt(stamp(), again)
})

test_that("a unit that loses a worker is tried again", {
  calls <- 0
  flaky <- function() { calls <<- calls + 1
                        if (calls < 3) stop("error reading from connection")
                        "done" }
  expect_identical(suppressMessages(.with_retry(flaky, tries = 3)), "done")
  calls <- 0
  expect_error(suppressMessages(.with_retry(flaky, tries = 2)), "connection")
})

test_that("the parameter study writes designs, truths, efficiencies and trials", {
  out <- withr::local_tempdir()
  suppressMessages(paper_run(out, "s61_M1", N_sim = 3, n_cores = 2,
                             code_id = "test", ids = c(1, 6), deltas = 0.2))
  e <- rd(out, "s61_M1", "efficiency.csv")
  own <- e$efficiency[e$design_id == e$true_id]
  expect_equal(own, rep(1, length(own)), tolerance = 1e-6)
  expect_setequal(e$design, c("LORD", "Uniform"))
  t <- rd(out, "s61_M1", "trials.csv")
  # centre point: nominal and uniform; corner: nominal, oracle and uniform
  expect_identical(nrow(t), 15L)
  # trial s uses the same random numbers under each design of a truth
  truth <- make_truth(unlist(paper_grid(0.2)[6, paste0("theta", 1:4)]), "M1")
  d <- .paper_lord(PAPER$theta0, "M1")
  sim <- pregenerate_datasets(3, 60, d$x, d$rho, truth$theta, seed = PAPER$seed,
                              stream = 6, truth = truth,
                              allocation = "random")[["60"]]
  expect_equal(t$n_tox[t$config == "Nominal" & t$true_id == 6],
               vapply(sim, function(z) sum(z$n3), numeric(1)))
  expect_equal(nrow(rd(out, "s61_M1", "targets.csv")), 2)
})

test_that("the functional-form study reproduces the text's design numbers", {
  out <- withr::local_tempdir()
  suppressMessages(paper_run(out, "s62", N_sim = 3, n_cores = 2,
                             code_id = "test"))
  eff <- rd(out, "s62", "efficiency.csv")
  expect_equal(eff$efficiency, c(1, 0.58965, 0.73292, 0.60636),
               tolerance = 2e-3)
  tab <- rd(out, "s62", "models.csv")
  expect_equal(tab$MTD, c(4.92638, 4.38171, 4.74588), tolerance = 1e-4)
  t <- rd(out, "s62", "trials.csv")
  expect_identical(nrow(t), 3L * 3L * 4L)
  expect_true(all(c("pi1_at_MinED", "pi2_at_OBD", "pi3_at_MTD", "pi2_max")
                  %in% names(t)))
  # one set of random numbers for the four schemes: same true design, same data
  a <- t[t$config == "Oracle", ]; b <- t[t$config == "AnalysisMisspec", ]
  expect_identical(a$n_tox, b$n_tox)
})

test_that("a lost worker costs one scenario, not the whole unit", {
  real  <- run_simulation
  calls <- 0
  here  <- environment(.paper_trials)
  assign("run_simulation", function(...) {
    calls <<- calls + 1
    if (calls == 3) stop("error reading from connection")
    real(...)
  }, envir = here)
  withr::defer(rm("run_simulation", envir = here))
  out <- withr::local_tempdir()
  run(out, "s62", N_sim = 3)                          # four schemes
  expect_identical(calls, 5)
  expect_true(file.exists(file.path(out, "s62", "manifest.dcf")))
})

test_that("a unit is run again when the code or the chosen truths change", {
  out  <- withr::local_tempdir()
  src  <- withr::local_tempfile(fileext = ".R")
  writeLines(c("library(a)", "f <- 1"), src)
  stamp <- function(u) file.mtime(file.path(out, u, "manifest.dcf"))
  run(out, "s5_M1", source_files = src);  first <- stamp("s5_M1")
  # the servers load other packages in place of one line: same code
  writeLines(c("library(b)", "f <- 1"), src)
  Sys.sleep(1.1); run(out, "s5_M1", source_files = src)
  expect_identical(stamp("s5_M1"), first)
  writeLines(c("library(b)", "f <- 2"), src)
  Sys.sleep(1.1); run(out, "s5_M1", source_files = src)
  expect_gt(stamp("s5_M1"), first)

  run(out, "s61_M1", N_sim = 2, ids = 1, deltas = 0.1)
  one <- stamp("s61_M1")
  Sys.sleep(1.1); run(out, "s61_M1", N_sim = 2, ids = 1:2, deltas = 0.1)
  expect_gt(stamp("s61_M1"), one)
})

test_that("Section 6.2 draws its own random numbers", {
  real <- run_simulation
  seen <- list()
  here <- environment(.paper_trials)
  assign("run_simulation", function(method, sim_data, x_k, ...) {
    seen[[length(seen) + 1]] <<- list(x = x_k, z = sim_data[[1]][[1]])
    real(method, sim_data = sim_data, x_k = x_k, ...)
  }, envir = here)
  withr::defer(rm("run_simulation", envir = here))
  out <- withr::local_tempdir()
  run(out, c("s5_M1", "s62"), N_sim = 3)
  # s5_M1's trials and 6.2's "wrong design" use the same design and size:
  # on one stream they would hold the same patients at each dose
  d5  <- Filter(function(a) length(a$x) == 3, seen)
  nk  <- function(a) a$z$n1 + a$z$n2 + a$z$n3
  expect_length(nk(d5[[1]]), 3)
  expect_false(identical(nk(d5[[1]]), nk(d5[[length(d5)]])))
})

test_that("M3 is the Cauchy link unless asked otherwise", {
  expect_identical(PAPER$m3_link, "cauchy")
  expect_identical(.paper_model("M3"), "M3C")
  expect_identical(.paper_model("M3", EXACT), "M3")     # the original, still there
  expect_identical(.paper_model("M2"), "M2")
})

test_that("the grid of true parameter sets follows theta0", {
  g <- paper_grid(0.2, theta0 = c(1, 2, -3, 4))
  expect_equal(unname(unlist(g[1, paste0("theta", 1:4)])), c(1, 2, -3, 4))
  expect_equal(unname(unlist(g[17, paste0("theta", 1:4)])),
               c(1.2, 2.4, -3.6, 4.8))
  expect_equal(paper_grid(0.2), paper_grid(0.2, theta0 = PAPER$theta0))
})

test_that("a truth with no D-optimal design is left empty, not invented", {
  # id 4 at delta 0.2: with the original exponential link as M3 its threshold
  # falls inside the dose range. The Cauchy link has no such truth.
  th4 <- unname(unlist(paper_grid(0.2)[4, paste0("theta", 1:4)]))
  expect_null(.paper_lord_or_null(th4, "M3", EXACT))
  expect_false(is.null(.paper_lord_or_null(th4, "M3")))
  out <- withr::local_tempdir()
  with_exact_m3(suppressMessages(paper_run(out, "s61_M3", N_sim = 3, n_cores = 2,
                             code_id = "test", ids = c(1, 4), deltas = 0.2)))
  e <- rd(out, "s61_M3", "efficiency.csv")
  expect_true(all(is.na(e$efficiency[e$true_id == 4])))
  expect_true(all(is.finite(e$efficiency[e$true_id == 1 & e$design_id != 4])))
  # safety of a design that exists is still computed under that truth
  expect_true(all(is.finite(e$max_tox[e$true_id == 4])))
  expect_false(any(e$design_id == 4))
  expect_identical(rd(out, "s61_M3", "designs.csv")$id |> unique(), 1L)
  t <- rd(out, "s61_M3", "trials.csv")
  expect_setequal(t$config[t$true_id == 4], c("Nominal", "Uniform"))
})

test_that("each trial records the successes at the lowest design dose", {
  out <- withr::local_tempdir()
  run(out, "s5_M3", N_sim = 5)
  t <- rd(out, "s5_M3", "trials.csv")
  d <- .paper_lord(PAPER$theta0, "M3")
  mk <- .paper_model("M3")
  sim <- pregenerate_datasets(5, c(30, 45, 60, 90), d$x, d$rho, PAPER$theta0,
                              model = mk, seed = PAPER$seed,
                              truth = make_truth(PAPER$theta0, mk),
                              allocation = "random")
  want <- vapply(sim[["30"]], function(z) z$n2[which.min(z$x)], numeric(1))
  expect_equal(t$eff_low[t$method == "FMLE" & t$n == 30], want)
})
