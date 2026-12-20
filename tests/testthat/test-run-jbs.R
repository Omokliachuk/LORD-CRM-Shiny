# run_jbs.R writes the data files that the draft's table and figure scripts
# read. Smoke runs: the columns, the row counts and a few known values.

source("../../run_jbs.R", local = TRUE)

cols <- function(f) names(read.csv(f, nrows = 2))

test_that("the Section 5 files have the draft's layout", {
  out <- withr::local_tempdir()
  suppressMessages(jbs_section5(out, models = "M1", N_sim = 4,
                                n_sizes = c(30, 45), n_cores = 2))
  m <- read.csv(file.path(out, "mle.csv"))
  expect_identical(names(m), c("a1", "b1", "a2", "b2", "MinED", "OBD", "MTD",
    "method", "scenario", "model", "description", "nsbj"))
  expect_identical(nrow(m), 16L)                     # 2 n x 2 methods x 4
  expect_setequal(m$nsbj, c("n=30", "n=45"))
  expect_identical(cols(file.path(out, "separation.csv")),
    c("separated", "nsim", "scenario", "model", "description", "nsbj"))
  tg <- read.csv(file.path(out, "target_doses.csv"))
  expect_equal(tg$value[tg$target == "MTD"], 4.381706, tolerance = 1e-5)
})

test_that("the parameter study writes one efficiency row per design and truth", {
  out <- withr::local_tempdir()
  suppressMessages(jbs_param(out, models = "M1", deltas = 0.2, ids = c(1, 6),
                             N_sim = 3, n_cores = 2))
  e <- read.csv(file.path(out, "robust_param_efficiency.csv"))
  expect_identical(names(e), c("model", "delta", "true_id", "design_id",
    "design", "efficiency", "max_tox", "exp_tox", "w_above_mtd", "description"))
  own <- e$efficiency[e$design_id == e$true_id]
  expect_equal(own, rep(1, length(own)), tolerance = 1e-6)
  s <- read.csv(file.path(out, "robust_param_sim_M1.csv.gz"))
  # centre point: nominal and uniform; corner: nominal, oracle and uniform
  expect_identical(nrow(s), 15L)
  expect_identical(names(s), c("sim", "a1", "b1", "a2", "b2", "MinED", "OBD",
    "MTD", "n_tox", "n_above_mtd", "n_eff", "pi1_at_MinED", "pi2_at_OBD",
    "pi3_at_MTD", "pi2_max", "config", "model", "delta", "true_id", "nsbj"))
})

test_that("the functional-form study reproduces the draft's design numbers", {
  out <- withr::local_tempdir()
  suppressMessages(jbs_form(out, N_sim = 3, n_sizes = 30, n_cores = 2))
  eff <- read.csv(file.path(out, "robust_form_efficiency.csv"))
  expect_equal(eff$efficiency, c(0.58965, 0.60636, 0.73292, 1),
               tolerance = 2e-3)
  tab <- read.csv(file.path(out, "robust_form_table.csv"))
  expect_equal(tab$MTD, c(4.92638, 4.38171, 4.74588), tolerance = 1e-4)
  s <- read.csv(file.path(out, "robust_form_sim.csv.gz"))
  expect_identical(nrow(s), 12L)                     # 4 schemes x 3
})

test_that("M3 is run with the draft's smoothed link, including truths 4/8/12/16", {
  out <- withr::local_tempdir()
  suppressMessages(jbs_param(out, models = "M3", deltas = 0.2, ids = c(1, 4),
                             N_sim = 3, n_cores = 2))
  d <- read.csv(file.path(out, "robust_param_designs.csv"))
  expect_equal(d$x[d$id == 4], c(-0.96915, 1.40477, 4.03513), tolerance = 2e-3)
  e <- read.csv(file.path(out, "robust_param_efficiency.csv"))
  expect_equal(e$efficiency[e$true_id == 4 & e$design_id == 1], 0.49972,
               tolerance = 2e-3)
})

test_that("sample sizes in Section 6.2 do not reuse each other's draws", {
  run <- function(n_sizes) {
    out <- withr::local_tempdir()
    suppressMessages(jbs_form(out, N_sim = 20, n_sizes = n_sizes, n_cores = 2))
    s <- read.csv(file.path(out, "robust_form_sim.csv.gz"))
    s[s$nsbj == 60, c("config", "sim", "n_tox", "n_eff", "n_above_mtd")]
  }
  both <- run(c(30, 60))
  alone <- run(60)
  expect_identical(dim(both), dim(alone))
  expect_false(isTRUE(all.equal(both, alone, check.attributes = FALSE)))
})

test_that("Section 6.1 gives each true value its own stream", {
  out <- withr::local_tempdir()
  suppressMessages(jbs_param(out, models = "M1", deltas = 0.2, ids = 6,
                             N_sim = 20, n_cores = 2))
  s <- read.csv(file.path(out, "robust_param_sim_M1.csv.gz"))
  truth <- make_truth(unlist(jbs_grid(0.2)[6, paste0("theta", 1:4)]), "M1")
  d <- .jbs_lord(JBS$theta0, "M1")
  sim <- pregenerate_datasets(20, 60, d$x, d$rho, truth$theta, seed = JBS$seed,
                              stream = 6, truth = truth,
                              allocation = "random")[["60"]]
  expect_equal(s$n_tox[s$config == "Nominal"],
               vapply(sim, function(z) sum(z$n3), numeric(1)))
})
