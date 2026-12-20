source("../../run_study.R", local = TRUE)
th  <- c(0.855, 0.566, -5.768, 1.0)
up4 <- th * c(1, 1, 1, 1.2)
cell <- function(..., truth = make_truth(th, "M1"), id = NULL) {
  c(list(id = id)[!is.null(id)],
    modifyList(list(theta_nom = th, model = "M1", x_L = -1.2, n_sizes = 30,
                    N_sim = 50, seed = 42, n_cores = 1), list(...)),
    list(truth = truth))
}

test_that("sourcing the file runs nothing", {
  expect_false(dir.exists("Outputs"))
  expect_false(dir.exists("../../Outputs/robustness/example"))
})

test_that("run_cell with truth = nominal equals the plain pipeline", {
  r <- suppressMessages(do.call(run_cell, cell()))
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  sim <- pregenerate_datasets(50, 30, d$x, d$rho, th, model = "M1", seed = 42)
  manual <- bind_rows(lapply(c("MLE", "FMLE"), function(m)
    sim_quiet(m, sim_data = sim, x_k = d$x, theta_start = th, n_cores = 1,
              stability_lim = 30, model = "M1")))
  expect_identical(r$results, manual)
  expect_identical(r$oc, compute_oc(manual, th, model = "M1"))
  expect_equal(r$deff$eff, 1, tolerance = 1e-6)
  expect_identical(r$safety$share_above, 0)
  expect_identical(r$exist, compute_existence(manual))
  expect_identical(r$rmse, compute_rmse_theta(manual, th))
})

test_that("run_cell scores a different theta against the truth", {
  r  <- suppressMessages(do.call(run_cell, cell(truth = make_truth(up4, "M1"))))
  tt <- targets_from_truth(make_truth(up4, "M1"))
  acc <- dplyr::filter(r$results, exists == 1, method == "FMLE")
  mtd <- dplyr::filter(r$oc, method == "FMLE", parameter == "MTD")
  expect_equal(mtd$RMSE, sqrt(mean((acc$MTD - tt[["MTD"]])^2)))
  expect_equal(r$safety$share_above, r$design$rho[3])
  expect_equal(r$deff$eff, d_efficiency(r$design, up4, -1.2)$eff)
  expect_identical(r$spec$truth$theta, up4)
})

test_that("out of the working model there is no theta RMSE or D-efficiency", {
  r <- suppressMessages(do.call(run_cell, cell(truth = make_truth(th, "M4"))))
  expect_null(r$rmse)
  expect_null(r$deff)
  expect_true(all(is.na(r$oc$RMSE[grepl("^theta", r$oc$parameter)])))
  target <- !grepl("^theta", r$oc$parameter)
  expect_false(anyNA(r$oc$RMSE[target & r$oc$N_Ascertained > 0]))
  # MLE has no accepted trial here: its rows stay, blank
  expect_true(any(r$oc$method == "MLE" & r$oc$N_Ascertained == 0))
})

test_that("the runner and the app give the same numbers for the same inputs", {
  app <- run_app(app_inputs(truth_differs = TRUE, theta_true4 = 1.2,
                            n_vals = "30, 60", N_sim = 60))
  r <- suppressMessages(do.call(run_cell, cell(
    truth = make_truth(up4, "M1"), n_sizes = c(30, 60), N_sim = 60,
    design = list(x = default_design$dose, rho = default_design$rho))))
  expect_identical(r$results, app$combined)
  expect_identical(r$oc, app$oc)
})

test_that("an unsolvable truth stops the cell with the target named", {
  expect_error(do.call(run_cell, cell(
    truth = make_truth(c(th[1:3], 0.1), "M1", p_max = 0.5))),
    "true MED and MTD could not be solved")
})

test_that("resume skips finished cells and leaves them untouched", {
  out <- withr::local_tempdir()
  cells <- list(cell(id = "a"))
  s1 <- suppressMessages(run_grid(cells, out_dir = out))
  f  <- file.path(out, "a.rds")
  before <- file.mtime(f)
  Sys.sleep(1.1)
  s2 <- suppressMessages(run_grid(cells, out_dir = out))
  expect_identical(s1$status, "run")
  expect_identical(s2$status, "skipped")
  expect_identical(file.mtime(f), before)
  expect_equal(readRDS(f)$spec$N_sim, 50)
})

test_that("resume refuses to pass off old results as the new settings'", {
  out <- withr::local_tempdir()
  suppressMessages(run_grid(list(cell(id = "a")), out_dir = out))
  s <- suppressMessages(run_grid(list(cell(id = "a", N_sim = 60)),
                                 out_dir = out))
  expect_identical(s$status, "stale")
  expect_match(s$message, "different settings")
  expect_equal(readRDS(file.path(out, "a.rds"))$spec$N_sim, 50)
})

test_that("a failing cell is reported and does not stop the others", {
  out <- withr::local_tempdir()
  s <- suppressMessages(run_grid(list(
    cell(id = "bad", truth = make_truth(c(th[1:3], 0.1), "M1", p_max = 0.5)),
    cell(id = "good")), out_dir = out))
  expect_identical(s$status, c("failed", "run"))
  expect_match(s$message[1], "could not be solved")
  expect_false(file.exists(file.path(out, "bad.rds")))
  expect_true(file.exists(file.path(out, "good.rds")))
})

test_that("cell ids must be present, unique and usable as file names", {
  out <- withr::local_tempdir()
  expect_error(run_grid(list(cell()), out_dir = out), "id")
  expect_error(run_grid(list(cell(id = "a"), cell(id = "a")), out_dir = out),
               "unique")
  expect_error(run_grid(list(cell(id = "../a")), out_dir = out), "id")
})
