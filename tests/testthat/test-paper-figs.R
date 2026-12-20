# paper_figs.R turns the unit folders of paper_sim.R into Figures 3-8 and
# Tables 2-4.

source("../../paper_sim.R", local = TRUE)
source("../../paper_figs.R", local = TRUE)

tiny <- data.frame(
  fail = c(0, 0, 0, 2, 1),
  a1 = c(1, 2, 3, 9, NA), b1 = c(1, 1, 1, -1, NA),
  a2 = c(0, 0, 0, 0, NA), b2 = c(2, 2, 2, 2, NA),
  MinED = c(0, 1, 2, NA, NA), OBD = c(3, 3, 3, NA, NA),
  MTD = c(4, 6, 11, NA, NA))

test_that("the measures are those of the text, on accepted trials only", {
  s <- summarise_trials(tiny, theta = c(2, 1, 0, 1),
                        targets = c(MinED = 1, OBD = 2, MTD = 4))
  expect_equal(s$S, 5); expect_equal(s$S_acc, 3)
  expect_equal(s$pr_acc, 0.6)
  expect_equal(s$pr_acc_se, sqrt(0.6 * 0.4 / 5))
  # errors of theta: (-1,0,0,1), (0,0,0,1), (1,0,0,1)
  M <- crossprod(rbind(c(-1, 0, 0, 1), c(0, 0, 0, 1), c(1, 0, 0, 1))) / 3
  expect_equal(s$rmse1, sqrt(sum(diag(M))))
  expect_true(is.na(s$rmse2))            # fewer trials than it takes: det 0
  expect_equal(s$MinED_bias, 0)
  expect_equal(s$MinED_rmse, sqrt(2 / 3))
  expect_equal(s$OBD_bias, 1); expect_equal(s$OBD_rmse, 1)
  expect_equal(s$MTD_median, 6); expect_equal(s$MTD_mean, 7)
  expect_equal(s$MTD_rmse, sqrt((0 + 4 + 49) / 3))
  expect_equal(s$no_estimate, 0.2); expect_equal(s$slope_fail, 0.2)
  expect_equal(s$window_fail, 0)
  # Monte Carlo standard error of an RMSE, by the delta method
  e2 <- c(1, 0, 1)
  expect_equal(s$MinED_rmse_se, sd(e2) / (2 * sqrt(2 / 3) * sqrt(3)))
})

test_that("RMSE2 is det(MSE)^(1/8)", {
  set.seed(1)
  t <- data.frame(fail = 0, a1 = rnorm(50), b1 = rnorm(50), a2 = rnorm(50),
                  b2 = rnorm(50), MinED = 0, OBD = 0, MTD = 0)
  s <- summarise_trials(t, theta = c(0, 0, 0, 0),
                        targets = c(MinED = 0, OBD = 0, MTD = 0))
  E <- as.matrix(t[c("a1", "b1", "a2", "b2")])
  expect_equal(s$rmse2, det(crossprod(E) / 50)^(1 / 8))
  expect_gt(s$rmse2_se, 0)
})

test_that("relative efficiency is the ratio of mean squared errors", {
  o <- data.frame(fail = 0, OBD = c(1, 3, 1, 3))
  w <- data.frame(fail = c(0, 0, 0, 2), OBD = c(0, 4, 0, NA))
  r <- relative_efficiency(o, w, "OBD", truth = 2)
  expect_equal(r$re, 1 / 4)
  expect_gt(r$se, -1e-12)
})

# one small run of every unit, used by the tests below
res <- withr::local_tempdir(.local_envir = testthat::teardown_env())
suppressMessages({
  paper_run(res, c("s5_M1", "s5_M2", "s5_M3", "s5_M4", "s62"), N_sim = 30,
            n_cores = 2, code_id = "test")
  paper_run(res, c("s61_M1", "s61_M2", "s61_M3", "s61_M4"), N_sim = 30,
            n_cores = 2, code_id = "test", ids = c(1, 6, 10),
            deltas = c(0.1, 0.2, 0.3))
})

test_that("every figure and table is written", {
  out <- withr::local_tempdir()
  made <- suppressWarnings(suppressMessages(make_paper(res, out)))
  figs <- c("fig03-probs-mle-fmle", "fig04-rmse-theta", "fig05-rmse-doses",
            "fig06-robust-param-efficiency", "fig07-robust-param-rmse-doses",
            "fig08-robust-form-obd")
  for (f in figs) for (ext in c("png", "pdf"))
    expect_true(file.exists(file.path(out, paste0(f, ".", ext))),
                label = paste0(f, ".", ext))
  for (f in c("table2", "table3a", "table3b", "table4"))
    for (ext in c("csv", "tex"))
      expect_true(file.exists(file.path(out, paste0(f, ".", ext))),
                  label = paste0(f, ".", ext))
  for (f in c("sec5_summary.csv", "sec61_simulation.csv",
              "sec61_efficiency.csv", "sec62_simulation.csv", "provenance.txt"))
    expect_true(file.exists(file.path(out, f)), label = f)
})

test_that("the tables hold what the text's tables hold", {
  d <- load_paper(res)
  t2 <- table2(d)
  expect_identical(t2$id, c(1L, 6L, 10L))   # shown as 1, not 1.000, in the app
  expect_identical(t2$signs, c("0000", "--+-", "---+"))
  expect_equal(t2$MTD, c(4.3817, 6.92, 2.69), tolerance = 1e-2)
  expect_equal(t2$eff_M1[1], 1, tolerance = 1e-6)
  t3 <- table3(d)
  expect_identical(nrow(t3$models), 3L); expect_identical(nrow(t3$designs), 4L)
  expect_equal(t3$models$MTD, c(4.92638, 4.38171, 4.74588), tolerance = 1e-4)
  expect_equal(t3$designs$efficiency, c(1, 0.58965, 0.73292, 0.60636),
               tolerance = 2e-3)
  t4 <- table4(d)
  expect_identical(nrow(t4), 12L)
  expect_equal(t4$OBD_RE[t4$scheme == "Oracle"], c(1, 1, 1))
  expect_equal(t4$MTD_RE[t4$scheme == "Oracle"], c(1, 1, 1))
})

test_that("a missing unit stops with its name", {
  dir <- withr::local_tempdir()
  expect_error(load_paper(dir), "s5_M1")
})

test_that("units run with different numbers of trials are not combined", {
  dir <- withr::local_tempdir()
  file.copy(list.files(res, full.names = TRUE), dir, recursive = TRUE)
  f <- file.path(dir, "s5_M2", "manifest.dcf")
  m <- read.dcf(f); m[, "N_sim"] <- "7"; write.dcf(m, f)
  expect_error(load_paper(dir), "N_sim")
})

test_that("a working model's estimates are not compared with the true theta", {
  s <- sec62_simulation(load_paper(res))
  wrong <- s$config %in% c("AnalysisMisspec", "FullMisspec")
  expect_true(all(is.na(s$rmse1[wrong])))
  expect_true(all(is.na(s$rmse2[wrong])))
  expect_true(all(is.finite(s$rmse1[!wrong])))
})

test_that("one part of a run can be loaded and drawn on its own", {
  only <- withr::local_tempdir()
  suppressMessages(paper_run(only, "s62", N_sim = 6, n_cores = 2,
                             code_id = "test"))
  d <- load_paper(only, parts = "s62")
  expect_equal(d$theta0, PAPER$theta0)
  expect_s3_class(fig8(d), "ggplot")
  expect_identical(nrow(table3(d)$designs), 4L)
  expect_error(load_paper(only, parts = "s5"), "not finished")
})

test_that("the schemes are called misspecified, never wrong", {
  expect_false(any(grepl("wrong", PF_SCHEME, ignore.case = TRUE)))
  expect_false(any(grepl("wrong", deparse(fig8), ignore.case = TRUE)))
  expect_identical(PF_SCHEME[["DesignMisspec"]], "Misspecified design only")
})

test_that("Table 4 with one sample size still writes", {
  t4 <- data.frame(n = 30, scheme = unname(PF_SCHEME), pr_acc = 1, OBD_bias = 0,
    OBD_rmse = 1, OBD_RE = 1, MinED_rmse = 1, MinED_RE = 1, MTD_median = 1,
    MTD_RE = 1, pi2_rel_median = 1, pi3_at_MTD_median = 1, tox_rate = 0)
  expect_identical(sum(tex_table4(t4) == "\\midrule"), 1L)
})

test_that("a missing efficiency breaks the line instead of being bridged", {
  d <- load_paper(res)
  s61 <- sec61_simulation(d)
  s61 <- s61[!(s61$model == "M3" & s61$true_id == 6 & s61$config == "Oracle"), ]
  data <- fig7(d, s61)$data
  gap <- data[data$model == PF_MODEL_LABEL[["M3"]] & data$id == "6" &
                data$config == "Oracle", ]
  expect_identical(nrow(gap), 3L)
  expect_true(all(is.na(gap$value)))
})

test_that("figures use one regular-weight text style and a proper superscript", {
  th <- .pf_theme()
  expect_false(identical(th$axis.text$face, "bold"))
  expect_false(identical(th$axis.title$face, "bold"))
  expect_false(identical(th$legend.text$face, "bold"))
  expect_identical(th$strip.text$face, "bold")
  # no figure draws its numbers in another family than its labels
  src <- paste(deparse(fig3), deparse(fig8), collapse = " ")
  expect_false(grepl("serif", src))
  expect_false(grepl("\\^2", paste(deparse(fig8), collapse = " ")))  # no caret
  expect_true(grepl("\u00b2", paste(deparse(fig8), collapse = " "), fixed = TRUE) ||
              grepl("\\u00b2", paste(deparse(fig8), collapse = " "), fixed = TRUE))
})
