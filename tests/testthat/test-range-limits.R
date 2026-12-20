# Inputs away from the paper's defaults: a highest dose below the MTD, odd
# seeds, a wide dose range, cells with no accepted trial. Found in a review of
# the app against the draft text; each used to give a wrong or an empty answer
# without saying so.

library(shiny)
source("../../paper_sim.R", local = TRUE)
source("../../paper_figs.R", local = TRUE)
source("../../shiny_run.R", local = TRUE)

base_in <- list(theta1 = 0.855, theta2 = 0.566, theta3 = -5.768, theta4 = 1,
                Gamma = 0.2, Delta = 0.2, x_L = -1.204, x_U = 5.768,
                n_acc = "30", n_par = 30, n_mod = "30", nsim = 2,
                seed = 12345, cores = 1)
with_in <- function(...) modifyList(base_in, list(...))

# ---- a highest dose below the MTD ---------------------------------------------
test_that("a uniform design stays inside the dose range", {
  th <- PAPER$theta0
  old <- uniform_design(th, -1.204, 0.2)
  expect_equal(old$x[5], old$mtd)                           # unchanged without x_U
  expect_identical(uniform_design(th, -1.204, 0.2, x_U = Inf)$x, old$x)
  expect_identical(uniform_design(th, -1.204, 0.2, x_U = 10)$x, old$x)
  u <- uniform_design(th, -1.204, 0.2, x_U = 3)
  expect_equal(range(u$x), c(-1.204, 3))
  expect_length(u$x, 5)
  expect_equal(u$rho, rep(0.2, 5))
  expect_error(uniform_design(th, -1.204, 0.2, x_U = -2), "no Uniform design")
})

test_that("both comparisons use that range for the uniform design", {
  s <- app_settings(with_in(x_U = 3))
  r2 <- suppressMessages(paper_s62(2, s, 1))
  u <- r2$designs[grepl("^Uniform", r2$designs$design), ]
  expect_lte(max(u$x), 3 + 1e-9)
  expect_lte(r2$efficiency["Uniform on the working X_R", "top_dose"], 3 + 1e-9)

  r1 <- suppressMessages(paper_s61("M1", 2, s, 1, ids = 1, deltas = 0.2))
  ref <- .paper_lord(s$theta0, "M1", s)
  want <- d_efficiency(uniform_design(s$theta0, s$x_L, s$Gamma, x_U = s$x_U),
                       s$theta0, s$x_L, s$Gamma, "M1", oracle = ref,
                       x_U = s$x_U)$eff
  got <- r1$efficiency$efficiency[r1$efficiency$design == "Uniform"]
  expect_equal(got, want)
})

test_that("the sensitivity figure does not call a restricted design not optimal", {
  th <- PAPER$theta0
  des <- solve_dlord_all(th, -1.204, 0.2, PAPER_MODELS, x_U = 3)
  p <- suppressWarnings(plot_sensitivity_grid(th, -1.204, 3, Gamma = 0.2,
                                              Delta = 0.2, designs = des))
  expect_false(grepl("NOT D-optimal", paste(p$labels$caption, collapse = "")))
  expect_lte(max(p$data$d), 3 + 1e-9)       # curves only over the dose range
  # and the default is as it was: up to the MTD
  des0 <- solve_dlord_all(th, -1.204, 0.2, PAPER_MODELS, x_U = 5.768)
  p0 <- suppressWarnings(plot_sensitivity_grid(th, -1.204, 5.768, Gamma = 0.2,
                                               Delta = 0.2, designs = des0))
  expect_equal(max(p0$data$d), des0$M1$mtd)
})

# ---- the seed -----------------------------------------------------------------
test_that("the seed is a whole number the run can use", {
  expect_equal(app_settings(with_in(seed = 2147483647))$seed, 2147483647)
  expect_equal(app_settings(with_in(seed = 0))$seed, 0)
  expect_error(app_settings(with_in(seed = 3e9)), "seed")
  expect_error(app_settings(with_in(seed = 12345.7)), "seed")
  expect_error(app_settings(with_in(seed = -1)), "seed")
  expect_error(app_settings(with_in(seed = NA)), "seed")
})

# ---- a dose range wider than the search range ------------------------------------
test_that("a dose range whose acceptance window leaves the search range is refused", {
  expect_null(app_design_problem(app_settings(with_in())))
  wide <- app_settings(with_in(x_L = -2, x_U = 25))
  expect_match(app_design_problem(wide), "search range")
  expect_match(app_design_problem(app_settings(with_in(x_L = -8, x_U = 10))),
               "-15")
  expect_equal(APP_SEARCH, c(-15, 20))
  # the paper's own window is inside
  expect_true(PAPER$window[1] >= APP_SEARCH[1] && PAPER$window[2] <= APP_SEARCH[2])
})

test_that("a true MTD beyond the search range does not blank the safety counts", {
  th <- c(0.855, 0.2, -5.768, 0.2)                          # true MTD 21.9
  s <- modifyList(PAPER, list(theta0 = th, x_L = -2, x_U = 5,
                              window = c(-9, 12), n_s61 = 30, seed = 1))
  d <- list(x = c(-2, 1, 5), rho = c(0.3, 0.4, 0.3))
  tr <- suppressMessages(.paper_trials(d, make_truth(th, "M1"), "M1", 30, 3, s,
                                       1))
  expect_false(anyNA(tr$n_above_mtd))
  expect_true(all(tr$n_above_mtd == 0))                     # every dose is below
  # and a truth already toxic at the lowest dose: every patient is above it
  th2 <- c(0.855, 0.5, -1, 0.3)                             # MTD below the doses
  tr2 <- suppressMessages(.paper_trials(d, make_truth(th2, "M1"), "M1", 30, 3,
                                        modifyList(s, list(theta0 = th2)), 1))
  expect_false(anyNA(tr2$n_above_mtd))
})

# ---- a cell with no accepted trial -----------------------------------------------
test_that("no accepted trial gives an empty efficiency, not NaN", {
  none <- data.frame(fail = c(1, 2, 1), OBD = c(NA, NA, NA))
  some <- data.frame(fail = c(0, 0, 1), OBD = c(1, 2, NA))
  for (r in list(relative_efficiency(none, none, "OBD", 1),
                 relative_efficiency(none, some, "OBD", 1),
                 relative_efficiency(some, none, "OBD", 1))) {
    expect_true(is.na(r$re)); expect_false(is.nan(r$re))
    expect_true(is.na(r$se)); expect_false(is.nan(r$se))
  }
  ok <- relative_efficiency(some, some, "OBD", 1)
  expect_equal(ok$re, 1)
})
