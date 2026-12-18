d4  <- solve_dlord(TH0, x_L = -1.20, Gamma = 0.2, model = "M4")
sim <- pregenerate_datasets(N_sim = 100, n_sizes = 30, x_k = d4$x,
                            rho_k = d4$rho, theta_true = TH0, model = "M4",
                            seed = 42)
run4 <- function(method, start = TH0, lim = 30) {
  sim_quiet(method, sim_data = sim, x_k = d4$x, theta_start = start,
            Gamma = 0.2, Delta = 0.2, stability_lim = lim, n_cores = 2,
            model = "M4")
}

test_that("filter_reason names the test that failed", {
  ok <- c(MinED = 1, OBD = 2, MTD = 4)
  expect_identical(filter_reason(c(1, .5, -5, 1), ok, 30), 0L)
  expect_identical(filter_reason(c(1, -.5, -5, 1), ok, 30), 2L)
  expect_identical(filter_reason(c(1, .5, -5, 0), ok, 30), 2L)
  expect_identical(filter_reason(c(1, .5, -5, 1), c(ok[1:2], MTD = NA), 30), 3L)
  expect_identical(filter_reason(c(1, .5, -5, 1), c(ok[1:2], MTD = 31), 30), 3L)
  expect_identical(filter_reason(c(1, .5, -5, 1), c(ok[1:2], MTD = 31), Inf), 0L)
  # Slopes are tested first: a bad slope with a missing target is code 2.
  expect_identical(filter_reason(c(1, -.5, -5, 1), c(ok[1:2], MTD = NA), 30), 2L)
  expect_true(passes_filter(c(1, .5, -5, 1), ok, 30))
  expect_false(passes_filter(c(1, -.5, -5, 1), ok, 30))
})

test_that("fail codes are consistent", {
  r <- rbind(run4("MLE"), run4("FMLE"))
  expect_named(r, c("exists", "fail", paste0("theta", 1:4), "MinED", "OBD",
                    "MTD", "n", "method", "model"))
  expect_true(all((r$fail == 0) == (r$exists == 1)))
  expect_true(all(r$fail %in% 0:3))
  # Separation at n = 30 is what code 1 is for, and it must show up as 1.
  expect_true(any(r$fail[r$method == "MLE"] == 1))
  expect_true(any(r$fail %in% c(2, 3)))
})

test_that("theta_start only moves the FMLE starting point", {
  other <- c(0, 1, -3, 0.5)
  expect_identical(run4("MLE", other), run4("MLE"))
  expect_false(identical(run4("FMLE", other), run4("FMLE")))
})
