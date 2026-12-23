# With a probit toxicity link the penalised likelihood can have a second peak,
# near a flat toxicity curve. A single search from theta0 stops at the lower
# one. Both toxicities of this trial are at the top dose.
test_that("probit FMLE finds the higher of the two peaks", {
  pp <- with_tox_link("M2", "probit")
  d <- data.frame(x = c(-1.204, 1.344555, 3.540210, 4.926379),
                  n1 = c(7, 0, 0, 0), n2 = c(5, 1, 8, 7), n3 = c(0, 0, 0, 2))
  nk <- d$n1 + d$n2 + d$n3
  e <- estimate_fmle(d, d$x, nk, theta_init = TH0, model = pp)
  expect_true(e$valid)
  expect_equal(e$theta_est[3:4], c(-1.965, 0.199), tolerance = 1e-2)
  expect_lt(neg_penalized_ll(e$theta_est, d, d$x, nk, pp), 8.9085)
})

test_that("logistic-toxicity FMLE is still the single search from theta0", {
  d <- data.frame(x = c(-1.204, 2.32, 4.38), n1 = c(6, 2, 1),
                  n2 = c(7, 9, 4), n3 = c(0, 0, 1))
  nk <- d$n1 + d$n2 + d$n3
  ref <- optim(TH0, neg_penalized_ll, sim_data = d, x_k = d$x, n_k = nk,
               model = "M1", method = "Nelder-Mead",
               control = list(maxit = 2000, reltol = 1e-8))
  expect_identical(estimate_fmle(d, d$x, nk, TH0, "M1")$theta_est, ref$par)
})
