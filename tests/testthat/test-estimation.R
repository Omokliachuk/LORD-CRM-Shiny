# M3, G(z) = 1 - exp(-z) for z > 0 and 0 otherwise. A dose with a responder must
# have z > 0: G = 0 there gives the data probability zero.
m3_data <- function(n1, n2, n3)
  data.frame(x = c(-1.204, 2.159518, 4.381706), n1 = n1, n2 = n2, n3 = n3)
m3_mle <- function(d) estimate_mle(d, d$x, rowSums(d[, -1]), "M3")$theta_est
responder_z <- function(theta, d) theta[1] + theta[2] * d$x[d$n2 > 0]

test_that("M3 MLE finds the optimum when the logistic start gives G = 0", {
  d  <- m3_data(n1 = c(19, 4, 0), n2 = c(7, 28, 22), n3 = c(0, 2, 8))
  th <- m3_mle(d)
  expect_true(all(responder_z(th, d) > 0))
  # reference: BFGS on the smooth likelihood, computed separately
  expect_equal(th[1:2], c(1.03036, 0.59971), tolerance = 1e-3)
})

test_that("M3 MLE may put G = 0 at a dose with no responder", {
  d  <- m3_data(n1 = c(20, 15, 2), n2 = c(0, 5, 18), n3 = c(1, 2, 8))
  # two doses with responders, two parameters: their fractions are fitted exactly
  z  <- -log1p(-c(5 / 20, 18 / 20))
  b  <- diff(z) / diff(d$x[2:3])
  a  <- z[1] - b * d$x[2]
  expect_lt(a + b * d$x[1], 0)
  expect_equal(m3_mle(d)[1:2], c(a, b), tolerance = 1e-4)
})

test_that("no accepted M3 MLE gives an observed responder probability zero", {
  dl  <- solve_dlord(TH0, x_L = -1.204, Gamma = 0.2, model = "M3")
  sim <- pregenerate_datasets(N_sim = 200, n_sizes = c(30, 90), x_k = dl$x,
                              rho_k = dl$rho, theta_true = TH0, model = "M3",
                              seed = 7)
  for (n in names(sim)) {
    impossible <- vapply(sim[[n]], function(d) {
      e <- estimate_mle(d, d$x, attr(sim[[n]], "n_k"), "M3")
      e$valid && any(responder_z(e$theta_est, d) <= 0)
    }, logical(1))
    expect_equal(sum(impossible), 0, label = paste("impossible fits, n =", n))
  }
})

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
