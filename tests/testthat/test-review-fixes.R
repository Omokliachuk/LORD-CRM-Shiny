# Faults found by code review on 2026-12-22.

test_that("the OBD is the highest peak when pi2 has more than one", {
  p <- c(-5.673, 1.793, 0.703, 1.052)
  expect_equal(get_target_doses(p, model = "M3C")[["OBD"]], -2.118547,
               tolerance = 1e-3)
  q <- c(1.441, 1.18, 1.798, 0.15)          # the slope has one sign at both ends
  m <- with_tox_link("M3C", "probit")
  expect_equal(get_target_doses(q, model = m)[["OBD"]], -0.539713,
               tolerance = 1e-3)
})

test_that("an OBD with one peak is what it was before", {
  expect_equal(get_target_doses(TH0)[["OBD"]], 2.7494534962, tolerance = 1e-4)
})

# binomial log-likelihood of the efficacy sub-model, searched from many starts
.best_eff_nll <- function(z, cdf) {
  nll <- function(b) {
    e <- b[1] + b[2] * z$x
    v <- -sum(z$n2 * cdf(e, log.p = TRUE) +
                z$n1 * cdf(e, lower.tail = FALSE, log.p = TRUE))
    if (is.finite(v)) v else 1e10
  }
  starts <- expand.grid(a = c(-6, -2, 0, 2), b = c(0.1, 0.5, 1, 3))
  min(apply(starts, 1, function(s)
    optim(s, nll, control = list(maxit = 5000, reltol = 1e-12))$value))
}

.eff_nll <- function(z, p) {
  e <- p[1] + p[2] * z$x
  -sum(z$n2 * pcauchy(e, log.p = TRUE) +
         z$n1 * pcauchy(e, lower.tail = FALSE, log.p = TRUE))
}
.trial <- function(x, n1, n2, n3) data.frame(x = x, n1 = n1, n2 = n2, n3 = n3)

test_that("a Cauchy MLE is the highest peak, not where glm stopped", {
  cases <- list(                  # trials where glm stops far from the maximum
    .trial(c(-1.204, 2.084684, 4.381706), c(0, 2, 0), c(4, 12, 9), c(0, 1, 2)),
    .trial(c(-1.204, 2.084684, 4.381706), c(0, 8, 0), c(16, 17, 15), c(0, 1, 3)),
    .trial(c(-1.204, 1.120176, 4.391618), c(0, 2, 0), c(7, 7, 10), c(1, 0, 3)),
    .trial(c(-1.204, 3.704518, 4.926379), c(5, 0, 1), c(0, 12, 8), c(0, 1, 3)))
  for (z in cases) {
    e <- estimate_mle(z, z$x, z$n1 + z$n2 + z$n3, "M3C")
    expect_true(e$valid)
    expect_lt(.eff_nll(z, e$theta_est[1:2]) - .best_eff_nll(z, pcauchy), 1e-4)
  }
})

test_that("a Cauchy fit glm calls converged can still be a lower peak", {
  z <- .trial(c(-1.204, 1.120176, 4.391618), c(20, 1, 2), c(1, 5, 0), c(1, 1, 14))
  e <- estimate_mle(z, z$x, z$n1 + z$n2 + z$n3, "M3C")
  expect_true(e$valid)
  expect_equal(e$theta_est[1:2], c(-0.971478, 1.487983), tolerance = 1e-3)
})

test_that("the cloglog hazard is exp(z) far in the tail", {
  m <- with_tox_link("M1", "cloglog")
  expect_equal(.tox_h(m, c(2, 30, 40, 100)), exp(c(2, 30, 40, 100)))
})

# M3 (Cauchy), parameter set 8: the optimal design has four doses
.set8 <- function(d) TH0 * (1 + d * c(-1, 1, 1, -1))

test_that("the solver adds the dose a short first pass missed", {
  for (d in c(0.2, 0.3)) {
    o <- solve_dlord(.set8(d), -1.204, 0.2, "M3C", max_iter = 1200, x_U = 5.768)
    expect_length(o$x, 4)
    expect_lt(o$max_phi, 1e-5)
  }
})

test_that("information that vanishes is refused in words, not by Lapack", {
  expect_error(solve_dlord(c(0.855, 0.566, -800, 1), -1.2, 0.2, "M1", x_U = 5.7),
               class = "dlord_illposed")
})

test_that("a far-off theta gives an optimal design or says it has none", {
  r <- tryCatch(solve_dlord(c(0.855, 0.566, -400, 1), -1.2, 0.2, "M1",
                            x_U = 5.7), dlord_uncertified = function(e) NULL)
  if (!is.null(r)) expect_lt(r$max_phi, 1e-5) else succeed()
})
