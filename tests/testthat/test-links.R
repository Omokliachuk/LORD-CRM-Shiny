# Every toxicity link with every efficacy link. Each is checked against a
# calculation that does not use the code under test.

G_KEYS <- c("M1", "M2", "M3C", "M4")
F_LINKS <- c("logit", "probit", "cauchit", "cloglog")
FX <- list(                      # independent toxicity CDFs
  logit   = function(z) 1 / (1 + exp(-z)),
  probit  = stats::pnorm,
  cauchit = function(z) 0.5 + atan(z) / pi,
  cloglog = function(z) 1 - exp(-exp(z)))
X_L <- -1.204; X_U <- 5.768

for_pairs <- function(f)
  for (gk in G_KEYS) for (fl in F_LINKS)
    f(with_tox_link(gk, fl), gk, fl, paste(fl, gk, sep = "/"))

test_that("each toxicity link is its CDF, with matching density and quantile", {
  z <- seq(-6, 2, 0.25)
  for (fl in F_LINKS) {
    m <- with_tox_link("M1", fl)
    expect_equal(.tox_p(m, z), FX[[fl]](z), tolerance = 1e-12, label = fl)
    h <- 1e-6
    f <- (FX[[fl]](z + h) - FX[[fl]](z - h)) / (2 * h)
    expect_equal(.tox_h(m, z), f / (1 - FX[[fl]](z)), tolerance = 1e-6, label = fl)
    expect_equal(.tox_weight(m, z), f^2 / (FX[[fl]](z) * (1 - FX[[fl]](z))),
                 tolerance = 1e-5, label = fl)
    expect_equal(.tox_p(m, .tox_q(m, c(.03, .2, .75))), c(.03, .2, .75),
                 tolerance = 1e-10, label = fl)
    expect_true(all(is.finite(.tox_weight(m, c(-800, -40, 40, 800)))), label = fl)
    expect_identical(make_truth(TH0, "M1", tox_link = fl)$probs(z)[, "pi3"],
                     .tox_p(m, TH0[3] + TH0[4] * z), label = fl)
  }
})

test_that("target doses agree with a fine grid, for all 16 pairs", {
  grid <- seq(-6, 12, by = 0.0005)
  for_pairs(function(m, gk, fl, id) {
    G <- CR_MODELS[[gk]]$G(TH0[1] + TH0[2] * grid)
    Fz <- FX[[fl]](TH0[3] + TH0[4] * grid)
    t <- get_target_doses(TH0, model = m)
    expect_equal(t[["OBD"]], grid[which.max(G * (1 - Fz))], tolerance = 2e-3,
                 label = id)
    expect_equal(t[["MTD"]], grid[which(Fz >= 0.2)[1]], tolerance = 2e-3,
                 label = id)
    expect_equal(t[["MinED"]], grid[which((1 - G) * (1 - Fz) <= 0.2)[1]],
                 tolerance = 2e-3, label = id)
  })
})

test_that("every pair has a design that passes the equivalence theorem", {
  for_pairs(function(m, gk, fl, id) {
    d <- solve_dlord(TH0, X_L, 0.2, m, x_U = X_U)
    expect_lt(d$max_phi, 1e-3, label = id)
    expect_equal(sum(d$rho), 1, label = id)
    expect_lte(max(d$x), min(d$mtd, X_U) + 1e-8, label = id)
    u <- uniform_design(TH0, X_L, 0.2, x_U = X_U, model = m)
    expect_equal(max(u$x), d$upper, label = id)
  })
})

test_that("MLE is glm with the two links", {
  for_pairs(function(m, gk, fl, id) {
    d <- solve_dlord(TH0, X_L, 0.2, m, x_U = X_U)
    truth <- make_truth(TH0, gk, tox_link = fl)
    s <- pregenerate_datasets(1, 3000, d$x, d$rho, TH0, model = truth$model,
                              seed = 3, truth = truth)[[1]][[1]]
    fit <- estimate_mle(s, d$x, s$n1 + s$n2 + s$n3, model = m)
    expect_true(fit$valid, label = id)
    eff <- unname(coef(glm(cbind(s$n2, s$n1) ~ s$x,
                           family = binomial(m$glm_link))))
    tox <- unname(coef(glm(cbind(s$n3, s$n1 + s$n2) ~ s$x,
                           family = binomial(fl))))
    expect_equal(fit$theta_est, c(eff, tox), tolerance = 1e-5, label = id)
  })
})

test_that("the C search matches the R search for all 16 pairs", {
  skip_if_not(local({ options(lord.native = normalizePath("../../native"))
                      fast_load() }), "the C search cannot be built here")
  for_pairs(function(m, gk, fl, id) {
    expect_false(is.na(.fast_link(m)), label = id)
    d <- solve_dlord(TH0, X_L, 0.2, m, x_U = X_U)
    truth <- make_truth(TH0 * c(1.2, 0.8, 0.8, 1.2), gk, tox_link = fl)
    sets <- pregenerate_datasets(8, 30, d$x, d$rho, truth$theta,
                                 model = truth$model, seed = 5, truth = truth,
                                 allocation = "random")[[1]]
    for (s in sets) {
      nk <- s$n1 + s$n2 + s$n3
      expect_identical(estimate_fmle(s, d$x, nk, TH0, m, native = TRUE),
                       estimate_fmle(s, d$x, nk, TH0, m, native = FALSE),
                       label = id)
    }
  })
})
