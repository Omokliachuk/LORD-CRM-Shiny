x_k <- c(-1.2, 2.02, 4.38)
n_k <- c(10L, 12L, 12L)

test_that("in-class truth targets equal get_target_doses", {
  for (mk in c("M1", "M2", "M3", "M4")) {
    expect_equal(targets_from_truth(make_truth(TH0, mk)),
                 get_target_doses(TH0, 0.2, 0.2, mk),
                 tolerance = 1e-4, label = mk)
  }
})

test_that("in-class truth generates identical data", {
  for (mk in c("M1", "M2", "M3", "M4")) {
    set.seed(1); a <- generate_data(TH0, x_k, n_k, mk)
    set.seed(1); b <- generate_data(TH0, x_k, n_k, mk,
                                    truth = make_truth(TH0, mk))
    expect_identical(a, b, label = mk)
  }
})

test_that("pregenerate_datasets passes the truth through", {
  other <- make_truth(TH0, "M4")
  a <- pregenerate_datasets(5, 30, x_k, c(.3, .35, .35), TH0, model = "M4",
                            seed = 7)
  b <- pregenerate_datasets(5, 30, x_k, c(.3, .35, .35), TH0, model = "M1",
                            seed = 7, truth = other)
  expect_identical(a, b)
})

test_that("probs rows sum to one", {
  tr <- make_truth(TH0, "M1", kappa = -0.05, p_max = 0.7, tox_link = "probit")
  P  <- tr$probs(seq(-15, 20, 0.5))
  expect_equal(unname(rowSums(P)), rep(1, nrow(P)))
  expect_true(all(P >= 0 & P <= 1))
})

test_that("in_class is TRUE only without any misspecification term", {
  expect_true(make_truth(TH0, "M2")$in_class)
  expect_false(make_truth(TH0, "M1", kappa = -0.01)$in_class)
  expect_false(make_truth(TH0, "M1", upsilon = 0.01)$in_class)
  expect_false(make_truth(TH0, "M1", p_max = 0.8)$in_class)
  expect_false(make_truth(TH0, "M1", tox_link = "cloglog")$in_class)
})

test_that("make_truth refuses bad input instead of falling back to M1", {
  expect_error(make_truth(TH0, "M7"), "model")
  expect_error(make_truth(TH0[1:3], "M1"), "theta")
  expect_error(make_truth(TH0, "M1", p_max = 1.5), "p_max")
})

test_that("out-of-class targets solve their defining equations", {
  tr <- make_truth(TH0, "M1", kappa = -0.05, upsilon = 0.02, p_max = 0.7,
                   tox_link = "probit")
  tt <- targets_from_truth(tr, Gamma = 0.25, Delta = 0.35)
  expect_named(tt, c("MinED", "OBD", "MTD"))
  expect_true(all(is.finite(tt)))
  expect_equal(unname(tr$probs(tt[["MinED"]])[, "pi1"]), 0.35, tolerance = 1e-6)
  expect_equal(unname(tr$probs(tt[["MTD"]])[, "pi3"]), 0.25, tolerance = 1e-6)
  best <- tr$probs(tt[["OBD"]])[, "pi2"]
  expect_true(all(tr$probs(seq(-15, 20, 0.001))[, "pi2"] <= best + 1e-9))
})

test_that("MinED and MTD are the FIRST crossing for a non-monotone truth", {
  # upsilon < 0: toxicity rises above Gamma and falls back below it.
  tr <- make_truth(TH0, "M1", upsilon = -0.04)
  tt <- targets_from_truth(tr)
  x  <- seq(-15, 20, 0.001)
  p3 <- tr$probs(x)[, "pi3"]
  expect_gt(sum(diff(sign(p3 - 0.2)) != 0), 1)        # really crosses twice
  expect_equal(tt[["MTD"]], x[which(p3 >= 0.2)[1]], tolerance = 1e-2)
})

test_that("unsolvable target is NA, not an error", {
  # Flat toxicity and a low efficacy plateau: pi1 never falls to Delta.
  tr <- make_truth(c(0.855, 0.566, -5.768, 0.1), "M1", p_max = 0.5)
  tt <- targets_from_truth(tr)
  expect_true(is.na(tt[["MinED"]]))
  expect_false(is.nan(tt[["MinED"]]))
})

test_that("OBD is NA when pi2 has no interior maximum", {
  tr <- make_truth(c(0.855, 0.001, -5.768, 0.001), "M1")
  expect_true(is.na(targets_from_truth(tr)[["OBD"]]))
})

test_that("M3 truth OBD is finite", {
  expect_true(is.finite(targets_from_truth(make_truth(TH0, "M3"))[["OBD"]]))
})
