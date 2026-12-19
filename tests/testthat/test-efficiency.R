th <- c(0.855, 0.566, -5.768, 1.0)

test_that("efficiency is 1 at the truth", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  r <- d_efficiency(d, th, -1.2)
  expect_equal(r$eff, 1, tolerance = 1e-6)
  expect_equal(r$eff_in_range, 1, tolerance = 1e-6)
})

test_that("efficiency equals the determinant ratio computed independently", {
  # design_fim_blocks() builds the information matrix point by point, a
  # different code path from the dlord_logdet() used inside d_efficiency().
  nom <- solve_dlord(th, -1.2, 0.2, "M1")
  tt  <- th * c(1, 1, 1, 0.8)
  r   <- d_efficiency(nom, tt, -1.2)
  detM <- function(d) {
    b <- design_fim_blocks(d$x, d$rho, tt, "M1"); det(b$ME) * det(b$MT)
  }
  expect_equal(r$eff, (detM(nom) / detM(r$oracle))^(1 / 4), tolerance = 1e-8)
})

test_that("efficacy-side errors are nearly free", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  expect_gt(d_efficiency(d, th * c(1, 1.2, 1, 1), -1.2)$eff, 0.99)
})

test_that("too-high nominal MTD is unsafe", {
  d  <- solve_dlord(th, -1.2, 0.2, "M1")
  tt <- th * c(1, 1, 1, 1.2)
  s  <- design_safety(d, make_truth(tt, "M1"), n = 60)
  r  <- d_efficiency(d, tt, -1.2)
  expect_equal(s$share_above, 0.358, tolerance = 0.01)
  expect_equal(s$share_above, d$rho[length(d$rho)])
  expect_equal(s$n_above, 60 * s$share_above)
  expect_equal(s$max_ptox, plogis(tt[3] + tt[4] * max(d$x)))
  expect_equal(s$exp_tox, sum(d$rho * plogis(tt[3] + tt[4] * d$x)))
  expect_lte(r$eff_in_range, 1)
  expect_lt(r$eff_in_range, r$eff)
})

test_that("a design inside the true range has nothing above the MTD", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  s <- design_safety(d, make_truth(th, "M1"))
  expect_identical(s$share_above, 0)
  expect_null(s$n_above)
})

test_that("a truth whose toxicity never reaches Gamma is safe, not unknown", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  s <- design_safety(d, make_truth(th, "M1", upsilon = -0.08))
  expect_true(is.na(s$true_mtd))
  expect_identical(s$share_above, 0)
})

test_that("in-range efficiency is 0 with one dose left and NA with none", {
  one <- list(x = c(0, 5), rho = c(0.5, 0.5))     # true MTD is 4.38
  none <- list(x = c(5, 6), rho = c(0.5, 0.5))
  expect_identical(d_efficiency(one, th, -1.2)$eff_in_range, 0)
  expect_true(is.na(d_efficiency(none, th, -1.2)$eff_in_range))
})

test_that("profile shape", {
  p <- deff_profile(th, -1.2, pct = c(-.1, .1))
  expect_equal(nrow(p), 8)
  expect_named(p, c("param", "pct", "true_mtd", "eff", "eff_in_range",
                    "share_above", "exp_tox", "eff_capped"))
  expect_setequal(p$param, paste0("theta", 1:4))
  up4 <- p[p$param == "theta4" & p$pct == .1, ]
  expect_lt(up4$true_mtd, 4.38)
  expect_gt(up4$share_above, 0)
})

test_that("a truth with no optimal design gives NA rows, not an error", {
  # M3: theta1 x 0.7 moves the start of the link's support inside the dose
  # range, so solve_dlord() refuses to return an oracle there.
  p <- deff_profile(th, -1.2, model = "M3", pct = c(-.3, 0), which = 1)
  expect_true(is.na(p$eff[p$pct == -.3]))
  expect_equal(p$eff[p$pct == 0], 1, tolerance = 1e-6)
})

test_that("the profile plot builds", {
  p <- deff_profile(th, -1.2, pct = c(-.1, 0, .1), which = c(3, 4))
  expect_s3_class(plot_deff_profile(p), "ggplot")
  expect_silent(ggplot2::ggplot_build(plot_deff_profile(p)))
})

test_that("capping at the true MTD has no jump where removing a dose does", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  r <- d_efficiency(d, th * c(1, 1, 1, 1.001), -1.2)
  expect_lt(r$eff_in_range, 0.5)      # top dose removed outright
  expect_gt(r$eff_capped, 0.999)      # top dose moved down by 0.004
  expect_lte(r$eff_capped, 1 + 1e-6)  # capped design is inside the range
})

test_that("capped efficiency equals eff when no dose is above the true MTD", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  r <- d_efficiency(d, th * c(1, 1, 1, 0.8), -1.2)
  expect_equal(r$eff_capped, r$eff, tolerance = 1e-12)
})
