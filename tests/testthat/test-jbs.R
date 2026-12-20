# What the engine needs to reproduce the draft of Sections 5-7. Reference numbers
# for the designs and target doses come from the draft's own data files (Julia).

YR_WINDOW <- c(-8.176, 12.740)
XL <- -1.204
XU <- 5.768

test_that("solve_dlord keeps doses at or below x_U when the MTD is higher", {
  th6 <- c(0.684, 0.4528, -6.9216, 0.8)          # MTD 6.92, above x_U
  free <- solve_dlord(th6, XL, 0.2, "M1")
  expect_gt(max(free$x), XU)
  d <- solve_dlord(th6, XL, 0.2, "M1", x_U = XU)
  expect_equal(d$x,   c(-1.204, 3.27667, 5.768), tolerance = 1e-3)
  expect_equal(d$rho, c(0.28404, 0.34756, 0.36840), tolerance = 1e-3)
  expect_equal(d$mtd, free$mtd)                  # still the MTD, not the cap
  expect_lt(d$max_phi, 1e-3)
  # A cap above the MTD changes nothing
  expect_identical(solve_dlord(TH0, XL, 0.2, "M1", x_U = XU),
                   solve_dlord(TH0, XL, 0.2, "M1"))
})

test_that("a probit toxicity link moves the targets and the design", {
  pp <- with_tox_link("M2", "probit")
  expect_equal(unname(get_target_doses(TH0, model = pp)),
               c(-0.023637, 3.001271, 4.926378), tolerance = 1e-4)
  d <- solve_dlord(TH0, XL, 0.2, pp, x_U = XU)
  expect_equal(d$x,   c(-1.204, 1.34456, 3.54021, 4.92638), tolerance = 1e-3)
  expect_equal(d$rho, c(0.24465, 0.13343, 0.36121, 0.26071), tolerance = 2e-3)
  # the logistic link stays exactly what it was
  expect_identical(get_target_doses(TH0, model = with_tox_link("M1", "logit")),
                   get_target_doses(TH0, model = "M1"))
})

test_that("both estimators use the model's toxicity link", {
  pp <- with_tox_link("M2", "probit")
  x <- c(-1.204, 1.34, 3.54, 4.93)
  d <- data.frame(x = x, n1 = c(6, 3, 6, 3), n2 = c(9, 5, 14, 8),
                  n3 = c(0, 1, 3, 4))
  e <- estimate_mle(d, x, rowSums(d[, -1]), model = pp)
  ref <- unname(coef(glm(cbind(n3, n1 + n2) ~ x, data = d,
                         family = binomial("probit"))))
  expect_equal(e$theta_est[3:4], ref, tolerance = 1e-4)
  f <- estimate_fmle(d, x, rowSums(d[, -1]), theta_init = TH0, model = pp)
  g <- estimate_fmle(d, x, rowSums(d[, -1]), theta_init = TH0, model = "M2")
  expect_gt(abs(f$theta_est[4] - g$theta_est[4]), 0.1)
})

test_that("the acceptance window rejects targets outside it", {
  th <- c(1, 0.5, -5, 1)
  tg <- c(MinED = -9, OBD = 3, MTD = 4)
  expect_identical(filter_reason(th, tg, 30), 0L)
  expect_identical(filter_reason(th, tg, 30, window = YR_WINDOW), 3L)
  tg[1] <- -8
  expect_identical(filter_reason(th, tg, 30, window = YR_WINDOW), 0L)
})

test_that("random allocation randomises each patient and pairs across designs", {
  d <- solve_dlord(TH0, XL, 0.2, "M1")
  s <- pregenerate_datasets(400, c(30, 60), d$x, d$rho, TH0, model = "M1",
                            seed = 7, allocation = "random")
  n_k <- sapply(s[["30"]], function(z) z$n1 + z$n2 + z$n3)
  expect_true(all(colSums(n_k) == 30))
  expect_gt(length(unique(n_k[1, ])), 3)
  expect_equal(rowMeans(n_k) / 30, d$rho, tolerance = 0.05)
  expect_null(attr(s[["30"]], "n_k"))
  expect_identical(s[["60"]][[1]]$x, d$x)
  # same seed, same design, same data: analysis models can be compared pairwise
  again <- pregenerate_datasets(400, c(30, 60), d$x, d$rho, TH0, model = "M1",
                                seed = 7, allocation = "random")
  expect_identical(s, again)
})

test_that("run_simulation fits each dataset with its realised allocation", {
  d <- solve_dlord(TH0, XL, 0.2, "M1")
  s <- pregenerate_datasets(6, 45, d$x, d$rho, TH0, model = "M1", seed = 3,
                            allocation = "random")
  r <- sim_quiet("FMLE", sim_data = s, x_k = d$x, theta_start = TH0,
                 stability_lim = Inf, window = YR_WINDOW, n_cores = 2,
                 model = "M1")
  i <- which(r$exists == 1)[1]
  z <- s[["45"]][[i]]
  ref <- estimate_fmle(z, d$x, z$n1 + z$n2 + z$n3, theta_init = TH0, model = "M1")
  expect_equal(unname(unlist(r[i, paste0("theta", 1:4)])), ref$theta_est)
})

test_that("run_simulation takes a model with a probit toxicity link", {
  pp <- with_tox_link("M2", "probit")
  d <- solve_dlord(TH0, XL, 0.2, pp, x_U = XU)
  truth <- make_truth(TH0, "M2", tox_link = "probit")
  s <- pregenerate_datasets(4, 90, d$x, d$rho, TH0, seed = 3, truth = truth,
                            allocation = "random")
  r <- sim_quiet("FMLE", sim_data = s, x_k = d$x, theta_start = TH0,
                 n_cores = 2, model = pp)
  expect_identical(unique(r$model), "M2")
  expect_equal(r$MTD, (qnorm(0.2) - r$theta3) / r$theta4)
})

test_that("working_limit is where the working-model fit converges", {
  d <- solve_dlord(TH0, XL, 0.2, "M1")
  truth <- make_truth(TH0, "M2", tox_link = "probit")
  expect_equal(working_limit(truth, d, "M1"),
               c(1.64135, 1.13501, -14.6556, 2.79596), tolerance = 1e-3)
})
