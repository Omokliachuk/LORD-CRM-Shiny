# Numerical bugs found by review. Each test states the behaviour that was wrong.

paper_design <- list(x = c(-1.2, 0.9904, 4.3817), rho = c(0.291313, 0.459285, 0.249402))

test_that("OBD is found when the efficacy curve is steep", {
  for (case in list(list("M2", 2.7), list("M2", 4), list("M1", 60), list("M4", 60))) {
    th   <- c(0.855, case[[2]], -5.768, 1)
    want <- targets_from_truth(make_truth(th, case[[1]]))[["OBD"]]
    expect_equal(get_target_doses(th, model = case[[1]])[["OBD"]], want,
                 tolerance = 1e-3, label = paste(case[[1]], case[[2]]))
  }
})

test_that("the M4 density is zero, not NaN, far in the upper tail", {
  expect_identical(resolve_model("M4")$g(c(700, 710, 1000))[2:3], c(0, 0))
})

test_that("small probabilities are not floored in the likelihood", {
  # what one more patient at the top dose adds to the penalised log-likelihood
  added <- function(model, th, x, column) {
    nk  <- c(5, 5, 5)
    d   <- data.frame(x = x, n1 = c(2, 2, 0), n2 = c(1, 1, 0), n3 = 0)
    one <- d
    one[3, column] <- 1
    neg_penalized_ll(th, d, x, nk, model) - neg_penalized_ll(th, one, x, nk, model)
  }
  x  <- paper_design$x
  th <- c(0.855, 0.566, -5.768, 1)
  # M4, non-responder where 1 - G = exp(-exp(z1)) is about 1e-27
  x_top <- c(x[1:2], 5.768); z1 <- th[1] + th[2] * 5.768; z2 <- th[3] + 5.768
  expect_equal(as.numeric(added("M4", th, x_top, "n1")),
               -exp(z1) + plogis(z2, lower.tail = FALSE, log.p = TRUE))
  # probit, responder where G = Phi(-8) is about 6e-16
  th8 <- c(-8 - 0.566 * x[3], 0.566, -5.768, 1)
  expect_equal(as.numeric(added("M2", th8, x, "n2")),
               pnorm(-8, log.p = TRUE) +
                 plogis(th[3] + x[3], lower.tail = FALSE, log.p = TRUE))
})

test_that("small probabilities are not floored in the information weight", {
  z1 <- 3.6
  th <- c(z1, 0, -5.768, 1)
  expect_equal(eff_info_weight(0, th, "M4"),
               plogis(-5.768, lower.tail = FALSE) *
                 exp(2 * z1 - exp(z1)) / -expm1(-exp(z1)))
})

test_that("FMLE reaches the highest point found from many starts", {
  for (model in c("M4", "M2")) {
    sim <- pregenerate_datasets(200, 30, paper_design$x, paper_design$rho, TH0,
                                model = model, seed = 42)[["30"]]
    nk <- attr(sim, "n_k")
    short <- vapply(sim, function(z) {
      f <- function(p) neg_penalized_ll(p, z, paper_design$x, nk, model)
      best <- min(vapply(list(TH0, c(0, .2, -3, .3), c(0, 0, -1, 0),
                              TH0 * c(1, 2, 1.5, 2)), function(s)
        optim(s, f, method = "Nelder-Mead",
              control = list(maxit = 5000, reltol = 1e-12))$value, numeric(1)))
      f(estimate_fmle(z, paper_design$x, nk, TH0, model)$theta_est) - best > 1e-3
    }, logical(1))
    expect_identical(sum(short), 0L, label = model)
  }
})

test_that("RMSE2 is NA, not NaN, with too few estimates for four parameters", {
  df <- data.frame(exists = 1, theta1 = c(1, 2, 4), theta2 = c(2, 1, 1),
                   theta3 = c(-5, -6, -4), theta4 = c(1, 3, 2))
  v <- rmse_theta(df, TH0)
  expect_true(is.finite(v[["RMSE1"]]))
  expect_identical(unname(v[["RMSE2"]]), NA_real_)
})

test_that("a sample size with no accepted trial stays in the summary", {
  res <- data.frame(method = rep(c("MLE", "FMLE"), each = 3), n = 30,
                    theta1 = 1, theta2 = 1, theta3 = -5, theta4 = 1,
                    MinED = 0, OBD = 2, MTD = 4,
                    exists = c(0, 0, 0, 1, 1, 1), fail = "none")
  oc <- compute_oc(res, TH0)
  expect_setequal(oc$method, c("MLE", "FMLE"))
  none <- oc[oc$method == "MLE", ]
  expect_identical(nrow(none), sum(oc$method == "FMLE"))
  expect_true(all(none$N_Ascertained == 0 & is.na(none$Mean) & is.na(none$RMSE)))
})

test_that("efficiency over the dose range stops at x_U as well as the MTD", {
  th     <- c(0.855, 0.566, -7, 0.8)                    # MTD 7.02
  oracle <- solve_dlord(th, -1.2, 0.2, "M1", x_U = 5.768)
  design <- list(x = c(-1.2, 2, 4, 6.9), rho = rep(0.25, 4))
  inside <- list(x = design$x[1:3], rho = rep(1 / 3, 3))
  capped <- list(x = pmin(design$x, 5.768), rho = design$rho)
  eff <- function(d) d_efficiency(d, th, -1.2, 0.2, "M1", oracle = oracle)
  got <- eff(design)
  expect_equal(got$eff_in_range, eff(inside)$eff)
  expect_equal(got$eff_capped, eff(capped)$eff)
})

test_that("fixed allocation says so when n is too small for the design", {
  expect_error(pregenerate_datasets(1, 3, seq(-1, 3, length.out = 5),
                                    rep(0.2, 5), TH0, seed = 1), "too small")
})

test_that("a stream number must be a whole number", {
  expect_error(pregenerate_datasets(1, 30, paper_design$x, paper_design$rho, TH0,
                                    seed = 1, stream = 1.5), "whole")
})

test_that("a nearly singular information matrix is not rescued by rounding", {
  # here one efficacy weight is ordinary and the other two are essentially zero
  x <- paper_design$x; nk <- c(9, 11, 10); th <- c(4.212, 2.277, -7.53, -1.703)
  exact <- function(w) {                      # det of a 2 x 2 information matrix
    a <- nk * w                               # as a sum of positive terms
    log(a[1] * a[2] * (x[1] - x[2])^2 + a[1] * a[3] * (x[1] - x[3])^2 +
          a[2] * a[3] * (x[2] - x[3])^2)
  }
  we <- eff_info_weight(x, th, "M4"); wt <- tox_info_weight(x, th, "M4")
  expect_lt(exact(we), -500)
  expect_equal(as.numeric(calc_firth_penalty(th, x, nk, "M4")),
               0.5 * (exact(we) + exact(wt)))
  expect_equal(dlord_logdet(x, nk / 30, th, "M4"),
               exact(we) + exact(wt) - 4 * log(30))
})

test_that("a fit with no information at all is worst, not an error", {
  z <- data.frame(x = paper_design$x, n1 = c(5, 5, 5), n2 = 1, n3 = 0)
  v <- neg_penalized_ll(c(-800, 0, -5, 1), z, z$x, c(6, 6, 6), "M1")
  expect_true(is.finite(v) && v >= 1e10)
})

test_that("rejected trials can keep their estimates and the reason", {
  d   <- paper_design
  sim <- pregenerate_datasets(60, 30, d$x, d$rho, TH0, seed = 4,
                              allocation = "random")
  run <- function(method, keep) sim_quiet(method, sim_data = sim, x_k = d$x,
    theta_start = TH0, window = c(-3, 5), n_cores = 2, keep_rejected = keep)
  for (method in c("MLE", "FMLE")) {
    a <- run(method, FALSE); b <- run(method, TRUE)
    expect_identical(b$fail, a$fail)
    ok <- a$exists == 1
    expect_identical(b[ok, ], a[ok, ])
    # an estimate outside the window, or with a slope not positive, is kept
    kept <- b$fail %in% c(2, 3)
    expect_gt(sum(kept), 0)
    expect_true(all(is.finite(as.matrix(b[kept, paste0("theta", 1:4)]))))
    expect_true(all(is.na(a[!ok, paste0("theta", 1:4)])))
    # with no estimate at all there is nothing to keep
    expect_true(all(is.na(b[b$fail == 1, paste0("theta", 1:4)])))
  }
})

# --- the fast objective and the search ----------------------------------------

all_models <- list(M1 = "M1", M2 = "M2", M3 = "M3", smooth = M3_SMOOTH,
                   M4 = "M4", probit = with_tox_link("M2", "probit"))

test_that("the compiled objective is neg_penalized_ll, value for value", {
  set.seed(99)
  datasets <- list(
    data.frame(x = paper_design$x, n1 = c(5, 1, 0), n2 = c(2, 6, 9),
               n3 = c(0, 0, 3)),
    data.frame(x = paper_design$x, n1 = c(9, 0, 2), n2 = c(0, 7, 8),
               n3 = c(0, 0, 0)),
    data.frame(x = c(-1.2, 0.2, 1.6, 3.0, 4.4), n1 = c(4, 2, 0, 1, 0),
               n2 = c(0, 2, 4, 2, 3), n3 = c(0, 0, 0, 1, 2)))
  # ordinary values, then ones that push the probabilities to 0 and 1
  th <- rbind(
    matrix(c(runif(300, -3, 3), runif(300, -1, 2), runif(300, -12, 0),
             runif(300, -1, 3)), 300),
    matrix(c(runif(300, -40, 40), runif(300, -20, 20), runif(300, -60, 20),
             runif(300, -20, 20)), 300),
    c(-800, 0, -5, 1), c(0, 0, 0, 0), c(1, 1, -40, 1))
  for (model in all_models) for (z in datasets) {
    nk <- z$n1 + z$n2 + z$n3
    f  <- .make_npll(z, z$x, nk, model)
    a  <- apply(th, 1, f)
    b  <- apply(th, 1, neg_penalized_ll, sim_data = z, x_k = z$x, n_k = nk,
                model = model)
    expect_identical(a, b)
  }
})

test_that("the compiled objective allows design doses that differ from the data", {
  z  <- data.frame(x = c(-1, 1, 4), n1 = c(5, 2, 0), n2 = c(1, 4, 6),
                   n3 = c(0, 0, 2))
  xk <- c(-1.2, 1.3, 4.4)
  f  <- .make_npll(z, xk, c(6, 6, 8), "M1")
  expect_identical(f(TH0), neg_penalized_ll(TH0, z, xk, c(6, 6, 8), "M1"))
})

test_that("the maximum found does not depend on the nominal value given", {
  # probit/probit, one toxicity in one patient at the top dose: the maximum is
  # a steep toxicity curve with probabilities near 1e-13 at the low doses
  z <- data.frame(x = c(-1.204, 1.34, 3.54, 4.93), n1 = c(5, 0, 0, 0),
                  n2 = c(2, 3, 19, 0), n3 = c(0, 0, 0, 1))
  pr <- with_tox_link("M2", "probit")
  nk <- z$n1 + z$n2 + z$n3
  for (start in list(TH0, c(0, 0, 0, 0))) {
    e <- estimate_fmle(z, z$x, nk, start, pr)
    expect_lt(neg_penalized_ll(e$theta_est, z, z$x, nk, pr), 2.552)
  }
})

test_that("two very different nominal values reach the same height", {
  truths <- list(M1 = make_truth(TH0, "M1"), M4 = make_truth(TH0, "M4"),
                 smooth = make_truth(TH0, M3_SMOOTH),
                 probit = make_truth(TH0, "M2", tox_link = "probit"))
  for (name in names(truths)) {
    model <- all_models[[name]]
    d     <- solve_dlord(TH0, -1.204, 0.2, model, x_U = 5.768)   # its own design
    sets  <- pregenerate_datasets(150, 30, d$x, d$rho,
                                  TH0, model = model, seed = 11,
                                  truth = truths[[name]],
                                  allocation = "random")[[1]]
    gap <- vapply(sets, function(z) {
      nk <- z$n1 + z$n2 + z$n3
      v  <- function(start) neg_penalized_ll(
        estimate_fmle(z, d$x, nk, start, model)$theta_est,
        z, d$x, nk, model)
      abs(v(TH0) - v(c(0, 0, 0, 0)))
    }, numeric(1))
    expect_lt(max(gap), 1e-3, label = paste(name, "largest difference"))
  }
})

test_that("exact M3 is searched from the nominal value only", {
  # its penalised likelihood has no finite maximum when nobody responds at the
  # lowest dose, so a wider search would only run off further
  z  <- data.frame(x = paper_design$x, n1 = c(9, 1, 0), n2 = c(0, 10, 7),
                   n3 = c(0, 0, 2))
  nk <- z$n1 + z$n2 + z$n3
  ref <- optim(TH0, neg_penalized_ll, sim_data = z, x_k = z$x, n_k = nk,
               model = "M3", method = "Nelder-Mead",
               control = list(maxit = 2000, reltol = 1e-8))
  expect_identical(estimate_fmle(z, z$x, nk, TH0, "M3")$theta_est, ref$par)
})

# --- smoothed exponential link: exact tails ----------------------------------

smooth_L <- function(z) pmax(30 * z, 0) + log1p(exp(-abs(30 * z)))

test_that("the smoothed link has exact log-probabilities and weight", {
  m <- M3_SMOOTH
  z <- c(-0.5, -0.1, 0, 0.3, 2)                 # where the direct forms are safe
  expect_equal(m$logG(z), log(m$G(z)), tolerance = 1e-12)
  expect_equal(m$logGc(z), log1p(-m$G(z)), tolerance = 1e-12)
  expect_equal(m$winfo(z), m$g(z)^2 / (m$G(z) * (1 - m$G(z))), tolerance = 1e-10)
  # deep in the tails: G(z) = e^{30z}/30 on the left, 1 - e^{-z} on the right
  expect_equal(m$logG(c(-2, -40)), c(-60, -1200) - log(30), tolerance = 1e-12)
  expect_equal(m$logGc(c(40, 400)), c(-40, -400), tolerance = 1e-12)
  expect_equal(eff_info_weight(0, c(-1.004, 1, -10, 0.001), m),
               exp(30 * -1.004 - log(30)) * 900 * (1 - plogis(-10.000)),
               tolerance = 1e-3)
})

test_that("a responder far below the threshold costs its full likelihood", {
  x  <- c(-1.204, 2.159, 4.382)
  z  <- data.frame(x = x, n1 = c(20, 30, 0), n2 = c(1, 0, 35), n3 = c(0, 0, 4))
  nk <- z$n1 + z$n2 + z$n3
  th <- c(-4.186, 1.925, -5.634, 0.803)   # fits well only if the floor applies
  expect_gt(neg_penalized_ll(th, z, x, nk, M3_SMOOTH), 200)
  f <- estimate_fmle(z, x, nk, c(0.855, 0.566, -5.768, 1), M3_SMOOTH)
  expect_lt(neg_penalized_ll(f$theta_est, z, x, nk, M3_SMOOTH), 44.33)
})

test_that("an OBD far below the smoothed threshold is found", {
  th <- c(-1.0, 0.05, -2.0, 2.5)
  d  <- get_target_doses(th, 0.2, 0.2, M3_SMOOTH)
  expect_equal(d[["OBD"]], 0.962186, tolerance = 1e-4)
})

test_that("a fit that never found a finite objective is not valid", {
  x <- c(-1.204, 2.159, 4.382)
  z <- data.frame(x = x, n1 = c(0, 10, 0), n2 = c(0, 10, 0), n3 = c(0, 10, 0))
  f <- estimate_fmle(z, x, c(0, 30, 0), c(0.855, 0.566, -5.768, 1), "M1")
  expect_false(f$valid)
})
