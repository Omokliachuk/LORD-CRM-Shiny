# The FMLE search in C (native/fmle_fast.c) must give what the R search gives,
# value for value: it is only a faster way to the same numbers.

source("../../paper_sim.R", local = TRUE)
options(lord.native = normalizePath("../../native"))
skip_if_not(fast_load(), "the C search cannot be built here")

S <- PAPER
trial_sets <- function(mk, truth_id = 6, N = 12, nominal = TRUE) {
  model <- .paper_model(mk, S)
  d <- if (nominal) .paper_lord(S$theta0, mk, S)
       else uniform_design(S$theta0, S$x_L, S$Gamma, x_U = S$x_U)
  th <- unname(unlist(paper_grid(0.2, S$theta0)[truth_id, paste0("theta", 1:4)]))
  truth <- make_truth(th, model)
  list(model = model, d = d,
       sets = pregenerate_datasets(N, 60, d$x, d$rho, truth$theta,
                                   model = truth$model, seed = 1, truth = truth,
                                   allocation = "random", stream = truth_id)[[1]])
}

test_that("the C search returns the estimates of the R search, bit for bit", {
  expect_true(is.loaded("fmle_fit", PACKAGE = "fmle_fast"))   # the C path is the one tested
  for (mk in c("M1", "M2", "M3", "M4")) for (nominal in c(TRUE, FALSE)) {
    z <- trial_sets(mk, nominal = nominal)
    for (s in z$sets) {
      nk <- s$n1 + s$n2 + s$n3
      expect_identical(
        estimate_fmle(s, z$d$x, nk, S$theta0, z$model, native = TRUE),
        estimate_fmle(s, z$d$x, nk, S$theta0, z$model, native = FALSE))
    }
  }
})

test_that("unusual counts give the same answer too", {
  x <- c(-1.2, 1, 2.5, 4, 5.7)
  tab <- list(                                   # n1, n2, n3 at each dose
    list(c(10, 8, 0, 0, 0), c(0, 2, 6, 3, 0), c(0, 0, 4, 9, 10)),   # clean
    list(c(0, 0, 0, 0, 0), c(0, 0, 0, 0, 0), c(0, 0, 0, 0, 12)),    # empty doses
    list(c(12, 12, 12, 12, 12), c(0, 0, 0, 0, 0), c(0, 0, 0, 0, 0)),# nobody responds
    list(c(0, 0, 0, 0, 0), c(0, 0, 0, 0, 0), c(12, 12, 12, 12, 12)))# everybody toxic
  for (mk in c("M1", "M2", "M3C", "M4")) for (t in tab) {
    s <- data.frame(x = x, n1 = t[[1]], n2 = t[[2]], n3 = t[[3]])
    nk <- s$n1 + s$n2 + s$n3
    expect_identical(
      estimate_fmle(s, x, nk, S$theta0, mk, native = TRUE),
      estimate_fmle(s, x, nk, S$theta0, mk, native = FALSE), label = mk)
  }
})

test_that("the cached starting points are the ones .search_starts() builds", {
  for (mk in c("M1", "M2", "M3", "M4")) for (nominal in c(TRUE, FALSE)) {
    z <- trial_sets(mk, nominal = nominal, N = 6)
    m <- resolve_model(z$model)
    for (s in z$sets) {
      nk <- s$n1 + s$n2 + s$n3
      expect_identical(.search_starts_fast(s, z$d$x, nk, S$theta0, m),
                       .search_starts(s, z$d$x, nk, S$theta0, m))
    }
  }
})

test_that("what the C search does not know stays in R", {
  s <- trial_sets("M1", N = 2)$sets[[1]]
  x <- s$x; nk <- s$n1 + s$n2 + s$n3
  # the exact exponential link (a threshold), and a toxicity link it has no code for
  expect_true(is.na(.fast_link(resolve_model("M3"))))
  expect_true(is.na(.fast_link(M3_SMOOTH)))
  odd <- with_tox_link("M1", "probit"); odd$tox$link <- "cloglog"
  expect_true(is.na(.fast_link(odd)))
  expect_identical(estimate_fmle(s, x, nk, S$theta0, odd, native = TRUE),
                   estimate_fmle(s, x, nk, S$theta0, odd, native = FALSE))
  expect_identical(.fast_link(resolve_model("M3C")), 3L)
  expect_identical(.fast_link(with_tox_link("M1", "probit")), 1L)
})

test_that("a probit toxicity link gives the R search's answer too", {
  for (mk in c("M1", "M2", "M3C", "M4")) {
    m <- with_tox_link(mk, "probit")
    z <- trial_sets("M2", N = 6)           # truth of the functional-form study
    truth <- make_truth(S$theta0, "M2", tox_link = "probit")
    d <- .paper_lord(S$theta0, with_tox_link("M2", "probit"), S)
    sets <- pregenerate_datasets(8, 60, d$x, d$rho, truth$theta, model = truth$model,
                                 seed = 3, truth = truth, allocation = "random",
                                 stream = 100)[[1]]
    for (s in sets) {
      nk <- s$n1 + s$n2 + s$n3
      expect_identical(estimate_fmle(s, d$x, nk, S$theta0, m, native = TRUE),
                       estimate_fmle(s, d$x, nk, S$theta0, m, native = FALSE),
                       label = mk)
    }
  }
})

test_that("the C search can be switched off", {
  withr::local_envvar(LORD_FAST = "0")
  expect_false(fast_load())
  withr::local_envvar(LORD_FAST = "")
  withr::local_options(lord.fast = FALSE)
  expect_false(fast_load())
})

test_that("run_simulation returns the replicates in order, as a serial loop", {
  z <- trial_sets("M3", N = 40)
  sim <- list("60" = z$sets); attr(sim[[1]], "n_k") <- NULL
  r <- suppressMessages(run_simulation(
    "FMLE", sim_data = sim, x_k = z$d$x, theta_start = S$theta0,
    Gamma = S$Gamma, Delta = S$Delta, window = S$window, n_cores = 2,
    model = z$model, keep_rejected = TRUE))
  want <- do.call(rbind, lapply(z$sets, function(s)
    estimate_fmle(s, z$d$x, s$n1 + s$n2 + s$n3, S$theta0, z$model)$theta_est))
  expect_identical(nrow(r), 40L)
  expect_identical(unname(as.matrix(r[paste0("theta", 1:4)])), unname(want))
})
