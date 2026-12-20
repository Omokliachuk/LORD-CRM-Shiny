# Random numbers: a seed must fix the data on its own, the caller's generator
# must be left alone, and separate sets of trials must not share draws.

gen <- function(seed = 7, alloc = "random", n = c(30, 60))
  pregenerate_datasets(N_sim = 20, n_sizes = n, x_k = c(0, 2, 4),
                       rho_k = c(.4, .3, .3), theta_true = TH0, seed = seed,
                       allocation = alloc)

test_that("a seed gives the same data whatever generator the session uses", {
  on.exit(RNGkind("Mersenne-Twister"))
  RNGkind("Mersenne-Twister")
  a <- gen(); f <- gen(alloc = "fixed")
  RNGkind("L'Ecuyer-CMRG")
  expect_identical(gen(), a)
  expect_identical(gen(alloc = "fixed"), f)
  expect_identical(RNGkind()[1], "L'Ecuyer-CMRG")
})

test_that("seeded data generation leaves the caller's random state untouched", {
  withr::local_seed(99)
  before <- .Random.seed
  gen(); gen(alloc = "fixed")
  expect_identical(.Random.seed, before)
})

test_that("the allocation solver's restarts are fixed and touch nothing", {
  withr::local_seed(99)
  before <- .Random.seed
  a <- allocation_starts(4)
  expect_identical(.Random.seed, before)
  set.seed(5)
  expect_identical(allocation_starts(4), a)
  expect_length(a, 12)
  expect_identical(a[[1]], rep(0, 3))
  expect_length(unique(a), 12)
  expect_identical(lengths(allocation_starts(2)), rep(1L, 12))
})

# A guard rather than a new behaviour: trials that are not independent show up
# as response counts many standard errors from their expectation.
test_that("response counts agree with their expectation at every sample size", {
  x <- c(-1.204, 1.34, 3.54, 4.38); rho <- c(.3, .3, .25, .15)
  N <- 5000
  sim <- pregenerate_datasets(N_sim = N, n_sizes = c(30, 45, 60, 90), x_k = x,
                              rho_k = rho, theta_true = TH0, seed = 12345,
                              allocation = "random")
  m <- resolve_model("M1")
  G <- m$G(TH0[1] + TH0[2] * x); H <- plogis(TH0[3] + TH0[4] * x)
  p <- c(n2 = sum(rho * G * (1 - H)), n3 = sum(rho * H))
  for (n in names(sim)) for (k in names(p)) {
    total <- sum(vapply(sim[[n]], function(d) sum(d[[k]]), numeric(1)))
    z <- (total - N * as.integer(n) * p[[k]]) /
      sqrt(N * as.integer(n) * p[[k]] * (1 - p[[k]]))
    expect_lt(abs(z), 4, label = sprintf("|z| of %s at n = %s", k, n))
  }
})
