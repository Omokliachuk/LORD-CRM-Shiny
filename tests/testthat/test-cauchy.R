# The Cauchy link G(z) = 1/2 + atan(z)/pi as a candidate to replace M3. It is a
# registry entry like the others (key "M3C"); the paper's M3 key can be made to
# mean it with settings$m3_link = "cauchy".

source("../../paper_sim.R", local = TRUE)

m <- CR_MODELS[["M3C"]]
th0 <- PAPER$theta0

test_that("the link is the Cauchy distribution function and its density", {
  expect_identical(m$label, "Cauchy")
  z <- c(-50, -3, -0.5, 0, 0.7, 4, 1e4)
  expect_equal(m$G(z), 0.5 + atan(z) / pi, tolerance = 1e-12)
  expect_equal(m$g(z), 1 / (pi * (1 + z^2)), tolerance = 1e-12)
  expect_equal(m$G(0), 0.5)
  expect_equal(m$G(-z) + m$G(z), rep(1, length(z)), tolerance = 1e-12)
  h <- 1e-6                                          # g is the derivative of G
  zz <- c(-4, -1, 0.3, 2)
  expect_equal((m$G(zz + h) - m$G(zz - h)) / (2 * h), m$g(zz), tolerance = 1e-6)
})

test_that("the log tails are exact where the plain probabilities are not", {
  z <- c(-3, 0, 2)
  expect_equal(m$logG(z), log(m$G(z)), tolerance = 1e-12)
  expect_equal(m$logGc(z), log1p(-m$G(z)), tolerance = 1e-12)
  # a Cauchy tail is polynomial: G(-1e8) = 1/(pi * 1e8), no floor at 1e-12
  expect_equal(m$logG(-1e8), -log(pi * 1e8), tolerance = 1e-6)
  expect_equal(m$logGc(1e8), -log(pi * 1e8), tolerance = 1e-6)
  w <- m$winfo(z)                                    # g^2 / (G (1 - G))
  expect_equal(w, m$g(z)^2 / (m$G(z) * (1 - m$G(z))), tolerance = 1e-10)
  expect_true(all(is.finite(m$winfo(c(-1e8, 1e8)))))
  expect_true(all(m$winfo(c(-1e8, 1e8)) >= 0))
})

test_that("the efficacy fit uses the cauchit link and recovers a Cauchy truth", {
  expect_identical(m$glm_link, "cauchit")
  expect_equal(.eff_q(m, c(0.1, 0.5, 0.9)), stats::qcauchy(c(0.1, 0.5, 0.9)))
  x <- rep(seq(-1, 5, length.out = 7), each = 4000)
  set.seed(3)
  y <- rbinom(length(x), 1, m$G(0.855 + 0.566 * x))
  b <- unname(coef(glm(y ~ x, family = binomial(link = "cauchit"))))
  expect_equal(b, c(0.855, 0.566), tolerance = 0.06)
})

test_that("there is a D-optimal design at the nominal values, and it is optimal", {
  d <- solve_dlord(th0, PAPER$x_L, PAPER$Gamma, "M3C", x_U = PAPER$x_U)
  expect_equal(sum(d$rho), 1, tolerance = 1e-8)
  expect_true(all(d$rho > 0))
  expect_true(all(d$x >= PAPER$x_L - 1e-9 & d$x <= d$mtd + 1e-9))
  expect_equal(d$mtd, (log(0.2 / 0.8) - th0[3]) / th0[4])
  expect_true(min(d$x) <= PAPER$x_L + 1e-6)          # the restricted range's ends
  expect_true(max(d$x) >= d$mtd - 1e-6)
  gr <- seq(PAPER$x_L, d$mtd, length.out = 600)       # equivalence theorem
  expect_lte(max(sensitivity_function(gr, d, th0, "M3C")), 1e-4)
  expect_lt(min(abs(sensitivity_function(d$x, d, th0, "M3C"))), 1e-5)
})

test_that("target doses agree with a brute-force search", {
  tt <- get_target_doses(th0, Gamma = 0.2, Delta = 0.2, model = "M3C")
  x <- seq(-15, 20, length.out = 350001)
  z1 <- th0[1] + th0[2] * x; z2 <- th0[3] + th0[4] * x
  pi1 <- (1 - m$G(z1)) * (1 - plogis(z2))
  pi2 <- m$G(z1) * (1 - plogis(z2))
  expect_equal(unname(tt[["OBD"]]), x[which.max(pi2)], tolerance = 1e-3)
  expect_equal(unname(tt[["MinED"]]), x[which(pi1 <= 0.2)[1]], tolerance = 1e-3)
  expect_equal(unname(tt[["MTD"]]), (log(0.2 / 0.8) - th0[3]) / th0[4])
})

test_that("the paper's M3 can be set to mean it, and a unit runs", {
  s <- modifyList(PAPER, list(m3_link = "cauchy"))
  expect_identical(.paper_model("M3", s), "M3C")
  expect_identical(.paper_model("M1", s), "M1")
  expect_identical(.paper_model("M3", modifyList(PAPER, list(m3_link = "exact"))),
                   "M3")
  expect_identical(.paper_model("M3", modifyList(PAPER, list(m3_link = "smooth"))),
                   M3_SMOOTH)
  out <- withr::local_tempdir()
  old <- PAPER; PAPER <<- s                  # paper_run reads the settings from here
  on.exit(PAPER <<- old, add = TRUE)
  suppressMessages(paper_run(out, units = "s5_M3", N_sim = 8, n_cores = 2,
                             code_id = "test"))
  t <- read.csv(file.path(out, "s5_M3", "trials.csv.gz"))
  expect_identical(nrow(t), 8L * 4L * 2L)
  expect_true(any(t$fail == 0))
  man <- read.dcf(file.path(out, "s5_M3", "manifest.dcf"))
  expect_identical(unname(man[1, "m3_link"]), "cauchy")
})

test_that("the default list of models for the grids stays the paper's four", {
  expect_identical(eval(formals(solve_dlord_all)$models), c("M1", "M2", "M3", "M4"))
})

test_that("the paper calls the Cauchy entry M3 on every plot and in every list", {
  expect_identical(.model_facet("M3C"), "M3: Cauchy")
  expect_identical(.model_facet("M3"), "M3: Exponential")      # the original
  expect_identical(.model_facet("M1"), "M1: Logistic")
  expect_identical(paper_model_keys(PAPER), c("M1", "M2", "M3C", "M4"))
  expect_identical(paper_model_keys(modifyList(PAPER, list(m3_link = "exact"))),
                   c("M1", "M2", "M3", "M4"))
})

test_that("the panels of the design figures say M3: Cauchy", {
  mk <- c("M1", "M3C")
  des <- solve_dlord_all(th0, PAPER$x_L, PAPER$Gamma, mk, x_U = PAPER$x_U)
  p1 <- plot_pi_theoretical(th0, Gamma = 0.2, Delta = 0.2, x_L = PAPER$x_L,
                            x_U = PAPER$x_U, models = mk, designs = des)
  p2 <- plot_sensitivity_grid(th0, PAPER$x_L, PAPER$x_U, Gamma = 0.2, Delta = 0.2,
                              models = mk, designs = des)
  for (p in list(p1, p2)) {
    lab <- as.character(ggplot2::ggplot_build(p)$layout$layout$model_lab)
    expect_true("M3: Cauchy" %in% lab)
    expect_false(any(grepl("M3C", lab)))
  }
})
