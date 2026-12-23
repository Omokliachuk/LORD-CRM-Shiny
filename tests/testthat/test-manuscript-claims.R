# Claims the manuscript makes about the estimator and the design region.
# Each one is asserted here so a reviewer can re-run it with testthat rather
# than hunting for a stand-alone script.

source("../../paper_sim.R", local = TRUE)

th0 <- PAPER$theta0
xk  <- c(-1.204, 2.3234, 4.3817)
nk  <- c(14, 18, 18)

# the exact multinomial expected information at one dose:
#   I = sum_alpha (grad pi_alpha)(grad pi_alpha)^T / pi_alpha
efim_exact <- function(x, th, m) {
  z1 <- th[1] + th[2] * x; z2 <- th[3] + th[4] * x
  Gv <- m$G(z1); gv <- m$g(z1)
  Fv <- .tox_p(m, z2); fv <- .tox_h(m, z2) * (1 - Fv)
  pi <- c((1 - Gv) * (1 - Fv), Gv * (1 - Fv), Fv)
  d1 <- c(-gv * (1 - Fv),  gv * (1 - Fv), 0)          # d pi / d z1
  d2 <- c(-(1 - Gv) * fv,  -Gv * fv,       fv)        # d pi / d z2
  I <- matrix(0, 4, 4)
  for (a in 1:3) {
    u <- c(d1[a], d1[a] * x, d2[a], d2[a] * x)
    I <- I + outer(u, u) / pi[a]
  }
  I
}

test_that("the elemental information has no efficacy/toxicity cross block", {
  for (k in c("M1", "M2", "M3C", "M4")) {
    m <- CR_MODELS[[k]]
    for (x in xk) {
      I <- efim_exact(x, th0, m)
      expect_lt(max(abs(I[1:2, 3:4])), 1e-15)
      fb <- design_fim_blocks(x, 1, th0, m)
      expect_equal(I[1:2, 1:2], fb$ME, tolerance = 1e-8)
      expect_equal(I[3:4, 3:4], fb$MT, tolerance = 1e-8)
    }
  }
})

test_that("the penalty is one half the log determinant of the joint information", {
  for (k in c("M1", "M2", "M3C", "M4")) {
    m  <- CR_MODELS[[k]]
    fb <- design_fim_blocks(xk, nk, th0, m)
    In <- rbind(cbind(fb$ME, matrix(0, 2, 2)),
                cbind(matrix(0, 2, 2), fb$MT))
    expect_equal(as.numeric(0.5 * determinant(In, logarithm = TRUE)$modulus),
                 as.numeric(calc_firth_penalty(th0, xk, nk, m)), tolerance = 1e-9)
  }
})

test_that("the joint log-likelihood is an efficacy binomial plus a toxicity binomial", {
  n3 <- c(0, 2, 6); n2 <- c(7, 9, 5); n1 <- nk - n2 - n3
  for (k in c("M1", "M2", "M3C", "M4")) {
    m  <- CR_MODELS[[k]]
    z1 <- th0[1] + th0[2] * xk; z2 <- th0[3] + th0[4] * xk
    Gv <- m$G(z1); Fv <- .tox_p(m, z2)
    joint <- sum(n1 * log((1 - Gv) * (1 - Fv)) +
                 n2 * log(Gv * (1 - Fv)) + n3 * log(Fv))
    split <- sum(n2 * log(Gv) + n1 * log(1 - Gv)) +
             sum(n3 * log(Fv) + (n1 + n2) * log(1 - Fv))
    expect_equal(joint, split, tolerance = 1e-9)
  }
})

test_that("M1 is a canonical exponential family in the four parameters", {
  # log L = sum_k [ n2k a_k + n3k b_k
  #                 - (n1k+n2k) log(1+e^a_k) - n_k log(1+e^b_k) ]
  # with a_k = theta1 + theta2 x_k and b_k = theta3 + theta4 x_k.
  n3 <- c(0, 2, 6); n2 <- c(7, 9, 5); n1 <- nk - n2 - n3
  a  <- th0[1] + th0[2] * xk; b <- th0[3] + th0[4] * xk
  canonical <- sum(n2 * a + n3 * b - (n1 + n2) * log1p(exp(a)) - nk * log1p(exp(b)))
  m <- CR_MODELS[["M1"]]
  Gv <- m$G(a); Fv <- .tox_p(m, b)
  expect_equal(sum(n1 * log((1 - Gv) * (1 - Fv)) +
                   n2 * log(Gv * (1 - Fv)) + n3 * log(Fv)),
               canonical, tolerance = 1e-9)
})

test_that("the penalty gradient matches the MLE's first-order bias, and the cross term is a small part of it", {
  # Firth: bias(theta_hat) = -I_n^{-1} grad[(1/2) log|I_n|] + O(n^-2).
  # The manuscript quotes, at n = 800 under M1, a total coefficient of
  # (+0.125, -0.028) for (theta3, theta4), of which the ln|M_{E|T.}| part is
  # (-0.001, 0.000).
  m   <- CR_MODELS[["M1"]]
  des <- solve_dlord(th0, PAPER$x_L, PAPER$Gamma, m, x_U = PAPER$x_U)
  n   <- 800
  nk  <- round(n * des$rho); nk[length(nk)] <- n - sum(nk[-length(nk)])
  h   <- 1e-5
  gE <- gT <- numeric(4)
  for (j in 1:4) {
    tp <- th0; tm <- th0; tp[j] <- tp[j] + h; tm[j] <- tm[j] - h
    fe <- design_fim_blocks(xk, nk, tp, m); fm <- design_fim_blocks(xk, nk, tm, m)
    gE[j] <- 0.5 * (determinant(fe$ME, logarithm = TRUE)$modulus -
                    determinant(fm$ME, logarithm = TRUE)$modulus) / (2 * h)
    gT[j] <- 0.5 * (determinant(fe$MT, logarithm = TRUE)$modulus -
                    determinant(fm$MT, logarithm = TRUE)$modulus) / (2 * h)
  }
  fb <- design_fim_blocks(xk, nk, th0, m)
  In <- rbind(cbind(fb$ME, matrix(0, 2, 2)),
              cbind(matrix(0, 2, 2), fb$MT))
  tot <- solve(In, gE + gT); eff <- solve(In, gE)
  expect_equal(tot[3:4], c(0.125, -0.028), tolerance = 0.01)
  expect_lt(max(abs(eff[3:4])) / max(abs(tot[3:4])), 0.02)
  # Firth predicts bias(theta_hat) = -I_n^{-1} grad[(1/2)log|I_n|], so the
  # coefficient must have the opposite sign to the MLE bias that is measured.
  expect_gt(tot[3], 0); expect_lt(tot[4], 0)
})

# --- uniqueness of the OBD ---------------------------------------------------
# pi2(x) = G(t1+t2 x) (1 - F(t3+t4 x)); its log-derivative is
#   L(x) = t2 g/G(t1+t2 x) - t4 f/Fbar(t3+t4 x).
# A + to - sign change of L is an interior maximum of pi2.

log1pexp <- function(z) pmax.int(z, 0) + log1p(exp(-abs(z)))
EFF <- list(
  M1  = list(logg = function(z) z - 2 * log1pexp(z),
             logG = function(z) -log1pexp(-z)),
  M2  = list(logg = function(z) stats::dnorm(z, log = TRUE),
             logG = function(z) stats::pnorm(z, log.p = TRUE)),
  M3C = list(logg = function(z) stats::dcauchy(z, log = TRUE),
             logG = function(z) stats::pcauchy(z, log.p = TRUE)),
  M4  = list(logg = function(z) z - exp(pmin.int(z, 700)),
             logG = function(z) ifelse(z < -30, z, log(-expm1(-exp(z)))))
)
count_maxima <- function(theta, k, lo = -80, hi = 80, n = 160001) {
  e <- EFF[[k]]
  xs <- seq(lo, hi, length.out = n)
  L <- theta[2] * exp(e$logg(theta[1] + theta[2] * xs) -
                      e$logG(theta[1] + theta[2] * xs)) -
       theta[4] * plogis(theta[3] + theta[4] * xs)   # logistic toxicity: f/Fbar = F
  ok <- which(is.finite(L)); s <- sign(L[ok]); s <- s[s != 0]
  if (length(s) < 2) return(0L)
  ch <- which(diff(s) != 0)
  sum(s[ch] > 0 & s[ch + 1] < 0)
}

test_that("g/G is non-increasing for the three links that claim it", {
  zs <- seq(-400, 400, length.out = 200001)
  for (k in c("M1", "M2", "M4")) {
    e <- EFF[[k]]
    rh <- exp(e$logg(zs) - e$logG(zs))
    ok <- is.finite(rh)
    expect_true(all(diff(rh[ok]) <= 1e-12))
  }
  # and it is NOT for Cauchy, which is why the paper checks Cauchy directly
  e <- EFF[["M3C"]]
  rh <- exp(e$logg(zs) - e$logG(zs)); ok <- is.finite(rh)
  expect_false(all(diff(rh[ok]) <= 1e-12))
})

test_that("exactly one interior maximum at the nominal and every perturbed vector", {
  expect_equal(count_maxima(th0, "M1"), 1L)
  for (k in names(EFF)) expect_equal(count_maxima(th0, k), 1L)
  for (dl in c(0.1, 0.2, 0.3)) for (i in 2:17) {
    s <- as.numeric(expand.grid(rep(list(c(-1, 1)), 4))[i - 1, ])
    th <- th0 * (1 + dl * s)
    for (k in names(EFF)) expect_equal(count_maxima(th, k), 1L)
  }
})

test_that("truncating the design region at MED instead of x_L costs efficiency", {
  # the manuscript quotes 0.74, 0.78, 0.55 and 0.90 for M1--M4
  eff <- vapply(c("M1", "M2", "M3C", "M4"), function(k) {
    m  <- CR_MODELS[[k]]
    d1 <- solve_dlord(th0, PAPER$x_L, PAPER$Gamma, m, x_U = PAPER$x_U)
    med <- uniroot(function(x) {
      z1 <- th0[1] + th0[2] * x; z2 <- th0[3] + th0[4] * x
      (1 - m$G(z1)) * (1 - .tox_p(m, z2)) - PAPER$Delta
    }, interval = c(-15, 20))$root
    d2 <- solve_dlord(th0, med, PAPER$Gamma, m, x_U = PAPER$x_U)
    # D-efficiency of d2 measured on d1's own region
    exp((dlord_logdet(d2$x, d2$rho, th0, m) - d1$logdet) / 4)
  }, 0)
  expect_equal(unname(eff), c(0.74, 0.78, 0.55, 0.90), tolerance = 0.01)
})
