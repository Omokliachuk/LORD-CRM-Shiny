# Asymptotic bias order of the Firth estimator for the contingent response
# model, measured rather than assumed.
#
# Firth (1993) shows that the log-determinant penalty removes the first-order
# term of the asymptotic bias of the maximum likelihood estimator for
# canonical-link generalized linear models. For M1 (logistic efficacy, logistic
# toxicity) the joint four-parameter model is exactly such a problem: with
# canonical parameters a_k = theta1 + theta2*x_k and b_k = theta3 + theta4*x_k,
#
#   log L = sum_k [ n2k a_k + n3k b_k
#                   - (n1k+n2k) log(1+e^{a_k}) - n_k log(1+e^{b_k}) ],
#
# linear in the four parameters. So the penalty used in the paper is the joint
# Jeffreys penalty, and Firth's prediction is
#
#   bias(theta_hat) = - I_n^{-1} grad[ (1/2) log|I_n| ] + O(n^-2).
#
# This script measures both sides and compares them:
#   * the bias of the maximum likelihood estimate and of the Firth estimate at
#     sample sizes where the likelihood estimate exists in every replicate, so
#     that neither an acceptance rule nor separation filters the two estimators
#     differently;
#   * the analytic coefficient I_n^{-1} grad[(1/2) log|I_n|], and the share of
#     it that comes from ln|M_{E|T.}| alone.
#
# Run from the repository folder:  Rscript bias_order.R

for (f in c("shiny_deps.R", "dose_sim_v2.R", "paper_sim.R")) source(f)

th0 <- PAPER$theta0
m   <- CR_MODELS[["M1"]]
des <- solve_dlord(th0, PAPER$x_L, PAPER$Gamma, m, x_U = PAPER$x_U)
xs  <- des$x; rho <- des$rho

allocation <- function(n) {
  n_k <- round(n * rho); n_k[length(n_k)] <- n - sum(n_k[-length(n_k)]); n_k
}

# I_n^{-1} grad[(1/2) log|I_n|], and the part from ln|M_{E|T.}| alone
penalty_coeff <- function(n) {
  nk <- allocation(n); h <- 1e-5
  gE <- gT <- numeric(4)
  for (j in 1:4) {
    tp <- th0; tm <- th0; tp[j] <- tp[j] + h; tm[j] <- tm[j] - h
    fe <- design_fim_blocks(xs, nk, tp, m)
    fm <- design_fim_blocks(xs, nk, tm, m)
    gE[j] <- 0.5 * (determinant(fe$ME, logarithm = TRUE)$modulus -
                    determinant(fm$ME, logarithm = TRUE)$modulus) / (2 * h)
    gT[j] <- 0.5 * (determinant(fe$MT, logarithm = TRUE)$modulus -
                    determinant(fm$MT, logarithm = TRUE)$modulus) / (2 * h)
  }
  fb <- design_fim_blocks(xs, nk, th0, m)
  In <- rbind(cbind(fb$ME, matrix(0, 2, 2)),
              cbind(matrix(0, 2, 2), fb$MT))
  list(total = solve(In, gE + gT), from_eff = solve(In, gE))
}

run <- function(n, reps, seed) {
  set.seed(seed)
  n_k <- allocation(n)
  bm <- matrix(NA_real_, reps, 4); bf <- matrix(NA_real_, reps, 4)
  for (i in seq_len(reps)) {
    sd <- generate_data(th0, xs, n_k, model = m)
    a <- tryCatch(estimate_mle(sd, xs, n_k, m), error = function(e) NULL)
    b <- tryCatch(estimate_fmle(sd, xs, n_k, th0, m), error = function(e) NULL)
    if (!is.null(a) && isTRUE(a$valid)) bm[i, ] <- a$theta_est
    if (!is.null(b) && isTRUE(b$valid)) bf[i, ] <- b$theta_est
  }
  se <- function(M) apply(M, 2, function(c) { c <- c[!is.na(c)]; sd(c) / sqrt(length(c)) })
  list(bM = colMeans(bm, na.rm = TRUE) - th0, sM = se(bm),
       bF = colMeans(bf, na.rm = TRUE) - th0, sF = se(bf),
       nm = mean(!is.na(bm[, 1])), nf = mean(!is.na(bf[, 1])))
}

cat("design:", paste(sprintf("%.4f", xs), collapse = " "),
    " w:", paste(sprintf("%.4f", rho), collapse = " "), "\n\n")
cat(sprintf("%5s %6s %6s | %-34s | %-34s\n", "n", "MLE ok", "FMLE ok",
            "bias MLE  (t1 t2 t3 t4)", "bias FMLE (t1 t2 t3 t4)"))
for (n in c(200, 400, 800, 1600, 3200)) {
  r <- run(n, 4000, 31337 + n)
  cat(sprintf("%5d %6.3f %6.3f | % .3f % .3f % .3f % .3f | % .3f % .3f % .3f % .3f\n",
      n, r$nm, r$nf, r$bM[1], r$bM[2], r$bM[3], r$bM[4],
      r$bF[1], r$bF[2], r$bF[3], r$bF[4]))
  cat(sprintf("            +MC se | % .3f % .3f % .3f % .3f | % .3f % .3f % .3f % .3f\n",
      r$sM[1], r$sM[2], r$sM[3], r$sM[4], r$sF[1], r$sF[2], r$sF[3], r$sF[4]))
}

cat("\n== analytic first-order shift of the penalty, (theta3, theta4) ==\n")
for (n in c(800, 1600)) {
  p <- penalty_coeff(n)
  cat(sprintf("  n=%4d  I_n^{-1} grad[(1/2)log|I_n|] = %+.4f %+.4f\n",
              n, p$total[3], p$total[4]))
  cat(sprintf("         from ln|M_{E|T.}| alone      = %+.4f %+.4f   (%.1f%% of it)\n",
              p$from_eff[3], p$from_eff[4],
              100 * max(abs(p$from_eff[3:4])) / max(abs(p$total[3:4]))))
}
