# Guards "truth panel off == main": the fixture was produced by main's engine.
# The engine differs from it in two places, all fixed after it:
#   * FMLE of M1, M2 and M4 now searches from more starting points and no
#     longer floors small probabilities: an estimate may differ, but only if it
#     is no worse in penalised likelihood than main's
#   * for the same floor, M4 design doses move by about 1e-8
base <- readRDS(test_path("fixtures", "baseline.rds"))

test_that("engine reproduces main", {
  for (mk in c("M1", "M4")) {
    # `fail` was added after main; everything else main produced is compared.
    new <- as.data.frame(dplyr::select(baseline_pipeline(mk), -fail))
    old <- as.data.frame(base[[mk]])
    mle <- new$method == "MLE"
    expect_equal(new[mle, ], old[mle, ],
                 tolerance = 1e-6, label = paste(mk, "MLE"))
    inp   <- baseline_inputs(mk)
    sets  <- unlist(unname(inp$sim), recursive = FALSE)
    nk    <- rep(lapply(inp$sim, attr, "n_k"), lengths(inp$sim))
    a     <- new[!mle, ]; b <- old[!mle, ]
    th    <- paste0("theta", 1:4)
    moved <- which(a$exists != b$exists |
                     rowSums(abs(a[th] - b[th]) > 1e-6, na.rm = TRUE) > 0)
    same  <- setdiff(seq_len(nrow(a)), moved)
    expect_equal(a[same, ], b[same, ], tolerance = 1e-6,
                 label = paste(mk, "FMLE, unmoved trials"))
    slack <- 1e-6                                   # the search tolerance
    expect_identical(a$exists, b$exists, label = paste(mk, "acceptance"))
    expect_lt(length(moved), 0.05 * nrow(a))
    for (i in moved[a$exists[moved] == 1 & b$exists[moved] == 1]) {
      f <- function(p) as.numeric(neg_penalized_ll(unlist(p), sets[[i]],
                                                   inp$d$x, nk[[i]], mk))
      expect_lt(f(a[i, th]), f(b[i, th]) + slack, label = paste(mk, "trial", i))
    }
  }
})
