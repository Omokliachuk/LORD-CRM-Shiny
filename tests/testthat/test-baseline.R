# Guards "truth panel off == main": the fixture was produced by main's engine.
# M3 MLE is the exception, fixed after it (see without_m3_mle()).
base <- readRDS(test_path("fixtures", "baseline.rds"))

test_that("engine reproduces main bit-for-bit", {
  for (mk in c("M1", "M3", "M4")) {
    new <- baseline_pipeline(mk)
    # `fail` was added after main; everything main produced must be unchanged.
    expect_identical(without_m3_mle(dplyr::select(new, -fail)),
                     without_m3_mle(base[[mk]]), label = mk)
  }
})
