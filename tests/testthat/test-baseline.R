# Guards "truth panel off == main": the fixture was produced by main's engine.
base <- readRDS(test_path("fixtures", "baseline.rds"))

test_that("engine reproduces main bit-for-bit", {
  for (mk in c("M1", "M3", "M4")) {
    expect_identical(baseline_pipeline(mk), base[[mk]], label = mk)
  }
})
