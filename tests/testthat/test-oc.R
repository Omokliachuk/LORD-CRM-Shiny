base <- readRDS(test_path("fixtures", "baseline.rds"))
res  <- base$M1
is_theta <- function(oc) grepl("^theta", oc$parameter)

test_that("default call unchanged", {
  for (mk in c("M1", "M3", "M4")) {
    expect_identical(compute_oc(base[[mk]], TH0, 0.2, 0.2, model = mk),
                     base$oc[[mk]], label = mk)
  }
})

test_that("the fail column does not leak into the OC table", {
  with_fail <- res
  with_fail$fail <- ifelse(res$exists == 1, 0, 1)
  expect_identical(compute_oc(with_fail, TH0, model = "M1"), base$oc$M1)
})

test_that("true_targets override is used", {
  oc <- compute_oc(res, TH0, true_targets = c(MinED = 0, OBD = 0, MTD = 0))
  got  <- oc[oc$parameter == "MTD" & oc$method == "FMLE" & oc$n == 60, ]
  kept <- res$MTD[res$exists == 1 & res$method == "FMLE" & res$n == 60]
  expect_equal(got$RMSE, sqrt(mean(kept^2)))
})

test_that("true_targets are matched by name, not position", {
  tt <- c(MinED = 1, OBD = 2, MTD = 4)
  expect_identical(compute_oc(res, TH0, true_targets = rev(tt)),
                   compute_oc(res, TH0, true_targets = tt))
})

test_that("theta rows blanked when not comparable", {
  full <- compute_oc(res, TH0)
  oc   <- compute_oc(res, TH0, theta_comparable = FALSE)
  expect_true(all(is.na(oc$RMSE[is_theta(oc)])))
  expect_true(all(is.na(oc$Rel_Bias[is_theta(oc)])))
  expect_false(any(is.nan(oc$RMSE)))
  # Mean and SD are properties of the estimates alone and stay.
  expect_identical(oc$Mean, full$Mean)
  expect_identical(oc$SD, full$SD)
  expect_identical(oc[!is_theta(oc), ], full[!is_theta(full), ])
})

test_that("an unsolvable true target gives NA, not NaN", {
  oc  <- compute_oc(res, TH0, true_targets = c(MinED = NA, OBD = 2, MTD = 4))
  med <- oc[oc$parameter == "MinED", ]
  expect_true(all(is.na(med$RMSE)))
  expect_false(any(is.nan(med$RMSE)))
  expect_true(all(is.finite(oc$RMSE[oc$parameter == "MTD"])))
})
