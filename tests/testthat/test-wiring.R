th <- c(0.855, 0.566, -5.768, 1.0)
up4 <- th * c(1, 1, 1, 1.2)

test_that("with the panel off the truth is theta0 under the working model", {
  tr <- build_truth(th, "M2", differs = FALSE, theta_true = up4,
                    true_model = "M4", p_max = 0.5)
  expect_identical(tr$theta, th)
  expect_identical(tr$model, "M2")
  expect_true(tr$in_class)
})

test_that("SAME follows the working model, otherwise the true model is fixed", {
  same <- build_truth(th, "M2", differs = TRUE, theta_true = up4)
  expect_identical(same$model, "M2")
  expect_identical(same$theta, up4)
  expect_identical(build_truth(th, "M2", differs = TRUE,
                               true_model = "M4")$model, "M4")
})

test_that("panel off: reference is main's (theta0, no override, comparable)", {
  r <- truth_reference(build_truth(th, "M1"), FALSE, th, "M1", 0.2, 0.2)
  expect_identical(r$theta, th)
  expect_identical(r$targets, get_target_doses(th, 0.2, 0.2, "M1"))
  expect_null(r$true_targets)
  expect_true(r$comparable)
})

test_that("panel on: reference is the truth, comparable only within the model", {
  ref <- function(...) truth_reference(
    build_truth(th, "M1", differs = TRUE, theta_true = up4, ...),
    TRUE, th, "M1", 0.2, 0.2)
  r <- ref()
  expect_identical(r$theta, up4)
  expect_equal(r$targets[["MTD"]], 3.651, tolerance = 1e-3)
  expect_identical(r$true_targets, r$targets)
  expect_true(r$comparable)
  expect_false(ref(true_model = "M4")$comparable)
  expect_false(ref(p_max = 0.9)$comparable)
})

test_that("an unsolvable true target is named", {
  tr <- make_truth(c(th[1:3], 0.1), "M1", p_max = 0.5)
  msg <- unsolved_targets_message(targets_from_truth(tr), "M1")
  # A toxicity slope this small also puts the MTD beyond the search range.
  expect_match(msg, "M1: true MED and MTD could not be solved")
  expect_null(unsolved_targets_message(
    targets_from_truth(make_truth(th, "M1")), "M1"))
})

test_that("the safety note reports allocation above the true MTD", {
  d <- solve_dlord(th, -1.2, 0.2, "M1")
  s <- safety_note(d, make_truth(up4, "M1"), 0.2, n = 90, label = "M1")
  expect_match(s, "^M1: ")
  expect_match(s, "35\\.[789]% of patients \\(about 32 of 90\\)")
  expect_match(s, "true MTD \\(3\\.65\\)")
})

test_that("the response-curve plot adds the truth only when one is given", {
  base <- plot_pi_theoretical(th, x_L = -1.2, x_U = 5.77, models = "M1")
  off  <- plot_pi_theoretical(th, x_L = -1.2, x_U = 5.77, models = "M1",
                              truth = NULL)
  on   <- plot_pi_theoretical(th, x_L = -1.2, x_U = 5.77, models = "M1",
                              truth = make_truth(up4, "M1"))
  expect_equal(length(off$layers), length(base$layers))
  expect_gt(length(on$layers), length(base$layers))
  expect_match(on$labels$caption, "true")
  expect_silent(suppressWarnings(ggplot2::ggplot_build(on)))
})

test_that("a different truth per model is drawn in each facet", {
  tr <- list(M1 = make_truth(th, "M4"), M2 = make_truth(th, "M4"))
  on <- plot_pi_theoretical(th, x_L = -1.2, x_U = 5.77, models = c("M1", "M2"),
                            truth = tr)
  expect_silent(suppressWarnings(ggplot2::ggplot_build(on)))
})

test_that("a truth is described in one line for the report", {
  expect_null(describe_truth(NULL))
  one <- describe_truth(list(M1 = make_truth(th * c(1, 1, 1, 1.2), "M1")))
  expect_identical(one, paste0("θ = (0.855, 0.566, -5.768, 1.2); ",
                               "efficacy link M1; toxicity link logit"))
  same <- describe_truth(list(M1 = make_truth(th, "M1"),
                              M2 = make_truth(th, "M2")))
  expect_match(same, "efficacy link: the fitted model's")
  adv <- describe_truth(list(M1 = make_truth(th, "M4", kappa = -0.05,
                                             p_max = 0.7)))
  expect_match(adv, "efficacy link M4")
  expect_match(adv, "κ = -0.05")
  expect_match(adv, "plateau p_max = 0.7")
})

test_that("the pi-curve caption says which target lines are nominal", {
  p <- plot_pi_theoretical(th, x_L = -1.2, x_U = 5.77, models = "M1",
                           truth = make_truth(th * c(1, 1, 1, 1.2), "M1"))
  expect_match(p$labels$caption, "dotted target lines.*nominal")
})
