base <- readRDS("fixtures/server_baseline.rds")

# The direct testServer() calls below also need to run outside the repo.
in_tempdir <- function(code) {
  old <- setwd(tempdir()); on.exit(setwd(old))
  force(code)
}
th  <- c(0.855, 0.566, -5.768, 1.0)
up4 <- th * c(1, 1, 1, 1.2)

stored <- function(r) {
  list(combined = dplyr::select(r$combined, -dplyr::any_of("fail")), oc = r$oc,
       true_targets = r$true_targets, cmp_oc = r$cmp$oc_all,
       cmp_rmse = r$cmp$rmse_all, design_oc = r$design_cmp$oc_all,
       design_rmse = r$design_cmp$rmse_all)
}

# main's fixture and today's run, without what was fixed after main: the M3 MLE
# rows, and the FMLE rows of M1, M2 and M4 (test-baseline.R checks that those
# only ever moved uphill). The rest agrees, up to the 1e-8 by which M4 design
# doses moved.
without_fixed <- function(x) {
  x <- without_m3_mle(x)
  if (!is.data.frame(x) || !"method" %in% names(x)) return(x)
  m3 <- if ("model" %in% names(x)) x$model == "M3" else FALSE
  x[x$method != "FMLE" | m3, ]
}
expect_as_main <- function(r, fixture) {
  got <- stored(r)
  expect_equal(lapply(got, without_fixed), lapply(fixture, without_fixed),
               tolerance = 1e-6)
  # and the FMLE estimates that moved are few
  new <- dplyr::filter(got$combined, method == "FMLE")
  old <- dplyr::filter(fixture$combined, method == "FMLE")
  expect_identical(nrow(new), nrow(old))
  expect_gt(mean(abs(new$MTD - old$MTD) < 0.05, na.rm = TRUE), 0.95)
}

test_that("panel off: the server stores exactly what main's server stored", {
  expect_as_main(run_app(app_inputs()), base$single)
  expect_as_main(run_app(app_inputs(run_uniform = TRUE)), base$uniform)
  expect_as_main(run_app(app_inputs(cr_model = "COMPARE", N_sim = 40,
                                    n_vals = "30", run_uniform = TRUE)),
                 base$compare)
})

test_that("panel on: data are drawn from, and scored against, the truth", {
  r  <- run_app(app_inputs(truth_differs = TRUE, theta_true4 = 1.2,
                           run_uniform = TRUE))
  tt <- targets_from_truth(make_truth(up4, "M1"))
  expect_identical(r$theta_true, up4)
  expect_identical(r$theta_nom, th)
  expect_identical(r$true_targets, tt)
  expect_true(r$theta_comparable)

  acc <- dplyr::filter(r$combined, exists == 1, method == "FMLE", n == 60)
  row <- function(p) dplyr::filter(r$oc, method == "FMLE", n == 60,
                                   parameter == p)
  expect_equal(row("MTD")$RMSE, sqrt(mean((acc$MTD - tt[["MTD"]])^2)))
  expect_equal(row("theta4")$RMSE, sqrt(mean((acc$theta4 - up4[4])^2)))

  u <- dplyr::filter(r$design_cmp$oc_all, design == "Uniform",
                     method == "FMLE", n == 60, parameter == "theta4")
  expect_gt(u$RMSE, 0)
  expect_equal(u$Mean - up4[4], u$Rel_Bias * up4[4])
})

test_that("panel on: the safety note is kept and no restriction warning appears", {
  r <- run_app(app_inputs(truth_differs = TRUE, theta_true4 = 1.2))
  notes <- paste(r$notes, collapse = "\n")
  expect_match(notes, "above the true MTD")
  expect_no_match(notes, "not a restricted design")
})

test_that("a different true model: theta RMSE is blank and not computed", {
  r <- run_app(app_inputs(cr_model = "COMPARE", N_sim = 40, n_vals = "60",
                          truth_differs = TRUE, true_model = "M4",
                          run_uniform = TRUE))
  expect_false(r$theta_comparable)
  expect_null(r$cmp$rmse_all)
  expect_null(r$design_cmp$rmse_all)
  theta_rows <- dplyr::filter(r$oc, grepl("^theta", parameter))
  expect_true(all(is.na(theta_rows$RMSE[theta_rows$model != "M4"])))
  expect_false(anyNA(theta_rows$RMSE[theta_rows$model == "M4"]))
  expect_false(anyNA(r$oc$RMSE[r$oc$parameter == "MTD" &
                                 r$oc$N_Ascertained > 0]))
  m4 <- targets_from_truth(make_truth(th, "M4"))
  for (mk in c("M1", "M2", "M3", "M4"))
    expect_equal(r$cmp$per[[mk]]$targets, m4)
})

test_that("an unsolvable true target stops the run", {
  r <- run_app(app_inputs(truth_differs = TRUE, theta_true4 = 0.1,
                          p_max = 0.5))
  expect_null(r$combined)
})

test_that("an invalid truth input stops the run", {
  expect_null(run_app(app_inputs(truth_differs = TRUE, p_max = 1.5))$combined)
  expect_null(run_app(app_inputs(truth_differs = TRUE,
                                 theta_true2 = NA_real_))$combined)
})

test_that("the theta RMSE view explains itself when not comparable", {
  in_tempdir(shiny::testServer(server, {
    do.call(session$setInputs,
            app_inputs(truth_differs = TRUE, p_max = 0.9, n_vals = "60"))
    suppressMessages(session$setInputs(run = 1))
    expect_error(rmse_theta_df(), "not defined")
  }))
})

test_that("robustness card: efficiency and safety, or one line of explanation", {
  in_tempdir(shiny::testServer(server, {
    do.call(session$setInputs, app_inputs())
    card <- robust_card()
    expect_null(card$message)
    dlord <- card$table[card$table$Design == "D-LORD at θ₀", ]
    expect_equal(dlord$`D-efficiency`, 1, tolerance = 1e-6)

    session$setInputs(truth_differs = TRUE, theta_true4 = 1.2)
    dlord <- robust_card()$table
    dlord <- dlord[dlord$Design == "D-LORD at θ₀", ]
    expect_equal(dlord$`Share above true MTD`, 0.358, tolerance = 0.01)

    session$setInputs(true_model = "M4")
    expect_match(robust_card()$message, "outside the working model")
    session$setInputs(true_model = "SAME", cr_model = "COMPARE")
    expect_match(robust_card()$message, "single efficacy model")
  }))
})

test_that("the response-curve plot shows the truth when the panel is on", {
  in_tempdir(shiny::testServer(server, {
    do.call(session$setInputs, app_inputs())
    off <- length(pi_theoretical_reactive()$layers)
    session$setInputs(truth_differs = TRUE, theta_true4 = 1.2)
    expect_gt(length(pi_theoretical_reactive()$layers), off)
    session$setInputs(cr_model = "COMPARE")
    expect_match(pi_theoretical_reactive()$labels$caption, "true")
  }))
})
