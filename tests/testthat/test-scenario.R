th    <- c(0.855, 0.566, -5.768, 1.0)
truth_rows <- c("truth_differs", paste0("theta_true", 1:4), "true_model",
                "kappa", "upsilon", "p_max", "tox_link")

# A throwaway app folder holding copies of the shipped scenarios.
scenario_dir <- function(envir = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = envir)
  dir.create(file.path(d, "Scenarios"))
  files <- list.files("../../Scenarios", full.names = TRUE,
                      pattern = "^Scenario (A - M1|R - ).*csv$")
  file.copy(files, file.path(d, "Scenarios"))
  d
}

test_that("panel off: a saved scenario has no truth rows, as on main", {
  withr::local_dir(scenario_dir())
  shiny::testServer(server, {
    do.call(session$setInputs, app_inputs())
    rows <- scen_encode_state(capture_state())
    expect_length(intersect(rows$parameter, truth_rows), 0)

    session$setInputs(truth_differs = TRUE, theta_true4 = 1.2)
    rows <- scen_encode_state(capture_state())
    expect_true(all(truth_rows %in% rows$parameter))
    expect_identical(rows$value[rows$parameter == "theta_true4"], "1.2")
  })
})

test_that("loading a file without a truth switches the panel off and resets", {
  withr::local_dir(scenario_dir())
  shiny::testServer(server, {
    do.call(session$setInputs,
            app_inputs(truth_differs = TRUE, theta_true4 = 1.2, p_max = 0.7,
                       true_model = "M4", theta4 = 0.9))
    scen_load("Scenario A - M1")
    s <- hist_now()
    expect_false(s$truth_differs)
    expect_identical(s$theta_true4, 1)      # the file's theta4
    expect_identical(s$true_model, "SAME")
    expect_identical(s$p_max, 1)
  })
})

test_that("the demo scenario turns the truth on with theta4 = 1.2", {
  withr::local_dir(scenario_dir())
  shiny::testServer(server, {
    do.call(session$setInputs, app_inputs())
    scen_load("Scenario R - MTD overestimated - M1")
    s <- hist_now()
    expect_true(s$truth_differs)
    expect_identical(s$theta_true4, 1.2)
    expect_identical(s$theta4, 1)
    expect_identical(s$method, "FMLE")
    expect_identical(s$N_sim, 1000)
    expect_identical(s$cr_model, "M1")
  })
})

test_that("a saved truth survives a save and load round trip", {
  withr::local_dir(scenario_dir())
  shiny::testServer(server, {
    do.call(session$setInputs,
            app_inputs(truth_differs = TRUE, theta_true3 = -5, kappa = -0.05,
                       true_model = "M4", tox_link = "probit"))
    scen_write(scen_path("mine"), scen_encode_state(capture_state()))
    session$setInputs(truth_differs = FALSE, theta_true3 = -5.768, kappa = 0,
                      true_model = "SAME", tox_link = "logit")
    scen_load("mine")
    s <- hist_now()
    expect_true(s$truth_differs)
    expect_identical(s[c("theta_true3", "kappa", "true_model", "tox_link")],
                     list(theta_true3 = -5, kappa = -0.05, true_model = "M4",
                          tox_link = "probit"))
  })
})

test_that("a change to the truth can be undone and leads back to CR Model", {
  withr::local_dir(scenario_dir())
  shiny::testServer(server, {
    do.call(session$setInputs, app_inputs())
    session$elapse(1000)
    session$setInputs(theta_true4 = 1.2)
    session$elapse(1000)
    expect_identical(hist_now()$theta_true4, 1.2)
    session$setInputs(hist_undo_btn = 1)
    expect_identical(hist_now()$theta_true4, 1)
    expect_identical(HIST_TAB_PATH("theta_true4"), c(input_tabs = "CR Model"))
    expect_identical(HIST_TAB_PATH("truth_differs"), c(input_tabs = "CR Model"))
  })
})

test_that("an untouched app does not show the demo as the current scenario", {
  # The app pre-selects the first file without loading it, and names reports
  # after the selection, so a shipped demo must not sort first.
  withr::local_dir("../..")
  shiny::testServer(server, {
    expect_match(scen_list()[1], "^Scenario A")
  })
})
