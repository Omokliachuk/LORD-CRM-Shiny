# Drives the real Shiny server in-process (shiny::testServer), so the Run button,
# its validation and everything it stores are covered without a browser.
suppressWarnings(suppressPackageStartupMessages({
  library(shiny)
  library(DT)
  library(rhandsontable)
  library(shinybusy)
}))

EXTRA_OUTPUTS <- FALSE
# the server calls the paper page's module, so load it as app.R does
source("../../paper_figs.R", local = TRUE)
source("../../shiny_paper.R", local = TRUE)
source("../../shiny_const.R", local = TRUE)
source("../../shiny_server.R", local = TRUE)

# Every input the run handler reads. Small N_sim and one core keep it quick.
app_inputs <- function(...) {
  modifyList(list(
    cr_model = "M1", theta1 = 0.855, theta2 = 0.566, theta3 = -5.768,
    theta4 = 1.0, Gamma = 0.2, Delta = 0.2, x_L = -1.20, x_U = 5.77,
    n_vals = "30, 60", N_sim = 60, method = c("MLE", "FMLE"),
    run_uniform = FALSE, uniform_k = 5, stability_lim = 30, seed = 42,
    n_cores = 1, make_report = FALSE, open_report = FALSE,
    truth_differs = FALSE, theta_true1 = 0.855, theta_true2 = 0.566,
    theta_true3 = -5.768, theta_true4 = 1.0, true_model = "SAME",
    kappa = 0, upsilon = 0, p_max = 1, tox_link = "logit"), list(...))
}

# Press "Run simulation" and return what the server stored.
run_app <- function(inputs, srv = server, dir = tempdir()) {
  # The server creates ./Scenarios wherever it runs; keep that out of the repo.
  old <- setwd(dir); on.exit(setwd(old))
  out <- NULL
  shiny::testServer(srv, {
    do.call(session$setInputs, inputs)
    suppressMessages(session$setInputs(run = 1))
    out <<- shiny::isolate(shiny::reactiveValuesToList(results_rv))
  })
  out
}
