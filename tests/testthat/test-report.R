# Renders the real report through the real templates. Slow. Needs pandoc and a
# Chromium browser; skipped when no browser is found.
report_html <- function(inputs, envir = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = envir)
  dir.create(file.path(d, "Reports"))
  file.copy("../../Reports/_templates", file.path(d, "Reports"),
            recursive = TRUE)
  html <- file.path(tempdir(), "report.html")
  unlink(html)
  run_app(modifyList(inputs, list(make_report = TRUE, scenario_sel = "---")),
          dir = d)
  list(pdf  = list.files(file.path(d, "Reports"), pattern = "\\.pdf$"),
       text = if (file.exists(html))
                paste(readLines(html, warn = FALSE, encoding = "UTF-8"),
                      collapse = "\n") else "")
}
small <- function(...) app_inputs(N_sim = 30, n_vals = "60",
                                  method = "FMLE", ...)

skip_without_tools <- function() {
  skip_if(is.null(tryCatch(pagedown::find_chrome(),
                           error = function(e) NULL)), "no browser")
}

test_that("panel off: the report has no truth wording", {
  skip_without_tools()
  r <- report_html(small())
  expect_length(r$pdf, 1)
  expect_match(r$text, "True θ")
  expect_no_match(r$text, "True mechanism")
  expect_no_match(r$text, "Nominal θ")
  expect_match(r$text, "implied\\s+by\\s+the\\s+true\\s+θ\\s+under\\s+this\\s+model")
})

test_that("panel on: the report names the nominal theta and the mechanism", {
  skip_without_tools()
  r <- report_html(small(truth_differs = TRUE, theta_true4 = 1.2,
                         p_max = 0.9, run_uniform = TRUE))
  expect_length(r$pdf, 1)
  expect_match(r$text, "Nominal θ")
  expect_match(r$text, "True mechanism")
  expect_match(r$text, "0.566, -5.768, 1.2")
  expect_match(r$text, "plateau")
  expect_match(r$text, "above the true MTD")
  expect_match(r$text, "not reported: the data come from a different model")
  # The labelled lines in Figure 1 are the nominal targets, not the true ones.
  expect_match(r$text, "Target\\s+doses\\s+under\\s+the\\s+true\\s+mechanism")
  expect_no_match(r$text, "implied\\s+by\\s+the\\s+true\\s+θ")
  expect_match(r$text, "nominal\\s+target\\s+doses")
})

test_that("the comparison report renders with a different true model", {
  skip_without_tools()
  r <- report_html(small(cr_model = "COMPARE", truth_differs = TRUE,
                         true_model = "M4"))
  expect_length(r$pdf, 1)
  expect_match(r$text, "True mechanism")
  expect_match(r$text, "efficacy link M4")
  expect_match(r$text, "Target\\s+doses\\s+under\\s+the\\s+true\\s+mechanism")
  expect_no_match(r$text, "depend\\s+on\\s+the\\s+efficacy\\s+link;")
})
