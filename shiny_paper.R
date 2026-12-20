# =============================================================================
# shiny_paper.R — the "Paper (Sections 5-7)" page
# =============================================================================
# Shows Figures 3-8 and Tables 2-4 from the results of paper_sim.R, offers them
# for download, and can start a run in the background. All numbers and drawing
# come from paper_figs.R; this file is only the page.
# =============================================================================

paper_units_app <- c(paste0("s5_", c("M1", "M2", "M3", "M4")),
                     paste0("s61_", c("M1", "M2", "M3", "M4")), "s62")

# One row per unit: done or missing, and what the manifest says
paper_status <- function(dir) {
  keys <- c("N_sim", "seed", "code_id", "host", "finished")
  rows <- lapply(paper_units_app, function(u) {
    f <- file.path(dir, u, "manifest.dcf")
    info <- if (file.exists(f)) read.dcf(f)[1, ] else NULL
    data.frame(unit = u, state = if (is.null(info)) "missing" else "done",
               t(setNames(if (is.null(info)) rep("", length(keys))
                          else unname(info[keys]), keys)))
  })
  do.call(rbind, rows)
}

# Arguments for Rscript, run from the app's folder
paper_run_args <- function(dir, nsim, cores) {
  if (!isTRUE(nzchar(dir))) stop("Give a results folder.")
  if (!isTRUE(nsim >= 1)) stop("The number of trials must be at least 1.")
  c("paper_sim.R", "--out", shQuote(dir), "--nsim",
    as.character(as.integer(nsim)),
    if (isTRUE(is.finite(cores)))          # otherwise the script chooses
      c("--cores", as.character(max(1L, as.integer(cores)))))
}

PAPER_FIGS <- list(
  fig3 = list(n = 3, file = "fig03-probs-mle-fmle", w = 16, h = 7,
              title = "Probability of an acceptable estimate, MLE and FMLE"),
  fig4 = list(n = 4, file = "fig04-rmse-theta", w = 16, h = 9,
              title = "RMSE of the parameter estimates"),
  fig5 = list(n = 5, file = "fig05-rmse-doses", w = 16, h = 11,
              title = "RMSE of the estimated MED, OBD and MTD"),
  fig6 = list(n = 6, file = "fig06-robust-param-efficiency", w = 16, h = 11,
              title = "D-efficiency under misspecified nominal parameters"),
  fig7 = list(n = 7, file = "fig07-robust-param-rmse-doses", w = 16, h = 11,
              title = "RMSE of target doses under misspecified parameters"),
  fig8 = list(n = 8, file = "fig08-robust-form-obd", w = 10, h = 7,
              title = "Relative efficiency for the OBD, misspecified links"))

PAPER_TABLES <- list(
  table2  = "Table 2. True parameter sets, D-efficiency and safety",
  table3a = "Table 3A. Models and their target doses",
  table3b = "Table 3B. Designs evaluated under the truth",
  table4  = "Table 4. Simulated trials, misspecified links")

paperUI <- function(id) {
  ns <- shiny::NS(id)
  fig_tab <- function(key) {
    f <- PAPER_FIGS[[key]]
    shiny::tabPanel(
      paste("Figure", f$n), shiny::br(), shiny::helpText(f$title),
      shiny::downloadButton(ns(paste0(key, "_png")), "PNG", class = "btn-sm"),
      shiny::downloadButton(ns(paste0(key, "_pdf")), "PDF", class = "btn-sm"),
      shiny::br(), shiny::br(),
      shiny::imageOutput(ns(key), height = "auto"))
  }
  table_tab <- function(label, keys)
    shiny::tabPanel(label, shiny::br(), lapply(keys, function(k) shiny::tagList(
      shiny::h4(PAPER_TABLES[[k]]),
      shiny::downloadButton(ns(paste0(k, "_csv")), "CSV", class = "btn-sm"),
      shiny::downloadButton(ns(paste0(k, "_tex")), "LaTeX", class = "btn-sm"),
      shiny::div(style = "overflow-x:auto;", shiny::tableOutput(ns(k))),
      shiny::br())))

  shiny::fluidRow(
    shiny::column(
      3,
      shiny::br(),
      shiny::textInput(ns("dir"), "Results folder", value = "results/paper"),
      shiny::actionButton(ns("load"), "Load results", class = "btn-primary"),
      shiny::br(), shiny::br(),
      shiny::div(style = "word-break: break-all;", shiny::textOutput(ns("message"))),
      shiny::br(),
      shiny::helpText("Figure and table numbers follow the draft of Sections",
                      "5-7. The Simulator tab keeps the numbering of the",
                      "submitted paper."),
      shiny::hr(),
      shiny::strong("Run the simulations"),
      shiny::helpText("Runs in the background into the folder above.",
                      "Finished parts are kept. 5000 trials per scenario",
                      "takes hours on one machine."),
      shiny::numericInput(ns("nsim"), "Trials per scenario", 5000, min = 1),
      shiny::numericInput(ns("cores"), "CPU cores",
                          max(1L, parallel::detectCores() - 2L, na.rm = TRUE),
                          min = 1),
      shiny::actionButton(ns("run"), "Start run", class = "btn-sm"),
      shiny::actionButton(ns("refresh"), "Refresh progress", class = "btn-sm"),
      shiny::verbatimTextOutput(ns("log"), placeholder = TRUE)),
    shiny::column(
      9,
      do.call(shiny::tabsetPanel, c(
        list(id = ns("tabs")),
        list(shiny::tabPanel("Status", shiny::br(),
                             shiny::tableOutput(ns("status")),
                             shiny::downloadButton(ns("sec5_csv"),
                                                   "Section 5 numbers (CSV)",
                                                   class = "btn-sm"),
                             shiny::downloadButton(ns("sec61_csv"),
                                                   "Section 6.1 numbers (CSV)",
                                                   class = "btn-sm"),
                             shiny::downloadButton(ns("sec62_csv"),
                                                   "Section 6.2 numbers (CSV)",
                                                   class = "btn-sm"))),
        lapply(names(PAPER_FIGS), fig_tab),
        list(table_tab("Table 2", "table2"),
             table_tab("Table 3", c("table3a", "table3b")),
             table_tab("Table 4", "table4"))))))
}

paperServer <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {

    # ignoreNULL = FALSE: the folder in the box is also loaded when the page is
    # first opened, without a button press. The outputs that need it are not
    # evaluated while the page is hidden, so the Simulator does not pay for it.
    loaded <- shiny::eventReactive(input$load, {
      shiny::withProgress(message = "Loading results (about 20 s)", {
        tryCatch({
          d <- load_paper(input$dir)
          list(d = d, s5 = sec5_summary(d), s61 = sec61_simulation(d),
               s62 = sec62_simulation(d))
        }, error = function(e) e)
      })
    }, ignoreNULL = FALSE)
    ready <- function() {
      r <- loaded()
      shiny::validate(shiny::need(!inherits(r, "error"),
                                  "No results loaded."))
      r
    }

    output$message <- shiny::renderText({
      r <- loaded()
      if (inherits(r, "error")) return(conditionMessage(r))
      stale <- if (!identical(input$dir, r$d$dir))
        " The folder box has changed since: press Load results to show it."
      n <- unique(vapply(r$d$info, function(i) i$N_sim, character(1)))
      paste0("Loaded ", r$d$dir, " (", paste(n, collapse = " / "),
             " trials per scenario).", stale)
    })

    status_tick <- shiny::reactive({
      input$refresh
      input$load
      paper_status(shiny::isolate(input$dir))
    })
    output$status <- shiny::renderTable(status_tick())

    plots <- function(key, r) switch(key,
      fig3 = fig3(r$d, r$s5), fig4 = fig4(r$d, r$s5), fig5 = fig5(r$d, r$s5),
      fig6 = fig6(r$d), fig7 = fig7(r$d, r$s61), fig8 = fig8(r$d, r$s62))

    draw <- function(file, key, ext) {
      f <- PAPER_FIGS[[key]]
      suppressWarnings(ggplot2::ggsave(
        file, plots(key, ready()), width = f$w, height = f$h, dpi = 300,
        device = if (ext == "pdf") grDevices::cairo_pdf else "png"))
    }

    lapply(names(PAPER_FIGS), function(key) {
      f <- PAPER_FIGS[[key]]
      # drawn at the printed size and scaled to the page, so that the screen
      # shows exactly what the download holds
      output[[key]] <- shiny::renderImage({
        ready()
        file <- tempfile(fileext = ".png")
        draw(file, key, "png")
        list(src = file, width = "100%", alt = f$title)
      }, deleteFile = TRUE)
      for (ext in c("png", "pdf")) local({
        e <- ext
        output[[paste0(key, "_", e)]] <- shiny::downloadHandler(
          filename = paste0(f$file, ".", e),
          content = function(file) draw(file, key, e))
      })
    })

    tables <- function(key) {
      r <- ready()
      switch(key,
        table2  = list(data = table2(r$d),  tex = tex_table2),
        table3a = list(data = table3(r$d)$models,  tex = tex_table3a),
        table3b = list(data = table3(r$d)$designs, tex = tex_table3b),
        table4  = list(data = table4(r$d),  tex = tex_table4))
    }

    lapply(names(PAPER_TABLES), function(key) {
      output[[key]] <- shiny::renderTable(tables(key)$data, digits = 3)
      output[[paste0(key, "_csv")]] <- shiny::downloadHandler(
        filename = paste0(key, ".csv"),
        content = function(file)
          utils::write.csv(tables(key)$data, file, row.names = FALSE))
      output[[paste0(key, "_tex")]] <- shiny::downloadHandler(
        filename = paste0(key, ".tex"),
        content = function(file) {
          t <- tables(key)
          writeLines(t$tex(t$data), file)
        })
    })

    numbers <- function(name, make) output[[name]] <- shiny::downloadHandler(
      filename = paste0(sub("_csv$", "", name), "_summary.csv"),
      content = function(file)
        utils::write.csv(make(ready()), file, row.names = FALSE))
    numbers("sec5_csv",  function(r) r$s5)
    numbers("sec61_csv", function(r) r$s61)
    numbers("sec62_csv", function(r) r$s62)

    # ---- running -------------------------------------------------------------
    log_file <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$run, {
      args <- tryCatch(paper_run_args(input$dir, input$nsim, input$cores),
                       error = function(e) e)
      if (inherits(args, "error"))
        return(shiny::showNotification(conditionMessage(args), type = "error"))
      dir.create(input$dir, showWarnings = FALSE, recursive = TRUE)
      f <- file.path(input$dir, "run.log")
      system2(file.path(R.home("bin"), "Rscript"), args, stdout = f,
              stderr = f, wait = FALSE)
      log_file(f)
      shiny::showNotification("Run started. Press Refresh progress to follow it.")
    })
    output$log <- shiny::renderText({
      input$refresh
      f <- log_file()
      if (is.null(f)) f <- file.path(shiny::isolate(input$dir), "run.log")
      if (!file.exists(f)) return("")
      x <- readLines(f, warn = FALSE)
      paste(utils::tail(grep("^(==|attempt|parameter|functional|Error)", x,
                             value = TRUE), 8), collapse = "\n")
    })
  })
}
