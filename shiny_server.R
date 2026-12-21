# shiny_server.R — the server side of the page
# =============================================================================
# Design pictures come from the engine directly. Results are read from the
# folder that belongs to the current inputs, one study at a time, so a step
# fills as soon as its part of a run is done and never shows other inputs'
# numbers. Needs shiny_run.R, paper_figs.R and the engine.
# =============================================================================

APP_FIGURES <- list(
  fig1 = list(file = "fig01-model-curves", w = 12, h = 10,
              alt = "Probability curves, design doses and target doses"),
  fig2 = list(file = "fig02-sensitivity", w = 12, h = 10,
              alt = "Sensitivity functions"),
  fig3 = list(file = "fig03-probs-mle-fmle", w = 16, h = 7,
              alt = "Probability of an acceptable estimate"),
  fig4 = list(file = "fig04-rmse-theta", w = 16, h = 9,
              alt = "Error of the parameter estimates"),
  fig5 = list(file = "fig05-rmse-doses", w = 16, h = 11,
              alt = "Error of the estimated target doses"),
  fig6 = list(file = "fig06-robust-param-efficiency", w = 16, h = 11,
              alt = "D-efficiency under misspecified parameters"),
  fig7 = list(file = "fig07-robust-param-rmse-doses", w = 16, h = 11,
              alt = "Target dose error under misspecified parameters"),
  fig8 = list(file = "fig08-robust-form-obd", w = 10, h = 7,
              alt = "Relative efficiency for the OBD"))

APP_TABLES <- c("table2", "table3a", "table3b", "table4")

# The inputs a run depends on
APP_INPUTS <- c("theta1", "theta2", "theta3", "theta4", "Gamma", "Delta",
                "x_L", "x_U", "tox_link", "eff", "n_acc", "n_par", "n_mod",
                "nsim", "seed", "deltas", "delta_sim", "true_tox", "true_eff")
APP_DESIGN_INPUTS <- APP_INPUTS[1:10]

appServer <- function(input, output, session) {

  typed <- shiny::reactive(setNames(lapply(APP_INPUTS, function(k) input[[k]]),
                                    APP_INPUTS))
  values <- shiny::debounce(typed, 800)

  # ---- design: from the inputs at once --------------------------------------
  # reactiveVal, so that changing the number of trials does not redraw these
  design_in <- shiny::reactiveVal(NULL)
  shiny::observe(design_in(values()[APP_DESIGN_INPUTS]))

  design <- shiny::reactive({
    shiny::req(design_in())
    s <- tryCatch(app_settings(c(design_in(),
                                 APP_DEFAULTS[c("n_acc", "n_par", "n_mod",
                                                "seed")])),
                  error = function(e) e)
    if (inherits(s, "error"))
      shiny::validate(shiny::need(FALSE, conditionMessage(s)))
    list(s = s, d = app_designs(s))
  })

  # ---- results: the folder of the current inputs ----------------------------
  current <- shiny::reactive({
    v <- values()
    tryCatch({
      s <- app_settings(v)
      nsim <- app_check_nsim(v$nsim)
      list(s = s, nsim = nsim, dir = app_run_dir(app_root(), s, nsim))
    }, error = function(e) list(problem = conditionMessage(e)))
  })

  # One key per study: its folder and the models shown, once those are complete
  # there. A reactiveVal only wakes what depends on it when the key really
  # changes.
  keys <- lapply(APP_PARTS, function(p) shiny::reactiveVal(NA_character_))
  shiny::observe({
    shiny::invalidateLater(2000)
    x <- current()
    done <- if (is.null(x$dir)) NULL else app_done(x$dir, x$s)
    for (p in names(APP_PARTS)) {
      # the misspecified-model study is one study whatever is selected
      models <- if (is.null(x$dir) || p == "s62") "" else app_models(x$s)
      keys[[p]](if (isTRUE(done[[p]]))
        paste(c(x$dir[[p]], models), collapse = "|") else NA_character_)
    }
  })

  results <- function(part, summarise) shiny::reactive({
    key <- keys[[part]]()
    shiny::req(!is.na(key))
    at <- strsplit(key, "|", fixed = TRUE)[[1]]
    shiny::withProgress(message = "Loading results", {
      d <- load_paper(at[1], parts = part,
                      models = if (length(at) > 1) at[-1] else PF_MODELS)
      list(d = d, sum = summarise(d))
    })
  })
  acc <- results("s5",  sec5_summary)
  par <- results("s61", sec61_simulation)
  mod <- results("s62", sec62_simulation)

  for (p in names(APP_PARTS)) local({
    part <- p
    flag <- paste0("has_", part)
    output[[flag]] <- shiny::reactive(!is.na(keys[[part]]()))
    shiny::outputOptions(output, flag, suspendWhenHidden = FALSE)

    output[[paste0(part, "_status")]] <- shiny::renderUI({
      if (!is.na(keys[[part]]())) return(NULL)
      x <- current()
      shiny::helpText(
        if (!is.null(x$problem)) x$problem
        else if (app_running() && identical(APP_JOBS$current$dir,
                                            app_job_dir(app_root(), x$s, x$nsim)))
          "Being computed. This fills in when its part of the run is done."
        else "No results for these values yet. Press Run.")
    })
  })

  notes <- function(x) if (!is.null(x))
    shiny::div(class = "alert alert-warning", lapply(x, shiny::p))
  output$s5_note  <- shiny::renderUI(notes(app_note_accuracy(acc()$d)))
  output$s61_note <- shiny::renderUI(notes(app_note_parameters(par()$d)))
  output$s62_note <- shiny::renderUI(notes(app_note_model(mod()$d)))

  # ---- figures --------------------------------------------------------------
  figure <- function(key) switch(key,
    fig1 = {
      x <- design()
      plot_pi_theoretical(x$s$theta0, Gamma = x$s$Gamma, Delta = x$s$Delta,
                          x_L = x$s$x_L, x_U = x$s$x_U, models = names(x$d),
                          tox = x$s$tox_link,
                          designs = lapply(x$d, function(d)
                            if (length(d$x) >= 1) d))
    },
    fig2 = {
      x <- design()
      plot_sensitivity_grid(x$s$theta0, x$s$x_L, x$s$x_U, Gamma = x$s$Gamma,
                            Delta = x$s$Delta, models = names(x$d),
                            designs = x$d, tox = x$s$tox_link)
    },
    fig3 = fig3(acc()$d, acc()$sum),
    fig4 = fig4(acc()$d, acc()$sum),
    fig5 = fig5(acc()$d, acc()$sum),
    fig6 = fig6(par()$d),
    fig7 = fig7(par()$d, par()$sum),
    fig8 = fig8(mod()$d, mod()$sum))

  draw <- function(file, key, ext) {
    f <- APP_FIGURES[[key]]
    p <- figure(key)
    suppressWarnings(ggplot2::ggsave(
      file, p, width = f$w, height = f$h, dpi = 200,
      device = if (ext == "pdf") grDevices::cairo_pdf else "png"))
  }

  lapply(names(APP_FIGURES), function(key) {
    f <- APP_FIGURES[[key]]
    # drawn at the printed size and scaled to the page, so that the screen
    # shows what the download holds
    output[[key]] <- shiny::renderImage({
      file <- tempfile(fileext = ".png")
      draw(file, key, "png")
      list(src = file, width = "100%", alt = f$alt)
    }, deleteFile = TRUE)
    for (ext in c("png", "pdf")) local({
      e <- ext
      output[[paste0(key, "_", e)]] <- shiny::downloadHandler(
        filename = paste0(f$file, ".", e),
        content = function(file) draw(file, key, e))
    })
  })

  # ---- tables ---------------------------------------------------------------
  table_of <- function(key) switch(key,
    table2  = list(data = table2(par()$d), tex = tex_table2),
    table3a = list(data = table3(mod()$d)$models, tex = tex_table3a),
    table3b = list(data = table3(mod()$d)$designs, tex = tex_table3b),
    table4  = list(data = table4(mod()$d), tex = tex_table4))

  lapply(APP_TABLES, function(key) {
    output[[key]] <- shiny::renderTable(
      table_display(key, table_of(key)$data), digits = 3, na = "\u2013",
      striped = TRUE, hover = TRUE, spacing = "s")
    output[[paste0(key, "_csv")]] <- shiny::downloadHandler(
      filename = paste0(key, ".csv"),
      content = function(file)
        utils::write.csv(table_of(key)$data, file, row.names = FALSE))
    output[[paste0(key, "_tex")]] <- shiny::downloadHandler(
      filename = paste0(key, ".tex"),
      content = function(file) {
        t <- table_of(key)
        writeLines(t$tex(t$data), file)
      })
  })

  numbers <- function(name, file, get) output[[name]] <- shiny::downloadHandler(
    filename = file,
    content = function(f) utils::write.csv(get()$sum, f, row.names = FALSE))
  numbers("s5_csv",  "accuracy.csv", acc)
  numbers("s61_csv", "misspecified-parameters.csv", par)
  numbers("s62_csv", "misspecified-model.csv", mod)

  # ---- saved results ----------------------------------------------------------
  saved_choices <- function() {
    l <- app_saved_list()
    c("---" = "---", setNames(l$name, sprintf("%s (%d trials)", l$name, l$nsim)))
  }
  refresh_saved <- function(selected = "---")
    shiny::updateSelectInput(session, "saved_sel", choices = saved_choices(),
                             selected = selected)
  # the page starts on the paper's results when they are there
  session$onFlushed(function()
    refresh_saved(if ("paper" %in% app_saved_list()$name) "paper" else "---"),
    once = TRUE)
  shiny::observeEvent(input$saved_refresh, refresh_saved(input$saved_sel))

  opened <- shiny::reactiveVal(NA_character_)
  # the folders of these inputs with every efficacy link shown
  whole_set <- function(s, nsim) {
    s$eff <- "All"; s$work_eff <- "M1"
    app_run_dir(app_root(), s, nsim)
  }
  shiny::observeEvent(input$saved_sel, {
    name <- input$saved_sel
    if (is.null(name) || identical(name, "---")) return()
    tryCatch({
      inp <- app_open(name)
      opened(whole_set(app_settings(inp), inp$nsim))
      for (k in c("theta1", "theta2", "theta3", "theta4", "Gamma", "Delta",
                  "x_L", "x_U", "n_par", "nsim", "seed", "delta_sim"))
        shiny::updateNumericInput(session, k, value = inp[[k]])
      for (k in c("n_acc", "n_mod", "deltas"))
        shiny::updateTextInput(session, k, value = inp[[k]])
      for (k in c("tox_link", "eff", "true_tox", "true_eff"))
        shiny::updateSelectInput(session, k, selected = inp[[k]])
    }, error = function(e) say(conditionMessage(e)))
  })
  # inputs that no longer lead to the opened results: no saved set is open
  # picking one efficacy link of an opened set only narrows what is shown
  shiny::observeEvent(current()$dir, {
    x <- current()
    if (!identical(input$saved_sel, "---") &&
        (is.null(x$dir) || !identical(whole_set(x$s, x$nsim), opened())))
      shiny::updateSelectInput(session, "saved_sel", selected = "---")
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$saved_save, {
    x <- current()
    if (!is.null(x$problem) || !all(app_done(x$dir, x$s)))
      return(say("There are no complete results for these inputs to save. Press Run first."))
    shiny::showModal(shiny::modalDialog(
      title = "Save these results",
      shiny::textInput("saved_name", "Name", value = ""),
      shiny::helpText("The data and the inputs are saved. Figures and tables",
                      "are built again when a saved set is opened."),
      footer = shiny::tagList(
        shiny::modalButton("Cancel"),
        shiny::actionButton("saved_confirm", "Save", class = "btn-primary"))))
  })
  shiny::observeEvent(input$saved_confirm, {
    x <- current()
    tryCatch({
      app_save(input$saved_name, x$dir, x$s, x$nsim)
      shiny::removeModal()
      opened(whole_set(x$s, x$nsim))
      refresh_saved(app_save_name(input$saved_name))
    }, error = function(e) say(conditionMessage(e)))
  })

  # ---- running --------------------------------------------------------------
  say <- function(text) shiny::showNotification(text, type = "error",
                                                duration = 15)
  shiny::observeEvent(input$run, {
    tryCatch({
      v <- typed()
      s <- app_settings(v)
      nsim <- app_check_nsim(v$nsim)
      why <- app_design_problem(s)
      if (!is.null(why)) stop(why, call. = FALSE)
      app_start(app_root(), s, nsim, input$cores)
    }, error = function(e) say(conditionMessage(e)))
  })
  shiny::observeEvent(input$stop, app_stop())

  output$run_status <- shiny::renderUI({
    shiny::invalidateLater(2000)
    x <- current()
    job <- APP_JOBS$current
    log <- if (is.null(x$dir)) "" else
      file.path(app_job_dir(app_root(), x$s, x$nsim), "run.log")
    mine <- !is.null(job) && !is.null(x$dir) &&
      identical(job$dir, app_job_dir(app_root(), x$s, x$nsim))
    lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
    done <- if (is.null(x$dir)) FALSE else app_done(x$dir, x$s)
    shiny::helpText(
      if (app_running() && mine)
        paste("Running.", app_progress(lines, job$units))
      else if (app_running())
        "A run for other values is going. Stop it to start this one."
      else if (all(done))
        shiny::tagList("All results for these values are ready.", shiny::br(),
                       app_saved_info(x$dir, x$s))
      else if (mine && !identical(job$proc$get_exit_status(), 0L))
        paste("The run stopped before the end.",
              paste(utils::tail(grep("Error|stop", lines, value = TRUE), 2),
                    collapse = " "))
      else if (any(done)) "Some results are ready. Press Run to finish."
      else NULL)
  })
}
