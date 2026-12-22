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

# how the log names an input
APP_INPUT_NAMES <- c(
  theta1 = "\u03b81", theta2 = "\u03b82", theta3 = "\u03b83",
  theta4 = "\u03b84", Gamma = "\u0393", Delta = "\u0394",
  x_L = "lowest log-dose", x_U = "highest log-dose",
  tox_link = "toxicity links", eff = "efficacy links", n_acc = "sample sizes",
  n_par = "sample size, misspecified parameters",
  n_mod = "sample sizes, misspecified model", nsim = "trials per scenario",
  seed = "random seed", deltas = "\u03b4 for D-efficiency",
  delta_sim = "\u03b4 for simulated trials", true_tox = "true toxicity link",
  true_eff = "true efficacy link", cores = "CPU cores")

appServer <- function(input, output, session) {

  typed <- shiny::reactive(setNames(lapply(APP_INPUTS, function(k) input[[k]]),
                                    APP_INPUTS))
  values <- shiny::debounce(typed, 800)

  # ---- log ------------------------------------------------------------------
  entries <- shiny::reactiveVal(character(0))
  note <- function(text, type = "message", toast = TRUE) {
    entries(utils::tail(c(shiny::isolate(entries()),
                          paste(format(Sys.time(), "%H:%M:%S"), text)), 100))
    if (toast)
      shiny::showNotification(text, type = type,
                              duration = if (type == "error") 15 else 5)
  }
  output$app_log <- shiny::renderUI(lapply(rev(entries()), shiny::div))
  starting <- TRUE
  running <- FALSE
  last_state <- ""
  shiny::isolate(note("Starting up.", toast = FALSE))

  # ---- undo and redo ----------------------------------------------------------
  history <- app_history()
  set_inputs <- function(inp) {
    for (k in names(inp)) {
      v <- inp[[k]]
      if (k %in% c("tox_link", "eff"))
        shiny::updateCheckboxGroupInput(session, k, selected =
          if (length(v)) v else character(0))
      else if (k %in% c("true_tox", "true_eff"))
        shiny::updateSelectInput(session, k, selected = v)
      else if (k %in% c("n_acc", "n_mod", "deltas"))
        shiny::updateTextInput(session, k, value = v)
      else if (k %in% c(APP_INPUTS, "cores"))
        shiny::updateNumericInput(session, k, value = v)
    }
  }
  lapply(c(APP_INPUTS, "cores"), function(k) {
    # a tick or a choice is a step at once; typing, when it pauses
    value <- shiny::reactive(input[[k]])
    if (!k %in% c("tox_link", "eff", "true_tox", "true_eff"))
      value <- shiny::debounce(value, 600)
    shiny::observeEvent(value(), history$record(setNames(list(value()), k)),
                        ignoreNULL = FALSE)
  })
  go <- function(direction) {
    x <- history$step(direction)
    if (is.null(x)) return(note(paste0("Nothing to ", direction, "."),
                                "warning"))
    set_inputs(x)
    note(paste0(if (direction == "undo") "Undone: " else "Redone: ",
                paste(APP_INPUT_NAMES[names(x)], collapse = ", "), "."))
  }
  shiny::observeEvent(input$undo, go("undo"))
  shiny::observeEvent(input$redo, go("redo"))
  shiny::observeEvent(input$undo_key, go("undo"))
  shiny::observeEvent(input$redo_key, go("redo"))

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
    why <- app_range_problem(s)
    if (!is.null(why)) shiny::validate(shiny::need(FALSE, why))
    list(s = s, d = setNames(lapply(s$tox_link, function(t) app_designs(s, t)),
                             s$tox_link))
  })

  # ---- results: the folders of the current inputs ---------------------------
  current <- shiny::reactive({
    v <- values()
    tryCatch({
      s <- app_settings(v)
      nsim <- app_check_nsim(v$nsim)
      list(s = s, nsim = nsim, plan = app_plan(app_root(), s, nsim),
           job = app_job_dir(app_root(), s, nsim))
    }, error = function(e) list(problem = conditionMessage(e)))
  })

  # One key per study: the rows of the plan that can be shown. A reactiveVal
  # only wakes what depends on it when the key really changes.
  keys <- lapply(APP_PARTS, function(p) shiny::reactiveVal(NULL))
  shiny::observe({
    shiny::invalidateLater(2000)
    x <- current()
    ready <- if (is.null(x$plan)) NULL else app_ready(x$plan)
    for (p in names(APP_PARTS)) {
      rows <- ready[ready$part == p, ]
      rownames(rows) <- NULL
      keys[[p]](if (NROW(rows)) rows)
    }
  })

  results <- function(part, summarise) shiny::reactive({
    rows <- keys[[part]]()
    shiny::req(rows)
    shiny::withProgress(message = "Loading results", {
      d <- load_cells(rows)
      list(d = d, sum = summarise(d))
    })
  })
  acc <- results("s5",  sec5_summary)
  par <- results("s61", sec61_simulation)
  mod <- results("s62", sec62_simulation)

  for (p in names(APP_PARTS)) local({
    part <- p
    flag <- paste0("has_", part)
    output[[flag]] <- shiny::reactive(!is.null(keys[[part]]()))
    shiny::outputOptions(output, flag, suspendWhenHidden = FALSE)

    output[[paste0(part, "_status")]] <- shiny::renderUI({
      if (!is.null(keys[[part]]())) return(NULL)
      x <- current()
      shiny::helpText(
        if (!is.null(x$problem)) x$problem
        else if (app_running() && identical(APP_JOBS$current$dir, x$job))
          "Being computed. This fills in when its part of the run is done."
        else "No results for these values yet. Press Run.")
    })
  })

  notes <- function(x) if (length(x))
    shiny::div(class = "alert alert-warning", lapply(x, shiny::p))
  # a note of every cell, with its links named when there are several
  cell_notes <- function(d, note) {
    if (is.null(d$cells)) return(note(d))
    unique(unlist(lapply(d$cells, function(x) {
      n <- note(x)
      if (length(n)) paste0(PF_TOX_STRIP[[x$tox_link]], ". ", n)
    })))
  }
  output$s5_note  <- shiny::renderUI(notes(cell_notes(acc()$d,
                                                      app_note_accuracy)))
  output$s61_note <- shiny::renderUI(notes(cell_notes(par()$d,
                                                      app_note_parameters)))
  output$s62_note <- shiny::renderUI({
    d <- mod()$d
    x <- current()
    plan <- x$plan[x$plan$part == "s62", ]
    ready <- keys$s62()
    left <- plan[!plan$dir %in% ready$dir, ]
    notes(c(
      unique(unlist(lapply(if (is.null(d$cells)) list(d) else d$cells,
                           app_note_model))),
      if (NROW(left)) paste0(
        "Not computed yet: ",
        paste(pf_link_names(mapply(paper_pair_name, left$tox, left$eff)),
              collapse = ", "),
        " (working toxicity/efficacy). Press Run.")))
  })

  # ---- figures --------------------------------------------------------------
  # one design picture per toxicity link, each headed by it when there are more
  designs <- function(plot_one) {
    x <- design()
    lapply(x$s$tox_link, function(t) {
      p <- plot_one(x$s, x$d[[t]], t)
      if (length(x$s$tox_link) > 1) p + ggplot2::ggtitle(PF_TOX_STRIP[[t]])
      else p
    })
  }
  figure <- function(key) switch(key,
    fig1 = designs(function(s, d, t)
      plot_pi_theoretical(s$theta0, Gamma = s$Gamma, Delta = s$Delta,
                          x_L = s$x_L, x_U = s$x_U, models = names(d), tox = t,
                          designs = lapply(d, function(z)
                            if (length(z$x) >= 1) z))),
    fig2 = designs(function(s, d, t)
      plot_sensitivity_grid(s$theta0, s$x_L, s$x_U, Gamma = s$Gamma,
                            Delta = s$Delta, models = names(d), designs = d,
                            tox = t)),
    fig3 = fig3(acc()$d, acc()$sum),
    fig4 = fig4(acc()$d, acc()$sum),
    fig5 = fig5(acc()$d, acc()$sum),
    fig6 = fig6(par()$d),
    fig7 = fig7(par()$d, par()$sum),
    fig8 = fig8(mod()$d, mod()$sum))

  # The printed size in inches. Further toxicity links add rows.
  size <- function(key) {
    f <- APP_FIGURES[[key]]
    # two efficacy links sit side by side and need half the height
    if (key %in% c("fig1", "fig2")) {
      x <- design()
      part <- if (length(x$d[[1]]) == 2) 0.5 else 1
      return(c(f$w, f$h * part * length(x$s$tox_link)))
    }
    rows <- keys[[if (key == "fig8") "s62" else
                  if (key %in% c("fig6", "fig7")) "s61" else "s5"]]()
    ntox <- length(unique(rows$tox))
    if (key == "fig8") {
      if (nrow(rows) == 1) return(c(f$w, f$h))
      return(c(max(f$w, 4 * length(unique(rows$eff)) + 2), 3.5 * ntox + 3.5))
    }
    c(f$w, f$h * (1 + 0.7 * (ntox - 1)))
  }

  # several design pictures are stacked into one page
  stack <- function(p) {
    if (inherits(p, "ggplot")) return(p)
    if (length(p) == 1) return(p[[1]])
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    do.call(rbind, c(lapply(p, ggplot2::ggplotGrob), size = "first"))
  }
  draw <- function(file, key, ext) {
    p  <- figure(key)
    wh <- size(key)
    suppressWarnings(ggplot2::ggsave(
      file, stack(p), width = wh[1], height = wh[2], dpi = 200,
      limitsize = FALSE,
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

  # What was opened or saved: its inputs apart from the links, and its links
  opened <- shiny::reactiveVal(NULL)
  links_of <- function(s, nsim) {
    tox <- s$tox_link; eff <- s$eff
    s$tox_link <- "logit"; s$eff <- PAPER_MODELS
    list(rest = app_run_id(s, nsim), tox = tox, eff = eff)
  }
  shiny::observeEvent(input$saved_sel, {
    name <- input$saved_sel
    if (is.null(name) || identical(name, "---")) return()
    tryCatch({
      note(sprintf("Loading saved results \u201c%s\u201d...", name),
           toast = FALSE)
      inp <- app_open(name)
      s <- app_settings(inp)
      opened(links_of(s, inp$nsim))
      history$record(inp[intersect(names(inp), APP_INPUTS)])
      # the set the page starts on is where the history begins
      if (starting) history$clear()
      starting <<- FALSE
      set_inputs(inp)
      note(sprintf("Loaded results \u201c%s\u201d: %d trials per scenario, %s.",
                   name, as.integer(inp$nsim), app_said_links(s)))
    }, error = function(e) say(conditionMessage(e)))
  })
  # Inputs that no longer lead to the opened results: no saved set is open.
  # Unticking links of an opened set only narrows what is shown.
  # (only when the inputs change: at the moment of opening they are still the
  # ones from before)
  shiny::observeEvent(current(), {
    x <- current()
    was <- opened()
    if (is.null(was) || identical(input$saved_sel, "---")) return()
    now <- if (!is.null(x$s)) links_of(x$s, x$nsim)
    if (is.null(now) || !identical(now$rest, was$rest) ||
        !all(now$tox %in% was$tox) || !all(now$eff %in% was$eff)) {
      note("Inputs changed; the saved set is closed.", toast = FALSE)
      shiny::updateSelectInput(session, "saved_sel", selected = "---")
    }
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$saved_save, {
    x <- current()
    if (!is.null(x$problem) ||
        !all(names(APP_PARTS) %in% app_ready(x$plan)$part))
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
      app_save(input$saved_name, x$plan, x$s, x$nsim)
      shiny::removeModal()
      opened(links_of(x$s, x$nsim))
      refresh_saved(app_save_name(input$saved_name))
      note(sprintf("Saved results as \u201c%s\u201d.",
                   app_save_name(input$saved_name)))
    }, error = function(e) say(conditionMessage(e)))
  })

  # ---- running --------------------------------------------------------------
  say <- function(text) note(text, "error")
  shiny::observeEvent(input$run, {
    tryCatch({
      v <- typed()
      s <- app_settings(v)
      nsim <- app_check_nsim(v$nsim)
      why <- app_design_problem(s)
      if (!is.null(why)) stop(why, call. = FALSE)
      app_start(app_root(), s, nsim, app_check_cores(input$cores))
      running <<- TRUE
      note(sprintf("Run started: %d trials per scenario, %s.", nsim,
                   app_said_links(s)))
    }, error = function(e) say(conditionMessage(e)))
  })
  shiny::observeEvent(input$stop, {
    if (!app_running()) return()
    app_stop()
    running <<- FALSE
    note("Run stopped.", "warning")
  })

  # says once how a run ended
  shiny::observe({
    shiny::invalidateLater(2000)
    if (!running || app_running()) return()
    running <<- FALSE
    if (identical(APP_JOBS$current$proc$get_exit_status(), 0L))
      note("Simulation complete.")
    else note("The run stopped before the end.", "error")
  })

  # what there is for the inputs, said when it changes
  shiny::observeEvent(current(), {
    x <- current()
    if (is.null(x$s) || !is.null(x$problem)) return()
    # the page is about to open the set it starts on
    if (starting && "paper" %in% app_saved_list()$name) return()
    done <- app_done(x$plan)
    text <- if (all(done))
      sprintf("Results ready: %d trials per scenario, %s.", x$nsim,
              app_said_links(x$s))
    else if (any(done))
      sprintf("Some results are ready for %s. Press Run to finish.",
              app_said_links(x$s))
    else sprintf("No results yet for %s. Press Run.", app_said_links(x$s))
    if (identical(text, last_state)) return()
    last_state <<- text
    # an opened set has just said what it holds
    if (!identical(input$saved_sel, "---") && !is.null(opened())) return()
    note(text)
  })

  # said under the inputs as they are typed, whichever result tab is open
  output$input_notes <- shiny::renderUI({
    v <- values()
    box <- function(kind, text)
      shiny::div(class = paste("alert", kind), lapply(text, shiny::p))
    s <- tryCatch({
      s <- app_settings(v)
      app_check_nsim(v$nsim)
      app_check_cores(input$cores)
      why <- app_range_problem(s, unique(c(s$tox_link, s$true_tox)))
      if (!is.null(why)) stop(why, call. = FALSE)
      s
    }, error = function(e) e)
    if (inherits(s, "error"))
      return(box("alert-danger", conditionMessage(s)))
    notes <- app_design_notes(s)
    if (length(notes)) box("alert-warning", notes)
  })

  output$run_status <- shiny::renderUI({
    shiny::invalidateLater(2000)
    x <- current()
    job <- APP_JOBS$current
    log <- if (is.null(x$job)) "" else file.path(x$job, "run.log")
    mine <- !is.null(job) && !is.null(x$job) && identical(job$dir, x$job)
    lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
    done <- if (is.null(x$plan)) FALSE else app_done(x$plan)
    shiny::helpText(
      if (app_running() && mine)
        paste("Running.", app_progress(lines, job$units, job$tox))
      else if (app_running())
        "A run for other values is going. Stop it to start this one."
      else if (all(done))
        shiny::tagList("All results for these values are ready.", shiny::br(),
                       app_saved_info(x$plan))
      else if (mine && !identical(job$proc$get_exit_status(), 0L))
        paste("The run stopped before the end.",
              paste(utils::tail(grep("Error|stop", lines, value = TRUE), 2),
                    collapse = " "))
      else if (any(done))
        shiny::tagList("Some results are ready. Press Run to finish.",
                       shiny::br(), app_saved_info(x$plan))
      else NULL)
  })
}
