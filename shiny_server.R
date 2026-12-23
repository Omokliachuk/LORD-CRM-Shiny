# shiny_server.R — the server side of the view-only page
# =============================================================================
# Design pictures come from the engine directly. Results are read from the
# shipped data of the chosen links. Needs shiny_run.R, paper_figs.R and the
# engine.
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

# the inputs of the page; the rest stays at APP_DEFAULTS
APP_INPUTS <- c("tox_link", "eff", "true_tox", "true_eff")

appServer <- function(input, output, session) {

  # ---- the settings of the current choices ----------------------------------
  current <- shiny::reactive({
    v <- APP_DEFAULTS
    for (k in APP_INPUTS) v[k] <- list(input[[k]])
    s <- tryCatch(app_settings(v), error = function(e) e)
    shiny::validate(shiny::need(!inherits(s, "error"),
                                if (inherits(s, "error")) conditionMessage(s)))
    s
  })

  design <- shiny::reactive({
    s <- current()
    list(s = s, d = setNames(lapply(s$tox_link, function(t) app_designs(s, t)),
                             s$tox_link))
  })

  output$fixed <- shiny::renderTable(data.frame(
    Value = c("\u03b81, \u03b82, \u03b83, \u03b84", "\u0393, \u0394", "Log-dose range",
              "Sample sizes", "Misspecified parameters",
              "Trials per scenario"),
    Setting = c(paste(PAPER$theta0, collapse = ", "),
                paste(PAPER$Gamma, PAPER$Delta, sep = ", "),
                paste(PAPER$x_L, "to", PAPER$x_U),
                APP_DEFAULTS$n_acc,
                paste0("n = ", PAPER$n_s61, "; \u03b4 = ", APP_DEFAULTS$deltas),
                "5000")), spacing = "xs", colnames = FALSE)

  output$input_notes <- shiny::renderUI({
    notes <- app_design_notes(current())
    if (length(notes))
      shiny::div(class = "alert alert-warning", lapply(notes, shiny::p))
  })

  # ---- results ---------------------------------------------------------------
  plan <- shiny::reactive(app_plan(current()))
  keys <- lapply(setNames(names(APP_PARTS), names(APP_PARTS)), function(p)
    shiny::reactive({
      rows <- plan()[plan()$part == p, ]
      rownames(rows) <- NULL
      rows
    }))

  results <- function(part, summarise) shiny::reactive({
    d <- load_cells(keys[[part]]())
    list(d = d, sum = summarise(d))
  })
  acc <- results("s5",  sec5_summary)
  par <- results("s61", sec61_simulation)
  mod <- results("s62", sec62_simulation)

  for (p in names(APP_PARTS)) local({
    flag <- paste0("has_", p)
    output[[flag]] <- shiny::reactive(TRUE)
    shiny::outputOptions(output, flag, suspendWhenHidden = FALSE)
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
    notes(unique(unlist(lapply(if (is.null(d$cells)) list(d) else d$cells,
                               app_note_model))))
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
}
