# =============================================================================
# app.R — Shiny wrapper for dose_sim_v2.R
# =============================================================================
# Place this file in the same directory as dose_sim_v2.R, then:
#   shiny::runApp()
#
# Required packages:
#   shiny, DT, rhandsontable, shinybusy
#   plus whatever dose_sim_v2.R already needs
#     (tidyverse, doParallel, foreach, detectseparation)
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(DT)
  library(rhandsontable)
  library(shinybusy)
  library(ggplot2)
  library(dplyr)
})

# Source the simulation engine (execution block is gated by `if (FALSE)`,
# so this only defines functions).
source("dose_sim_v2.R", local = TRUE, echo = FALSE, print.eval = TRUE, keep.source = TRUE)


# -----------------------------------------------------------------------------
# Defaults (mirror the canonical example in dose_sim_v2.R)
# -----------------------------------------------------------------------------
default_theta  <- c(0.855, 0.566, -5.768, 1.0)
default_design <- data.frame(
  dose = c(-1.20, 2.02, 4.38),
  rho  = c(0.28,  0.36,  0.36)
)
default_n_vals <- "30, 45, 60, 90"
default_model  <- "M1"

# Contingent-response efficacy models (toxicity link is always logistic).
# Labels are pulled from the engine's registry so UI and engine stay in sync.
model_choices <- setNames(
  names(CR_MODELS),
  vapply(names(CR_MODELS),
         function(k) paste0(k, ": ", CR_MODELS[[k]]$label), character(1))
)


# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- fluidPage(
  title = "Dose-Finding Simulation Study",
  add_busy_spinner(spin = "fading-circle", position = "top-right",
                   color = "#2c7fb8", height = "60px", width = "60px"),
  
  titlePanel("Phase I-II Dose-Finding Simulation (MLE & FMLE)"),
  
  sidebarLayout(
    sidebarPanel(
      width = 4,
      
      tabsetPanel(
        id = "input_tabs",
        
        # ---- Parameters tab ----
        tabPanel(
          "Parameters",
          br(),
          selectInput(
            "cr_model",
            "Conditional efficacy model G(z)",
            choices  = model_choices,
            selected = default_model
          ),
          helpText("Toxicity link is always logistic F(z) = eᶻ/(1+eᶻ). ",
                   "The efficacy link G(z) is model-specific (M1-M4)."),
          hr(),
          helpText("True parameter vector: (theta1, theta2, theta3, theta4)"),
          fluidRow(
            column(6, numericInput("theta1", "theta1 (eff intercept)",
                                   value = default_theta[1], step = 0.1)),
            column(6, numericInput("theta2", "theta2 (eff slope)",
                                   value = default_theta[2], step = 0.1))
          ),
          fluidRow(
            column(6, numericInput("theta3", "theta3 (tox intercept)",
                                   value = default_theta[3], step = 0.1)),
            column(6, numericInput("theta4", "theta4 (tox slope)",
                                   value = default_theta[4], step = 0.1))
          ),
          hr(),
          fluidRow(
            column(6, numericInput("Gamma", "Gamma (toxicity threshold)",
                                   value = 0.2, min = 0.01, max = 0.99,
                                   step = 0.05)),
            column(6, numericInput("Delta", "Delta (neutrality threshold)",
                                   value = 0.2, min = 0.01, max = 0.99,
                                   step = 0.05))
          ),
          hr(),
          helpText("Implied true target doses for current theta:"),
          verbatimTextOutput("true_targets_preview")
        ),

        # ---- Doses tab ----
        tabPanel(
          "Doses",
          br(),
          helpText("Study dose space (log-dose), X = [dmin, dmax]. Used as the ",
                   "restriction/plot bounds for the Sensitivity function tab."),
          fluidRow(
            column(6, numericInput("x_L", "dmin",
                                   value = -1.20, step = 0.1)),
            column(6, numericInput("x_U", "dmax",
                                   value = 5.77, step = 0.1))
          ),
          hr(),
          helpText(
            "Dose levels and allocation proportions (rho). ",
            "Right-click rows to add/delete. ",
            "rho must sum to 1; a warning appears below if it doesn't."
          ),
          rHandsontableOutput("design_table"),
          br(),
          uiOutput("design_status"),
          hr(),
          textInput("n_vals", "Total sample sizes (comma-separated)",
                    value = default_n_vals),
          helpText("Each value is run as a separate simulation cell.")
        ),
        
        # ---- Simulation tab ----
        tabPanel(
          "Simulation",
          br(),
          numericInput("N_sim", "Monte Carlo replicates per n",
                       value = 200, min = 10, step = 50),
          helpText("Publication default = 1000. Use 100-500 for exploration."),
          
          radioButtons("method", "Estimator(s) to run",
                       choices = c("Both" = "BOTH", "MLE only" = "MLE",
                                   "FMLE only" = "FMLE"),
                       selected = "BOTH", inline = TRUE),

          numericInput("stability_lim", "Stability limit (|target| cap)",
                       value = 30, min = 1),
          helpText("Discard replicates with any |target| above this. ",
                   "Set to a very large number (e.g. 1e6) to disable."),
          
          fluidRow(
            column(6, numericInput("seed", "Random seed",
                                   value = 42, step = 1)),
            column(6, numericInput(
              "n_cores",
              "Worker cores (0 = auto)",
              value = 0, min = 0,
              max = max(1, parallel::detectCores())
            ))
          )
        )
      ),
      
      hr(),
      actionButton("run", "Run simulation",
                   class = "btn-primary btn-lg btn-block",
                   icon = icon("play")),
      br(), br(),
      uiOutput("run_status")
    ),
    
    mainPanel(
      width = 8,
      
      # Display switch: which method(s) to show in outputs
      uiOutput("display_method_ui"),
      
      tabsetPanel(
        id = "output_tabs",

        tabPanel(
          "\u03c0 curves",
          br(),
          helpText("Theoretical response curves for the currently selected ",
                   "efficacy model (Parameters tab), from the current theta/design ",
                   "settings. Purely analytic \u2014 updates instantly, no simulation run required."),
          downloadButton("dl_pi_theoretical_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("pi_theoretical_plot", height = "550px")
        ),

        tabPanel(
          "Sensitivity function",
          br(),
          helpText("Confirms local D-optimality of the restricted design (D-LORD) ",
                   "for the currently selected efficacy model via the General ",
                   "Equivalence Theorem: solves a small internal optimization for ",
                   "the D-LORD (no simulation), then plots its sensitivity function, ",
                   "which must be ≤ 0 on [x_L, MTD] with equality exactly at the ",
                   "design's support points (▲)."),
          downloadButton("dl_sensitivity_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("sensitivity_plot", height = "550px")
        ),

        tabPanel(
          "Summary",
          br(),
          h4("Operating characteristics"),
          downloadButton("dl_oc_csv", "Download OC table (CSV)",
                         class = "btn-sm"),
          br(), br(),
          DTOutput("oc_table")
        ),

        tabPanel(
          "Theta plots",
          br(),
          downloadButton("dl_theta_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          uiOutput("theta_plots_ui")
        ),

        tabPanel(
          "Target plots",
          br(),
          downloadButton("dl_target_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          uiOutput("target_plots_ui")
        ),

        tabPanel(
          "\u03c0 curves - empirical",
          br(),
          fluidRow(
            column(6,
                   sliderInput("band_range",
                               "Pointwise band quantiles",
                               min = 0, max = 1, value = c(0.05, 0.95),
                               step = 0.025)),
            column(6,
                   downloadButton("dl_pi_plot", "Download as PNG",
                                  class = "btn-sm",
                                  style = "margin-top: 25px;"))
          ),
          br(),
          uiOutput("pi_plots_ui")
        ),

        tabPanel(
          "Log",
          br(),
          helpText("Console messages from the most recent run."),
          verbatimTextOutput("run_log", placeholder = TRUE)
        )
      )
    )
  )
)


# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # ---- Reactive: editable design table ----
  design_rv <- reactiveVal(default_design)
  
  output$design_table <- renderRHandsontable({
    rhandsontable(design_rv(), rowHeaders = NULL) |>
      hot_col("dose", format = "0.000") |>
      hot_col("rho",  format = "0.000") |>
      hot_context_menu(allowRowEdit = TRUE, allowColEdit = FALSE)
  })
  
  observeEvent(input$design_table, {
    df <- hot_to_r(input$design_table)
    design_rv(df)
  })
  
  # ---- Reactive: parsed inputs (validated) ----
  parsed_inputs <- reactive({
    df    <- design_rv()
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    n_vec <- suppressWarnings(
      as.integer(trimws(strsplit(input$n_vals, ",", fixed = TRUE)[[1]]))
    )
    list(
      theta_true = theta,
      x_k        = df$dose,
      rho_k      = df$rho,
      n_sizes    = n_vec[!is.na(n_vec) & n_vec > 0]
    )
  })
  
  # ---- Design status indicator ----
  output$design_status <- renderUI({
    df  <- design_rv()
    s   <- sum(df$rho, na.rm = TRUE)
    msg <- sprintf("Sum of rho = %.4f", s)
    if (abs(s - 1) > 1e-6) {
      div(style = "color: #c0392b;", strong("\u26A0 ", msg,
                                            " (should equal 1.0)"))
    } else {
      div(style = "color: #27ae60;", strong("\u2713 ", msg))
    }
  })
  
  # ---- True-target preview ----
  output$true_targets_preview <- renderPrint({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    if (any(is.na(theta))) {
      cat("(set all four theta values)")
      return()
    }
    tt <- tryCatch(
      get_target_doses(theta, Gamma = input$Gamma %||% 0.2,
                       Delta = input$Delta %||% 0.2,
                       model = input$cr_model %||% "M1"),
      error = function(e) NULL
    )
    if (is.null(tt)) cat("(could not compute)") else print(round(tt, 3))
  })

  # ---- Theoretical pi curve for the currently selected efficacy model ----
  # (M1-M4; analytic, no simulation needed). Reactive to Parameters/Doses
  # tab inputs only — recomputes instantly.
  pi_theoretical_reactive <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    req(!anyNA(theta))
    df <- design_rv()
    plot_pi_theoretical(
      theta_true = theta,
      Gamma      = input$Gamma %||% 0.2,
      Delta      = input$Delta %||% 0.2,
      x_k        = df$dose,
      rho_k      = df$rho,
      x_L        = input$x_L,
      x_U        = input$x_U,
      models     = input$cr_model %||% "M1"
    )
  })

  output$pi_theoretical_plot <- renderPlot({
    pi_theoretical_reactive()
  })

  output$dl_pi_theoretical_plot <- downloadHandler(
    filename = function() paste0("pi_curves_theoretical_", Sys.Date(), ".png"),
    content  = function(file) {
      ggsave(file, pi_theoretical_reactive(), width = 9, height = 6, dpi = 150)
    }
  )

  # ---- GET sensitivity function for the restricted D-optimal design -----
  # (D-LORD) at the currently selected efficacy model. Solves a small
  # internal optimization each time inputs change — not a simulation, but
  # not free either, so this reruns on Parameters/Doses tab changes only.
  sensitivity_reactive <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    req(!anyNA(theta))
    x_L <- input$x_L; x_U <- input$x_U
    validate(
      need(!is.na(x_L) && !is.na(x_U), "Set dmin and dmax on the Doses tab."),
      need(x_U > x_L, "dmax must be greater than dmin on the Doses tab.")
    )
    Gamma <- input$Gamma %||% 0.2
    mtd   <- (log(Gamma / (1 - Gamma)) - theta[3]) / theta[4]
    validate(
      need(is.finite(mtd) && mtd > x_L && mtd < x_U,
           sprintf("MTD (%.2f) must lie strictly within (x_L, x_U) = (%.2f, %.2f).",
                   mtd, x_L, x_U))
    )
    plot_sensitivity(
      theta_true = theta,
      x_L        = x_L,
      x_U        = x_U,
      Gamma      = Gamma,
      Delta      = input$Delta %||% 0.2,
      model      = input$cr_model %||% "M1"
    )
  })

  output$sensitivity_plot <- renderPlot({
    sensitivity_reactive()
  })

  output$dl_sensitivity_plot <- downloadHandler(
    filename = function() paste0("sensitivity_function_", Sys.Date(), ".png"),
    content  = function(file) {
      ggsave(file, sensitivity_reactive(), width = 9, height = 6, dpi = 150)
    }
  )

  # ---- Results storage ----
  results_rv <- reactiveValues(
    combined     = NULL,
    oc           = NULL,
    theta_true   = NULL,
    true_targets = NULL,
    model        = default_model,
    log          = ""
  )
  
  # ---- Main run handler ----
  observeEvent(input$run, {
    inp <- parsed_inputs()
    
    # Validation
    if (length(inp$x_k) < 2) {
      showNotification("Need at least 2 dose levels.", type = "error"); return()
    }
    if (length(inp$x_k) != length(inp$rho_k)) {
      showNotification("dose and rho must have same length.",
                       type = "error"); return()
    }
    if (abs(sum(inp$rho_k) - 1) > 1e-6) {
      showNotification("rho must sum to 1.", type = "error"); return()
    }
    if (length(inp$n_sizes) < 1) {
      showNotification("Provide at least one valid sample size.",
                       type = "error"); return()
    }
    
    methods_to_run <- switch(input$method,
                             BOTH = c("MLE", "FMLE"),
                             MLE  = "MLE",
                             FMLE = "FMLE")
    n_cores_val <- if (input$n_cores == 0) NULL else input$n_cores

    log_buffer <- character(0)

    withProgress(message = "Running simulation", value = 0, {
      withCallingHandlers(
        {
          # Pre-generate all Monte Carlo datasets ONCE, under the user's seed,
          # before any parallel work starts. MLE and FMLE below then estimate
          # from the SAME simulated data at every replicate/n (paired
          # comparison), and the result is reproducible regardless of the
          # number of parallel workers — see pregenerate_datasets() docs.
          incProgress(0, detail = "Generating Monte Carlo datasets")
          sim_data <- pregenerate_datasets(
            N_sim      = input$N_sim,
            n_sizes    = inp$n_sizes,
            x_k        = inp$x_k,
            rho_k      = inp$rho_k,
            theta_true = inp$theta_true,
            model      = input$cr_model,
            seed       = input$seed
          )

          combined <- bind_rows(lapply(seq_along(methods_to_run), function(i) {
            m <- methods_to_run[i]
            incProgress(0, detail = paste("Method:", m))
            res <- run_simulation(
              method        = m,
              sim_data      = sim_data,
              x_k           = inp$x_k,
              theta_true    = inp$theta_true,
              Gamma         = input$Gamma,
              Delta         = input$Delta,
              stability_lim = input$stability_lim,
              n_cores       = n_cores_val,
              model         = input$cr_model
            )
            incProgress(1 / length(methods_to_run))
            res
          }))

          oc <- compute_oc(combined, inp$theta_true,
                           Gamma = input$Gamma, Delta = input$Delta,
                           model = input$cr_model)

          results_rv$combined     <- combined
          results_rv$oc           <- oc
          results_rv$theta_true   <- inp$theta_true
          results_rv$model        <- input$cr_model
          results_rv$true_targets <- get_target_doses(
            inp$theta_true, Gamma = input$Gamma, Delta = input$Delta,
            model = input$cr_model
          )
        },
        message = function(m) {
          log_buffer <<- c(log_buffer, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    
    results_rv$log <- paste(log_buffer, collapse = "")
    showNotification("Simulation complete.", type = "message")
  })
  
  # ---- Display-method selector (only meaningful when BOTH were run) ----
  output$display_method_ui <- renderUI({
    req(results_rv$combined)
    methods_present <- unique(results_rv$combined$method)
    if (length(methods_present) < 2) return(NULL)
    
    radioButtons(
      "display_method",
      "Show outputs for:",
      choices  = c("Both" = "BOTH", "MLE only" = "MLE", "FMLE only" = "FMLE"),
      selected = "BOTH",
      inline   = TRUE
    )
  })
  
  # Filtered views respecting the display switch
  filter_methods <- function(df) {
    sel <- input$display_method %||% "BOTH"
    if (sel == "BOTH" || is.null(df)) df
    else dplyr::filter(df, method == sel)
  }
  
  oc_display       <- reactive(filter_methods(results_rv$oc))
  results_display  <- reactive(filter_methods(results_rv$combined))
  
  # ---- OC table ----
  output$oc_table <- renderDT({
    req(oc_display())
    df <- oc_display() |>
      mutate(across(where(is.numeric), \(x) round(x, 4)))
    datatable(df, options = list(pageLength = 25, scrollX = TRUE),
              filter = "top", rownames = FALSE)
  })
  
  # ---- Theta plots (one per method shown) ----
  output$theta_plots_ui <- renderUI({
    req(results_display())
    methods_shown <- unique(results_display()$method)
    plot_output_list <- lapply(methods_shown, function(m) {
      plotname <- paste0("theta_plot_", m)
      plotOutput(plotname, height = "600px")
    })
    do.call(tagList, plot_output_list)
  })
  
  observe({
    req(results_display())
    for (m in unique(results_display()$method)) {
      local({
        m_local <- m
        output[[paste0("theta_plot_", m_local)]] <- renderPlot({
          res_m <- dplyr::filter(results_rv$combined, method == m_local)
          oc_m  <- dplyr::filter(results_rv$oc,       method == m_local)
          plot_theta(res_m, oc_m, results_rv$theta_true)
        })
      })
    }
  })
  
  # ---- Target plots ----
  output$target_plots_ui <- renderUI({
    req(results_display())
    methods_shown <- unique(results_display()$method)
    plot_output_list <- lapply(methods_shown, function(m) {
      plotname <- paste0("target_plot_", m)
      plotOutput(plotname, height = "600px")
    })
    do.call(tagList, plot_output_list)
  })
  
  observe({
    req(results_display())
    for (m in unique(results_display()$method)) {
      local({
        m_local <- m
        output[[paste0("target_plot_", m_local)]] <- renderPlot({
          res_m <- dplyr::filter(results_rv$combined, method == m_local)
          oc_m  <- dplyr::filter(results_rv$oc,       method == m_local)
          plot_targets(res_m, oc_m, results_rv$true_targets)
        })
      })
    }
  })
  
  # ---- Pi curves (per method, faceted by n) ----
  output$pi_plots_ui <- renderUI({
    req(results_display())
    methods_shown <- unique(results_display()$method)
    plot_output_list <- lapply(methods_shown, function(m) {
      plotname <- paste0("pi_plot_", m)
      plotOutput(plotname, height = "550px")
    })
    do.call(tagList, plot_output_list)
  })
  
  observe({
    req(results_display())
    inp <- parsed_inputs()
    for (m in unique(results_display()$method)) {
      local({
        m_local <- m
        output[[paste0("pi_plot_", m_local)]] <- renderPlot({
          res_m <- dplyr::filter(results_rv$combined, method == m_local)
          plot_pi_curves(
            res_m,
            theta_true = results_rv$theta_true,
            Gamma      = input$Gamma,
            Delta      = input$Delta,
            x_k        = inp$x_k,
            band_lo    = input$band_range[1],
            band_hi    = input$band_range[2],
            model      = results_rv$model
          )
        })
      })
    }
  })
  
  output$dl_pi_plot <- downloadHandler(
    filename = function() paste0("pi_curves_", Sys.Date(), ".png"),
    content  = function(file) {
      req(results_display())
      inp <- parsed_inputs()
      methods_shown <- unique(results_display()$method)
      plots <- lapply(methods_shown, function(m) {
        res_m <- dplyr::filter(results_rv$combined, method == m)
        plot_pi_curves(
          res_m, theta_true = results_rv$theta_true,
          Gamma = input$Gamma, Delta = input$Delta,
          x_k = inp$x_k,
          band_lo = input$band_range[1], band_hi = input$band_range[2],
          model = results_rv$model
        )
      })
      if (length(plots) == 1) {
        ggsave(file, plots[[1]], width = 11, height = 7, dpi = 150)
      } else if (requireNamespace("cowplot", quietly = TRUE)) {
        combo <- cowplot::plot_grid(plotlist = plots, ncol = 1)
        ggsave(file, combo, width = 11, height = 7 * length(plots), dpi = 150)
      } else {
        ggsave(file, plots[[1]], width = 11, height = 7, dpi = 150)
      }
    }
  )
  
  # ---- Log ----
  output$run_log <- renderText({
    if (nchar(results_rv$log) == 0) "(no log yet — run a simulation)"
    else results_rv$log
  })
  
  # ---- Run status / quick summary ----
  output$run_status <- renderUI({
    if (is.null(results_rv$combined)) {
      div(style = "color: #666;", em("No results yet."))
    } else {
      n_total <- nrow(results_rv$combined)
      n_valid <- sum(results_rv$combined$exists == 1, na.rm = TRUE)
      div(
        strong("Last run: "), n_total, " replicates, ",
        n_valid, " passed filter (",
        round(100 * n_valid / n_total, 1), "%)"
      )
    }
  })
  
  # ---- Downloads ----
  output$dl_oc_csv <- downloadHandler(
    filename = function() paste0("oc_summary_", Sys.Date(), ".csv"),
    content  = function(file) {
      req(oc_display())
      write.csv(oc_display(), file, row.names = FALSE)
    }
  )
  
  output$dl_theta_plot <- downloadHandler(
    filename = function() paste0("theta_plot_", Sys.Date(), ".png"),
    content  = function(file) {
      req(results_display())
      methods_shown <- unique(results_display()$method)
      # If both shown, stack vertically using patchwork-style or just save first
      # For simplicity: save each method separately if multiple, here save combined plot list
      plots <- lapply(methods_shown, function(m) {
        res_m <- dplyr::filter(results_rv$combined, method == m)
        oc_m  <- dplyr::filter(results_rv$oc,       method == m)
        plot_theta(res_m, oc_m, results_rv$theta_true)
      })
      if (length(plots) == 1) {
        ggsave(file, plots[[1]], width = 10, height = 7, dpi = 150)
      } else {
        # Save as multi-page would be ideal; for PNG we stack via cowplot if available
        if (requireNamespace("cowplot", quietly = TRUE)) {
          combo <- cowplot::plot_grid(plotlist = plots, ncol = 1)
          ggsave(file, combo, width = 10, height = 7 * length(plots), dpi = 150)
        } else {
          ggsave(file, plots[[1]], width = 10, height = 7, dpi = 150)
        }
      }
    }
  )
  
  output$dl_target_plot <- downloadHandler(
    filename = function() paste0("target_plot_", Sys.Date(), ".png"),
    content  = function(file) {
      req(results_display())
      methods_shown <- unique(results_display()$method)
      plots <- lapply(methods_shown, function(m) {
        res_m <- dplyr::filter(results_rv$combined, method == m)
        oc_m  <- dplyr::filter(results_rv$oc,       method == m)
        plot_targets(res_m, oc_m, results_rv$true_targets)
      })
      if (length(plots) == 1) {
        ggsave(file, plots[[1]], width = 10, height = 7, dpi = 150)
      } else {
        if (requireNamespace("cowplot", quietly = TRUE)) {
          combo <- cowplot::plot_grid(plotlist = plots, ncol = 1)
          ggsave(file, combo, width = 10, height = 7 * length(plots), dpi = 150)
        } else {
          ggsave(file, plots[[1]], width = 10, height = 7, dpi = 150)
        }
      }
    }
  )
}

# Small null-coalescing helper (Shiny ships one but keep self-contained)
`%||%` <- function(a, b) if (is.null(a)) b else a


# ──────────────────────────────────────────────────────────────
# Diagnostic options: surface reactive errors & treat warnings as errors while debugging
if (packageVersion("shiny") >= "1.7") {
  options(shiny.printReactiveErrors = TRUE)
}
options(warn = 2) 
# ──────────────────────────────────────────────────────────────


shinyApp(ui, server)