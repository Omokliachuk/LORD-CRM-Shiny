# =============================================================================
# shiny_ui.R - the UI object
# =============================================================================
# Sourced by app.R. Split out of it purely to keep each file a manageable size;
# there is no logic change and no change in load order.
#
# app.R sources this with local = TRUE because Shiny evaluates app.R in a
# PRIVATE environment, not .GlobalEnv - plain source() would define these
# objects globally, which appears to work interactively and then diverges under
# runApp(). It also passes echo = FALSE so the contents are not replayed into
# the console line by line (echo is per-source() and is not inherited).
#
# Load order: AFTER shiny_const.R. `ui` is a plain object built at load
# =============================================================================

# time, so every constant it references must already exist.

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- fluidPage(
  title = "Dose-Finding Simulation Study",
  add_busy_spinner(spin = "fading-circle", position = "top-right",
                   color = "#2c7fb8", height = "60px", width = "60px"),

  # Global Ctrl+Z / Ctrl+Y (Ctrl+Shift+Z) keyboard hooks for the whole-app
  # undo history. Registered in the CAPTURE phase on `document` so it fires
  # before any widget-local handler (notably Handsontable's own cell-level
  # undo and the browser's text-field undo) and then stops propagation — the
  # app-level history already covers the design table and every text box, so
  # one consistent stack beats several competing ones.
  tags$head(tags$script(HTML("
    (function () {
      var n = 0;
      document.addEventListener('keydown', function (e) {
        if (!(e.ctrlKey || e.metaKey) || e.altKey) return;
        var k = (e.key || '').toLowerCase();
        var undo = (k === 'z' && !e.shiftKey);
        var redo = (k === 'y') || (k === 'z' && e.shiftKey);
        if (!undo && !redo) return;
        e.preventDefault();
        e.stopPropagation();
        if (!window.Shiny || !Shiny.setInputValue) return;
        n += 1;
        Shiny.setInputValue(undo ? 'hist_undo_key' : 'hist_redo_key',
                            n, {priority: 'event'});
      }, true);
    })();
  "))),


  # Scenario bar sits in the top-right corner, opposite the title. The CSS
  # strips Bootstrap's form-group bottom margin so the two icon buttons line up
  # with the select instead of floating above it.
  # The bar itself is right-aligned, but text-align cascades — without this the
  # select's own text would be right-aligned too and run underneath the caret.
  tags$head(tags$style(HTML("
    #scenario_bar .form-group { margin-bottom: 0; }
    #scenario_bar .selectize-control { margin-bottom: 0; text-align: left; }
    #scenario_bar .selectize-input { padding-right: 26px; }
    #scenario_bar .selectize-dropdown { text-align: left; }
  "))),

  fluidRow(
    column(7, titlePanel("Phase I-II Dose-Finding Simulation (MLE & FMLE)")),
    column(
      5,
      div(
        id = "scenario_bar",
        style = paste("text-align:right; padding-top:26px;",
                      "white-space:nowrap;"),
        span(style = "font-weight:600; margin-right:6px; vertical-align:middle;",
             "Scenario"),
        div(style = "display:inline-block; vertical-align:middle; width:200px;",
            # The "no selection" entry carries the literal "---" as its VALUE,
            # not "": selectize.js treats an empty-valued choice as a
            # placeholder and hides it, which left the box looking blank.
            selectInput("scenario_sel", label = NULL,
                        choices = c("---" = "---"), width = "100%")),
        div(style = "display:inline-block; vertical-align:middle; margin-left:6px;",
            actionButton("scenario_save", label = NULL, class = "btn-sm",
                         icon = icon("floppy-disk"),
                         title = "Save the current parameters as a scenario"),
            actionButton("scenario_refresh", label = NULL, class = "btn-sm",
                         icon = icon("arrows-rotate"),
                         title = "Re-read the Scenarios folder"))
      )
    )
  ),

  sidebarLayout(
    sidebarPanel(
      width = 4,
      
      tabsetPanel(
        id = "input_tabs",
        
        # ---- CR Model tab ----
        tabPanel(
          "CR Model",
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

        # ---- CR Model doses tab ----
        tabPanel(
          "CR Model doses",
          br(),
          helpText("Study dose space (log-dose), X = [dmin, dmax]. Used as the ",
                   "restriction/plot bounds for the Sensitivity function tab, ",
                   "and as the lower bound x_L for the D-Optimal solver."),
          fluidRow(
            column(6, numericInput("x_L", "dmin",
                                   value = -1.20, step = 0.1)),
            column(6, numericInput("x_U", "dmax",
                                   value = 5.77, step = 0.1))
          ),
          hr(),
          helpText(
            "The D-LORD design: dose levels and allocation proportions (ρ). ",
            "Enter either ", strong("Dose"), " (actual) or ", strong("Log Dose"),
            " — editing one fills in the other. The simulation uses the log ",
            "scale; the Scenario CSVs store log doses. Right-click rows to ",
            "add/delete. Drives the MLE/FMLE estimation study."
          ),
          rHandsontableOutput("design_table"),
          br(),
          fluidRow(
            column(6, actionButton("normalize_rho", "Normalize ρ (Σ→1)",
                                   class = "btn-sm btn-block")),
            column(6, actionButton("equal_rho", "Equal allocation",
                                   class = "btn-sm btn-block"))
          ),
          fluidRow(
            column(6, actionButton("dopt_design", "D-Optimal",
                                   class = "btn-sm btn-block btn-info")),
            column(6, actionButton("drop_zero_rho", "Drop ρ = 0",
                                   class = "btn-sm btn-block"))
          ),
          helpText("D-Optimal computes the D-optimal ", strong("allocation"),
                   " for the doses currently in the table, at the current theta ",
                   "and contingent response model. It rewrites ρ only — the doses are left ",
                   "exactly as entered. Enter a full candidate ladder and the ",
                   "solver will put ρ = 0 on the rungs it does not want; ",
                   strong("Drop ρ = 0"), " then deletes those rows, leaving the ",
                   "design's support. It removes any row whose ρ displays as ",
                   "0.000, blanks included, and does not renormalize."),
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
          helpText("General Monte Carlo settings for the fixed-design ",
                   "MLE/FMLE estimation study."),
          numericInput("N_sim", "Monte Carlo replicates",
                       value = 200, min = 10, step = 50),
          helpText("Section 3 of the paper uses 5000. Use 100-500 for exploration."),

          checkboxGroupInput("method", "Steps to run",
                             choices  = c("MLE" = "MLE", "FMLE" = "FMLE"),
                             selected = c("MLE", "FMLE"), inline = TRUE),
          helpText("Estimation method for the fixed-design study. Both run in ",
                   "sequence from 'Run simulation'."),

          numericInput("stability_lim", "Stability limit (|target| cap)",
                       value = 30, min = 1),
          if (isTRUE(ORIGINAL_PROB_ESTIMATE)) {
            helpText(strong("Ignored:"), " ORIGINAL_PROB_ESTIMATE is TRUE in ",
                     "dose_sim_v2.R, which fixes the cap at ",
                     sprintf("%g for MLE and none for FMLE",
                             ORIGINAL_STABILITY_LIM[["MLE"]]),
                     " to reproduce the paper's Figure 3.")
          } else {
            helpText("Discard replicates with any |target| above this. ",
                     "Set to a very large number (e.g. 1e6) to disable.")
          },
          
          fluidRow(
            column(6, numericInput("seed", "Random seed",
                                   value = 42, step = 1)),
            column(6, numericInput(
              "n_cores",
              "Worker cores (0 = auto)",
              value = 0, min = 0,
              max = N_CORES_LOGICAL
            ))
          ),
          helpText(sprintf("The machine reports %d working cores capability.",
                           N_CORES_AUTO))
        )
      ),

      hr(),
      fluidRow(
        column(6, actionButton("hist_undo_btn", "Undo",
                               class = "btn-sm btn-block",
                               icon = icon("rotate-left"))),
        column(6, actionButton("hist_redo_btn", "Redo",
                               class = "btn-sm btn-block",
                               icon = icon("rotate-right")))
      ),
      uiOutput("hist_status"),
      hr(),
      actionButton("run", "Run simulation",
                   class = "btn-primary btn-lg btn-block",
                   icon = icon("play")),
      br(), br(),
      uiOutput("run_status")
    ),
    
    mainPanel(
      width = 8,
      
      # Outputs are a single flat tabset — no grouping level above the
      # individual tabs. Each tab that used to rely on its group's shared
      # helpText for paper-section context now carries that context itself.
      uiOutput("display_method_ui"),

      tabsetPanel(
        id = "output_tabs",

        # ---- Paper Section 3.1 — analytic (no simulation run required) ----
        tabPanel(
          "π curves",
          br(),
          helpText(strong("Paper Section 3.1."), " Theoretical response curves ",
                   "for the currently selected contingent response model ",
                   "(CR Model tab), from the current theta/design settings, or ",
                   "all four M1-M4 with each model's own D-LORD under 'Model ",
                   "Comparison' (paper Figure 1). Purely analytic — updates ",
                   "instantly, no simulation run required."),
          downloadButton("dl_pi_theoretical_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("pi_theoretical_plot", height = "550px")
        ),

        tabPanel(
          "Sensitivity function",
          br(),
          helpText(strong("Paper Section 3.1."), " Confirms local D-optimality ",
                   "of the restricted design (D-LORD) for the currently ",
                   "selected contingent response model — or all four M1-M4 ",
                   "under 'Model Comparison' (paper Figure 2) — via the ",
                   "General Equivalence ",
                   "Theorem: solves a small internal optimization for the ",
                   "D-LORD (no simulation), then plots its sensitivity ",
                   "function, which must be ≤ 0 on [x_L, MTD] with equality ",
                   "exactly at the design's support points (▲)."),
          downloadButton("dl_sensitivity_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("sensitivity_plot", height = "550px")
        ),

        # ---- Paper Section 3.2 — MLE/FMLE estimation study -----------------
        tabPanel(
          "MLE vs FMLE",
          br(),
          helpText(strong("Paper Section 3.2."), " Estimation of theta and the ",
                   "target doses on the D-LORD design ('CR Model doses' tab), ",
                   "by MLE and FMLE, over the sample sizes in 'Total sample ",
                   "sizes'. The paper's Figures 3-5 sweep all four contingent ",
                   "response models M1-M4; select 'Model Comparison' on the CR ",
                   "Model tab to reproduce that grid in one run, with each model ",
                   "simulated on its own D-LORD as the paper does. Otherwise the ",
                   "curves here and in the following tabs show the selected ",
                   "model only."),
          h4("Operating characteristics"),
          downloadButton("dl_oc_csv", "Download OC table (CSV)",
                         class = "btn-sm"),
          br(), br(),
          DTOutput("oc_table")
        ),

        tabPanel(
          "Theta plots",
          br(),
          helpText(strong("Paper Section 3.2.")),
          downloadButton("dl_theta_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          uiOutput("theta_plots_ui")
        ),

        tabPanel(
          "Target plots",
          br(),
          helpText(strong("Paper Section 3.2.")),
          downloadButton("dl_target_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          uiOutput("target_plots_ui")
        ),

        tabPanel(
          "π curves - empirical",
          br(),
          helpText(strong("Paper Section 3.2.")),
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
          "RMSE - theta",
          br(),
          helpText(strong("Paper Section 3.2, Figure 4."), " RMSE1 = sqrt(tr M) ",
                   "and RMSE2 = (det M)^(1/8), where M is the empirical MSE ",
                   "matrix of theta-hat over ", .kept_word(), " replicates. ",
                   "Shows the ",
                   "selected contingent response model, or all four gridded by ",
                   "model under 'Model Comparison'."),
          downloadButton("dl_rmse_theta_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("rmse_theta_plot", height = "480px")
        ),

        tabPanel(
          "RMSE - target doses",
          br(),
          helpText(strong("Paper Section 3.2, Figure 5."), " RMSE of the ",
                   "plug-in MED / OBD / MTD estimates against total sample ",
                   "size. Shows the selected contingent response model, or all ",
                   "four gridded by model under 'Model Comparison'."),
          downloadButton("dl_rmse_targets_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("rmse_targets_plot", height = "480px")
        ),

        tabPanel(
          "Pr(estimate exists)",
          br(),
          if (isTRUE(ORIGINAL_PROB_ESTIMATE)) {
            helpText(strong("Paper Section 3.2, Figure 3."), " The acceptance ",
                     "rule is the original one and is asymmetric by method: ",
                     "MLE needs no separation, monotone slopes, and every ",
                     sprintf("|target| <= %g", ORIGINAL_STABILITY_LIM[["MLE"]]),
                     "; FMLE needs only monotone slopes. That asymmetry is ",
                     "why Pr(MLE) sits far below Pr(FMLE). Set ",
                     "ORIGINAL_PROB_ESTIMATE <- FALSE in dose_sim_v2.R for the ",
                     "app's stricter, method-symmetric rule.")
          } else {
            helpText(strong("Paper Section 3.2, Figure 3,"), " with a caveat: ",
                     "this is the proportion of replicates that converged AND ",
                     "were monotone (theta2 > 0, theta4 > 0) AND had every ",
                     "|target| within the stability limit. That is stricter ",
                     "than a monotonicity-only test, so it reads slightly ",
                     "lower than the paper's Pr(estimate exists). Set ",
                     "ORIGINAL_PROB_ESTIMATE <- TRUE in dose_sim_v2.R to ",
                     "reproduce the paper.")
          },
          downloadButton("dl_existence_plot", "Download as PNG",
                         class = "btn-sm"),
          br(), br(),
          plotOutput("existence_plot", height = "480px"),
          br(),
          DTOutput("existence_table")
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
