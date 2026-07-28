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

# Source the U-BOIN3 / D-LORD head-to-head + decision-rule engine (also gated
# by `if (FALSE)`; reuses functions defined in dose_sim_v2.R above).
source("uboin3_sim.R", local = TRUE, echo = FALSE, print.eval = TRUE, keep.source = TRUE)


# -----------------------------------------------------------------------------
# Defaults (mirror the canonical example in dose_sim_v2.R)
# -----------------------------------------------------------------------------
default_theta  <- c(0.855, 0.566, -5.768, 1.0)

# The engine works entirely on the LOG-dose scale: `dose` holds it, and it is
# what the Scenario CSVs persist. `dose_mg` is the actual dose, shown as the
# leftmost column purely as a data-entry convenience — it is kept in sync as
# exp(dose) and is never read by the simulation.
#
# Why this matters: the paper's nine study doses are log of a real dose ladder
# (0.3, 0.8, 2.5, 7.5, 20, 40, 80, 160, 320 mg), which is why the D-LORD's
# middle support point is 2.02 = ln(7.5) rather than a round number. See GET.md.
DESIGN_COLS    <- c("Dose", "Log Dose", "ρ")
default_design <- local({
  lg <- c(-1.20, 2.02, 4.38)
  # rho = 16/60, 22/60, 22/60 — the paper's Sec 4.2 D-LORD allocation
  # n = {16, 22, 22} at N = 60, stated verbatim in the paper and in the task
  # notes appended to the .tex. Written as exact thirds-of-60 rather than the
  # rounded 0.28/0.36/0.36 printed in Figure 1, because the app converts rho to
  # counts with round() and absorbs the residual in the last element: 0.28 ->
  # (17, 22, 21), which is neither the paper's split nor symmetric in rho2/rho3.
  data.frame(dose_mg = exp(lg), dose = lg, rho = c(16, 22, 22) / 60)
})
default_n_vals <- "30, 45, 60, 90"
default_model  <- "M1"

# Parallel backend sizing. "Auto" (the 0 sentinel on the Simulation tab) is
# default_worker_cores() from dose_sim_v2.R — the PHYSICAL core count — and
# both run_simulation() and .open_backend() call the same function, so the UI
# below reports exactly the cluster size that gets spawned. The logical count
# is kept only as the input's upper bound, so a user can still oversubscribe
# by hand if they want to.
N_CORES_LOGICAL <- max(1L, parallel::detectCores())
N_CORES_AUTO    <- default_worker_cores()

#' Worker count a given `n_cores` input resolves to (0 = auto), deferring to
#' default_worker_cores() so the progress bar never disagrees with what the
#' engines actually spawn.
resolve_worker_count <- function(n_cores) {
  if (is.null(n_cores) || is.na(n_cores) || n_cores == 0) default_worker_cores()
  else max(1L, as.integer(n_cores))
}

# U-BOIN3's dose ladder is a SEPARATE object from the D-LORD design above: the
# paper (Sec. 4.2) runs D-LORD on continuous doses and U-BOIN3 on a discrete
# ladder simultaneously. Same log-dose scale, no allocation column — U-BOIN3
# allocates adaptively.
default_uboin_doses <- data.frame(dose = as.numeric(1:5))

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
            "add/delete. Drives the MLE/FMLE estimation study and the D-LORD ",
            "arm of the head-to-head. The U-BOIN3 dose ladder is a separate ",
            "input — see the 'U-BOIN3 doses' tab."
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
                   "and efficacy model. It rewrites ρ only — the doses are left ",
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
        
        # ---- U-BOIN3 tab ----
        tabPanel(
          "U-BOIN3",
          br(),
          helpText("Adaptive design comparison (D-LORD vs U-BOIN3) and U-BOIN3 ",
                   "MTD/OBD decision-rule study. Runs as the 'U-BOIN3' step of the ",
                   "main 'Run simulation' button (enable it under 'Steps to run' ",
                   "on the Simulation tab). The dose-response (theta, efficacy ",
                   "model, Gamma, Delta) is inherited from the CR Model tab; the ",
                   "D-LORD design (doses + allocation) from the 'CR Model doses' ",
                   "tab; the dose ladder from the 'U-BOIN3 doses' tab; MC ",
                   "replicates / seed / cores from the Simulation tab. Only the ",
                   "U-BOIN3-specific settings below are entered here. See the two ",
                   "output tab groups."),
          fluidRow(
            column(4, numericInput("uboin_cohort", "Cohort size", value = 3, min = 1)),
            column(4, numericInput("uboin_s1", "s1 (Stage 1→2)", value = 15, min = 1)),
            column(4, numericInput("uboin_s2", "s2 (per-dose stop)", value = 24, min = 1))
          ),
          fluidRow(
            column(4, numericInput("uboin_N", "Max N", value = 60, min = 6)),
            column(4, numericInput("uboin_CT", "C_T (tox cutoff)",
                                   value = 0.95, min = 0.5, max = 1, step = 0.01)),
            column(4, numericInput("uboin_CN", "C_N (neutral cutoff)",
                                   value = 0.90, min = 0.5, max = 1, step = 0.01))
          ),
          helpText("Utility weights ψ (neutral, success, toxic):"),
          fluidRow(
            column(4, numericInput("psi_neutral", "neutral", value = 40)),
            column(4, numericInput("psi_success", "success", value = 100)),
            column(4, numericInput("psi_toxic",   "toxic",   value = 0))
          ),
          helpText("Adaptive trials are slower than the fixed-design study; ",
                   "1000 replicates (Simulation tab) = paper default.")
        ),

        # ---- U-BOIN3 doses tab ----
        tabPanel(
          "U-BOIN3 doses",
          br(),
          helpText(
            "The U-BOIN3 dose ladder: the pre-specified levels Stage 1 ",
            "escalates over and Stage 2 optimizes within. Same log-dose scale ",
            "as the CR Model doses tab, but a SEPARATE object — paper Sec. 4.2 ",
            "runs D-LORD on continuous doses and U-BOIN3 on this ladder at the ",
            "same time. Right-click rows to add/delete. No allocation column: ",
            "U-BOIN3 decides allocation adaptively."
          ),
          rHandsontableOutput("uboin_design_table"),
          br(),
          uiOutput("uboin_design_status")
        ),

        # ---- Simulation tab ----
        tabPanel(
          "Simulation",
          br(),
          helpText("General Monte Carlo settings shared by every study on this ",
                   "page (fixed-design MLE/FMLE and the U-BOIN3 comparison)."),
          numericInput("N_sim", "Monte Carlo replicates",
                       value = 200, min = 10, step = 50),
          helpText("Publication default = 1000. Use 100-500 for exploration."),

          checkboxGroupInput("method", "Steps to run",
                             choices  = c("MLE" = "MLE", "FMLE" = "FMLE",
                                          "U-BOIN3" = "U-BOIN3"),
                             selected = c("MLE", "FMLE", "U-BOIN3"), inline = TRUE),
          helpText("MLE / FMLE = fixed-design estimation study. U-BOIN3 = adaptive ",
                   "D-LORD vs U-BOIN3 comparison + decision rules (uses FMLE; it is ",
                   "the slowest step). All run in sequence from 'Run simulation'."),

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
      
      # Outputs are grouped by the paper study they belong to; each Level-1 tab
      # carries a note naming that section. Inputs are deliberately NOT nested
      # (see the sidebar) — only these outputs are.
      
      tabsetPanel(
        id = "output_tabs",

        # ==================== Section 3.1 \u2014 analytic =====================
        tabPanel(
          "CR Model properties",
          br(),
          helpText(strong("Paper Section 3.1."), " Analytic properties of the ",
                   "contingent-response model at the current theta. No ",
                   "simulation run required."),

            tabsetPanel(
              id = "out_props_tabs",

            tabPanel(
              "\u03c0 curves",
              br(),
              helpText("Theoretical response curves for the currently selected ",
                       "efficacy model (CR Model tab), from the current theta/design ",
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
            )
            )
        ),

        # ================ Section 3.2 — estimation study =================
        tabPanel(
          "CR Model simulation",
          br(),
          helpText(strong("Paper Section 3.2."), " Estimation of theta and the ",
                   "target doses on the D-LORD design ('CR Model doses' tab), ",
                   "by MLE and FMLE, over the sample sizes in 'Total sample ",
                   "sizes'. The paper's Figures 6-8 additionally sweep the four ",
                   "efficacy models M1-M4; this app runs one model per ",
                   "simulation, so the curves below show the selected model ",
                   "only."),
          # Only this group's outputs respect the method switch, so it lives
          # here rather than above the whole tabset.
          uiOutput("display_method_ui"),

            tabsetPanel(
              id = "out_sim_tabs",

            tabPanel(
              "MLE vs FMLE",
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
              "π curves - empirical",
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
              "RMSE - theta",
              br(),
              helpText("Paper Figure 7. RMSE1 = sqrt(tr M) and ",
                       "RMSE2 = (det M)^(1/8), where M is the empirical MSE matrix ",
                       "of theta-hat over usable replicates. Selected efficacy ",
                       "model only."),
              downloadButton("dl_rmse_theta_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("rmse_theta_plot", height = "480px")
            ),

            tabPanel(
              "RMSE - target doses",
              br(),
              helpText("Paper Figure 8. RMSE of the plug-in MED / OBD / MTD ",
                       "estimates against total sample size. Selected efficacy ",
                       "model only."),
              downloadButton("dl_rmse_targets_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("rmse_targets_plot", height = "480px")
            ),

            tabPanel(
              "Pr(estimate exists)",
              br(),
              helpText("Paper Figure 6, with a caveat: this is the proportion of ",
                       "replicates that converged AND were monotone (theta2 > 0, ",
                       "theta4 > 0) AND had every |target| within the stability ",
                       "limit. That is stricter than the monotonicity-only test ",
                       "used in the Section 4.2 head-to-head, so the two are not ",
                       "directly comparable."),
              downloadButton("dl_existence_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("existence_plot", height = "480px"),
              br(),
              DTOutput("existence_table")
            )
            )
        ),

        # =============== Section 4.2 — design head-to-head ===============
        tabPanel(
          "D-LORD vs U-BOIN3",
          br(),
          helpText(strong("Paper Section 4.2."), " Head-to-head of the ",
                   "non-adaptive D-LORD ('CR Model doses' tab) and the adaptive ",
                   "U-BOIN3 ('U-BOIN3 doses' tab), both estimated by FMLE at a ",
                   "common total N. The two designs sit on DIFFERENT dose sets, ",
                   "as in the paper. Runs when 'U-BOIN3' is enabled under 'Steps ",
                   "to run'."),
          uiOutput("uboin_hh_status"),

            tabsetPanel(
              id = "out_hh_tabs",

            tabPanel(
              "Operating characteristics",
              br(),
              helpText("Paper Table 1."),
              downloadButton("dl_uboin_oc_csv", "Download OC table (CSV)",
                             class = "btn-sm"),
              br(), br(),
              DTOutput("uboin_oc_table")
            ),

            tabPanel(
              "Allocation",
              br(),
              helpText("Paper Figure 10. D-LORD's allocation is deterministic by ",
                       "construction (SD = 0); U-BOIN3's varies trial to trial."),
              downloadButton("dl_uboin_alloc_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("uboin_alloc_plot", height = "480px")
            ),

            tabPanel(
              "Theta estimates",
              br(),
              helpText("Paper Figure 11. FMLE estimates of theta, converged ",
                       "replicates only."),
              downloadButton("dl_uboin_theta_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("uboin_theta_plot", height = "560px")
            ),

            tabPanel(
              "Target doses",
              br(),
              helpText("Paper Figure 12. Plug-in MED / OBD / MTD estimates, ",
                       "converged replicates only."),
              downloadButton("dl_uboin_targets_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("uboin_targets_plot", height = "480px")
            ),

            tabPanel(
              "Outcomes",
              br(),
              helpText("Paper Figure 13. Neutral / success / toxicity proportions ",
                       "actually observed across the trial."),
              downloadButton("dl_uboin_outcome_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("uboin_outcome_plot", height = "480px")
            )
            )
        ),

        # ================= Section 4.3 — decision rules ==================
        tabPanel(
          "Decision rules",
          br(),
          helpText(strong("Paper Section 4.3."), " U-BOIN3 MTD (Stage-1 data) ",
                   "and OBD (combined data) recommendations under 4 decision ",
                   "rules each. All rules see the same simulated trial, so ",
                   "differences reflect only the decision logic. Runs with the ",
                   "'U-BOIN3' step of 'Run simulation'."),
          uiOutput("uboin_dr_status"),

            tabsetPanel(
              id = "out_dr_tabs",

            tabPanel(
              "Selection panel",
              br(),
              downloadButton("dl_uboin_selection_plot", "Download as PNG",
                             class = "btn-sm"),
              br(), br(),
              plotOutput("uboin_selection_plot", height = "560px")
            ),

            tabPanel(
              "MTD selection",
              br(),
              h4("MTD selection (%) — Stage-1 data"),
              DTOutput("uboin_mtd_table"),
              br(),
              downloadButton("dl_uboin_selection_csv",
                             "Download selection tables (CSV)", class = "btn-sm")
            ),

            tabPanel(
              "OBD selection",
              br(),
              h4("OBD selection (%) — combined data"),
              DTOutput("uboin_obd_table")
            )
            )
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
  # design_rv holds the current design; table_redraw forces a table re-render
  # ONLY on external changes (the rho buttons). Crucially, the render depends on
  # table_redraw and reads design_rv() via isolate() — so a user cell edit
  # updates design_rv (feeding the live plots) WITHOUT re-rendering the widget.
  # Re-rendering on every edit would reset the cursor and re-emit input$design_table,
  # creating an endless render/emit feedback loop (the "input animation" cycle).
  design_rv    <- reactiveVal(default_design)
  table_redraw <- reactiveVal(0)

  # Rapid-fire edits (e.g. adding several new dose rows back-to-back, or typing
  # into a new row's Dose cell before the previous row's derived Log Dose has
  # round-tripped) each want a redraw to display the derived value. Redrawing
  # the widget before the browser has settled on the last one lets the two
  # overlap, which can desync row indices and drive rhandsontable into a
  # render/edit feedback loop that hangs the tab. design_sync_tick coalesces a
  # fast burst into a single redraw once the user pauses; design_rv itself (and
  # every reactive downstream of it — plots, status, history) still updates on
  # every keystroke, so nothing but the visual widget refresh is delayed.
  design_sync_tick <- reactiveVal(0)

  # Display headers differ from the internal names (see DESIGN_COLS). hot_to_r()
  # hands back a frame named by colHeaders, so the observer renames on the way
  # in — that keeps `dose`/`rho` as the names the rest of the server reads.
  output$design_table <- renderRHandsontable({
    table_redraw()                       # only external redraws re-run this
    rhandsontable(isolate(design_rv()), rowHeaders = NULL,
                  colHeaders = DESIGN_COLS) |>
      hot_col("Dose",     format = "0.000") |>
      hot_col("Log Dose", format = "0.000") |>
      hot_col("ρ",        format = "0.000") |>
      hot_context_menu(allowRowEdit = TRUE, allowColEdit = FALSE)
  })

  # log() of a non-positive dose is undefined; carry NA rather than -Inf so the
  # existing is.finite(dose) filters drop the row and design_status flags it.
  safe_log <- function(v) {
    out <- rep(NA_real_, length(v))
    ok  <- is.finite(v) & v > 0
    out[ok] <- log(v[ok])
    out
  }

  # Compare at the widget's display precision (HIST_DP, defined with the history
  # code below): values echo back rounded to the "0.000" format, so a stricter
  # test would report phantom edits on every round-trip.
  cell_same <- function(a, b) {
    ra <- round(a, HIST_DP); rb <- round(b, HIST_DP)
    (is.na(ra) & is.na(rb)) | (!is.na(ra) & !is.na(rb) & ra == rb)
  }

  # Keep Dose and Log Dose in sync: whichever the user edited regenerates the
  # other. Only a real change triggers the redraw that shows the derived value —
  # a rho edit or a plain echo leaves the widget alone, so the cursor survives.
  # The redraw re-emits the table, but that pass finds nothing changed and stops.
  #
  # Deliberately ROW-LOCAL and stateless: each row is reconciled against ITSELF
  # (does dose == log(dose_mg)?), not against a diff of `new` vs the last
  # design_rv() snapshot. The redraw that shows a derived value is debounced,
  # so the browser's own copy of an already-synced row can lag the server's by
  # up to a second — a positional new-vs-old diff misreads that lag as a fresh
  # edit and can overwrite the wrong column (observed: pasting a run of values
  # down the Dose column left every other row blank or carrying a stale rho,
  # because a later paste-generated event compared itself against a server
  # snapshot the browser hadn't caught up to yet). Checking each row against
  # itself is immune to how many stale or overlapping snapshots arrive
  # meanwhile, and handles row insert/delete/paste uniformly — no separate
  # nrow-mismatch branch needed.
  observeEvent(input$design_table, {
    new <- hot_to_r(input$design_table)
    if (is.null(new) || ncol(new) != 3) return(invisible(NULL))
    names(new) <- names(default_design)
    old <- design_rv()

    has_mg     <- is.finite(new$dose_mg)
    has_log    <- is.finite(new$dose)
    consistent <- has_mg & has_log & cell_same(new$dose, safe_log(new$dose_mg))

    fill_log <- has_mg & !has_log          # mg given, log missing
    fill_mg  <- has_log & !has_mg          # log given, mg missing

    # Both present but mismatched: only happens when an EXISTING row's mg or
    # log is overwritten directly while the other field still holds its prior
    # value. A brand-new row can't land here (fill_log/fill_mg already claim
    # it), so this is the one case that still needs `old` — narrowly, just to
    # tell which of the two fields the user actually touched.
    ambiguous <- has_mg & has_log & !consistent
    if (any(ambiguous)) {
      if (nrow(new) == nrow(old)) {
        mg_moved <- ambiguous & !cell_same(new$dose_mg, old$dose_mg)
        fill_log <- fill_log | mg_moved
        fill_mg  <- fill_mg  | (ambiguous & !mg_moved)
      } else {
        fill_log <- fill_log | ambiguous   # row count changed; trust Dose (mg)
      }
    }

    derived <- FALSE
    if (any(fill_log)) { new$dose[fill_log]   <- safe_log(new$dose_mg[fill_log]); derived <- TRUE }
    if (any(fill_mg))  { new$dose_mg[fill_mg] <- exp(new$dose[fill_mg]);          derived <- TRUE }

    design_rv(new)
    if (derived) {
      # One user edit touches two cells; collapse it to a single undo step.
      hist_atomic(TRUE)
      design_sync_tick(design_sync_tick() + 1)
    }
  })

  # Debounced redraw for the observer above (see design_sync_tick). Waits a
  # full second of no further edits before redrawing — long enough that a fast
  # typist or a burst of new-row insertions never overlaps a redraw with a
  # live edit (see the comment on design_sync_tick above for why that matters).
  design_sync_debounced <- debounce(reactive(design_sync_tick()), 1000)
  observeEvent(design_sync_debounced(), {
    table_redraw(isolate(table_redraw()) + 1)
  }, ignoreInit = TRUE)

  # Set by the two rho buttons so the UI history records their whole-column
  # rewrite as ONE undo step instead of one per cell (see the history section
  # below, where it is read and cleared).
  hist_atomic <- reactiveVal(FALSE)

  # Normalize rho to sum to 1 (blank/non-finite weights treated as 0; if all
  # zero, fall back to equal allocation). Forces a redraw to show the result.
  observeEvent(input$normalize_rho, {
    hist_atomic(TRUE)
    df <- design_rv()
    r  <- df$rho; r[!is.finite(r)] <- 0
    s  <- sum(r)
    df$rho <- if (s > 0) r / s else rep(1 / nrow(df), nrow(df))
    design_rv(df)
    table_redraw(table_redraw() + 1)
  })

  # Equal allocation: rho = 1/n for every dose.
  observeEvent(input$equal_rho, {
    hist_atomic(TRUE)
    df <- design_rv()
    n  <- nrow(df)
    if (n > 0) {
      df$rho <- rep(1 / n, n)
      design_rv(df)
      table_redraw(table_redraw() + 1)
    }
  })

  # Drop rho = 0: delete unallocated rows, leaving the design's support. The
  # companion to D-Optimal, which zeroes the candidate rungs it does not want
  # rather than removing them.
  #
  # "Zero" means what the table SHOWS as 0.000, so the tolerance is half a unit
  # in the last displayed place — the solver returns ~1e-9, never an exact 0.
  # A blank rho counts as zero too, matching normalize_rho(), which already
  # treats non-finite weights as 0.
  #
  # Deliberately does NOT renormalize: unnormalized weights are a legitimate
  # intermediate state here, and silently rescaling them would destroy a
  # half-finished entry. design_status flags the sum, and Normalize is one click.
  observeEvent(input$drop_zero_rho, {
    df   <- design_rv()
    r    <- df$rho
    drop <- !is.finite(r) | abs(r) <= 0.5 * 10^(-HIST_DP)
    if (!any(drop)) {
      showNotification("No zero-allocation doses to drop.", duration = 3)
      return(invisible(NULL))
    }
    if (sum(!drop) < 2) {
      showNotification(paste("That would leave fewer than 2 doses —",
                             "set some weights first."), type = "error")
      return(invisible(NULL))
    }
    kept <- df[!drop, , drop = FALSE]
    rownames(kept) <- NULL          # subsetting keeps the original row labels
    hist_atomic(TRUE)
    design_rv(kept)
    table_redraw(table_redraw() + 1)
    showNotification(sprintf("Dropped %d dose(s) with ρ = 0; %d remain.",
                             sum(drop), sum(!drop)), duration = 5)
  })

  # D-Optimal: optimize the ALLOCATION rho at the doses currently in the table,
  # leaving the doses untouched. This is D-LORD restricted to the entered dose
  # set — the discrete-support problem, which is what the paper's
  # D-LORD(X, MTD') is. Enter the paper's nine-dose ladder and the solver zeroes
  # the rungs it does not want; enter three doses and it just weights them.
  #
  # Deliberately NOT solve_dlord(): that optimizes the dose LOCATIONS over the
  # continuous interval and would replace 2.02 (= ln 7.5 mg, a real dose) with
  # 2.324, silently switching design space. See GET.md section 6.
  #
  # Only rho changes, but every row's rho changes at once, so it is one undo
  # step — same treatment as the two buttons above.
  observeEvent(input$dopt_design, {
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    Gamma <- input$Gamma %||% 0.2
    model <- input$cr_model %||% "M1"
    if (length(theta) != 4 || anyNA(theta)) {
      showNotification("Set all four theta values first.", type = "error")
      return(invisible(NULL))
    }
    df <- design_rv()
    ok <- is.finite(df$dose)
    x  <- df$dose[ok]
    if (length(x) < 2 || anyDuplicated(x) > 0) {
      showNotification("Need at least 2 distinct finite log-doses.",
                       type = "error")
      return(invisible(NULL))
    }

    # Softmax parametrization (last weight as reference) keeps rho > 0 and
    # summing to 1 under an unconstrained optimizer, exactly as solve_dlord does.
    negld <- function(par) {
      e <- exp(c(par, 0)); r <- e / sum(e)
      fb <- tryCatch(design_fim_blocks(x, r, theta, model),
                     error = function(e) NULL)
      if (is.null(fb)) return(1e6)
      dE <- tryCatch(as.numeric(determinant(fb$ME, logarithm = TRUE)$modulus),
                     error = function(e) NA_real_)
      dT <- tryCatch(as.numeric(determinant(fb$MT, logarithm = TRUE)$modulus),
                     error = function(e) NA_real_)
      if (!is.finite(dE) || !is.finite(dT)) return(1e6)
      -(dE + dT)
    }
    k    <- length(x)
    fits <- lapply(seq_len(12), function(s) {
      start <- if (s == 1) rep(0, k - 1) else stats::rnorm(k - 1, 0, 1.5)
      tryCatch(stats::optim(start, negld, method = "Nelder-Mead",
                            control = list(maxit = 20000, reltol = 1e-13)),
               error = function(e) NULL)
    })
    fits <- Filter(Negate(is.null), fits)
    if (length(fits) == 0) {
      showNotification("D-optimal allocation solver failed.", type = "error")
      return(invisible(NULL))
    }
    best <- fits[[which.min(vapply(fits, function(z) z$value, numeric(1)))]]
    if (best$value >= 1e6) {
      showNotification(paste("Information matrix is singular at these doses —",
                            "no D-optimal allocation exists."), type = "error")
      return(invisible(NULL))
    }
    e <- exp(c(best$par, 0)); r <- e / sum(e)

    rho <- rep(0, nrow(df))
    rho[ok] <- r
    df$rho <- rho
    hist_atomic(TRUE)
    design_rv(df)
    table_redraw(table_redraw() + 1)

    # The LORD is "restricted" to doses at or below the MTD; say so if the
    # entered set breaks that, rather than silently returning a design that is
    # optimal but not a LORD.
    mtd  <- (log(Gamma / (1 - Gamma)) - theta[3]) / theta[4]
    over <- if (is.finite(mtd)) sum(x > mtd) else 0L
    msg  <- sprintf("D-optimal allocation at the entered doses: %s",
                    paste(sprintf("%.3f", r), collapse = ", "))
    if (over > 0) {
      msg <- paste0(msg, sprintf("  |  NOTE: %d dose(s) exceed the MTD (%.2f), ",
                                 over, mtd),
                    "so this is not a restricted design.")
    }
    showNotification(msg, duration = 10)
  })

  # ---- Reactive: U-BOIN3 dose ladder ----
  # Separate from design_rv: the D-LORD design and the U-BOIN3 ladder are
  # different objects (paper Sec. 4.2 runs one on each). No rho column —
  # U-BOIN3 allocates adaptively.
  # The render/emit guard is the same one design_table needs: the renderer
  # depends on uboin_table_redraw and reads uboin_design_rv() via isolate(),
  # so a cell edit updates the truth WITHOUT re-rendering the widget. Drop the
  # isolate() and the widget re-emits its own value in an endless cycle.
  uboin_design_rv    <- reactiveVal(default_uboin_doses)
  uboin_table_redraw <- reactiveVal(0)

  output$uboin_design_table <- renderRHandsontable({
    uboin_table_redraw()                 # only external redraws re-run this
    rhandsontable(isolate(uboin_design_rv()), rowHeaders = NULL) |>
      hot_col("dose", format = "0.000") |>
      hot_context_menu(allowRowEdit = TRUE, allowColEdit = FALSE)
  })

  observeEvent(input$uboin_design_table, {
    uboin_design_rv(hot_to_r(input$uboin_design_table))
  })

  # Ladder validity: escalation needs at least two distinct, ordered levels.
  output$uboin_design_status <- renderUI({
    d <- uboin_design_rv()$dose
    d <- d[is.finite(d)]
    if (length(d) < 2) {
      div(style = "color: #c0392b;",
          strong("⚠ Need at least 2 finite dose levels."))
    } else if (anyDuplicated(d) > 0) {
      div(style = "color: #c0392b;",
          strong("⚠ Duplicate dose levels — each rung must be distinct."))
    } else {
      div(style = "color: #27ae60;",
          strong(sprintf("✓ %d levels: %s", length(d),
                         paste(sprintf("%g", sort(d)), collapse = ", "))))
    }
  })

  # ===========================================================================
  # Full-app UI history (cross-tab undo / redo)
  # ===========================================================================
  # ONE linear stack of WHOLE-APP snapshots: every tracked input on every input
  # tab plus the design table. So a change on the CR Model tab followed by a
  # change on the U-BOIN3 tab are two entries on the same stack, and Ctrl+Z
  # rewinds them in order regardless of which tab is open — no per-tab stacks.
  #
  # Granularity is ONE ENTRY PER INDIVIDUAL CHANGE — one input, or one table
  # cell. Five edits therefore cost five Ctrl+Z, even if they were made faster
  # than the recorder's sampling window: when a single sample shows k fields
  # changed, it is split into k one-field steps (see state_patches). Recording
  # is still debounced so that consecutive keystrokes inside one field coalesce.
  #
  # Restores are not re-recorded: the recorder only pushes when the incoming
  # snapshot actually DIFFERS from the last recorded one, and a restore sets
  # hist_now() to its target BEFORE touching any widget — so the input events
  # echoing back from the client compare equal and are ignored. That avoids the
  # usual "suppress flag + timer" race entirely.
  HIST_NUMERIC <- c("theta1", "theta2", "theta3", "theta4", "Gamma", "Delta",
                    "x_L", "x_U",
                    "N_sim", "stability_lim", "seed", "n_cores",
                    "uboin_cohort", "uboin_s1", "uboin_s2", "uboin_N",
                    "uboin_CT", "uboin_CN",
                    "psi_neutral", "psi_success", "psi_toxic")
  HIST_TEXT    <- "n_vals"
  HIST_SELECT  <- "cr_model"
  HIST_CHKGRP  <- "method"
  HIST_SLIDER  <- "band_range"
  HIST_INPUTS  <- c(HIST_NUMERIC, HIST_TEXT, HIST_SELECT, HIST_CHKGRP,
                    HIST_SLIDER)
  HIST_MAX     <- 100        # depth cap; oldest entries are dropped

  # Which tab each field lives on, so undo/redo can bring the user to the
  # control it just changed. `band_range` is the odd one out: it is a view
  # control on an OUTPUT tab, so it drives the output tabset instead.
  HIST_TAB <- c(
    setNames(rep("CR Model", 7),
             c("cr_model", "theta1", "theta2", "theta3", "theta4",
               "Gamma", "Delta")),
    setNames(rep("CR Model doses", 4), c("x_L", "x_U", "n_vals", ".design")),
    c(.uboin_design = "U-BOIN3 doses"),
    setNames(rep("Simulation", 5),
             c("N_sim", "method", "stability_lim", "seed", "n_cores")),
    setNames(rep("U-BOIN3", 9),
             c("uboin_cohort", "uboin_s1", "uboin_s2", "uboin_N",
               "uboin_CT", "uboin_CN",
               "psi_neutral", "psi_success", "psi_toxic")),
    c(band_range = "π curves - empirical")   # must match the tabPanel title
  )

  # Where to navigate for a field, as an ordered (tabset id -> tab title) path.
  # updateTabsetPanel only reaches ONE tabset per call, so a nested panel needs
  # one call per level, outermost first.
  #
  # Input tabs are a FLAT tabset, so every input field yields a single-element
  # path and behaves exactly as it did before the output tabs were nested.
  # `band_range` is the only tracked field living on an output tab, and its
  # panel sits one level down, so it is the only two-element path.
  HIST_TAB_PATH <- function(field) {
    tab <- unname(HIST_TAB[field])   # [ not [[ : unmapped -> NA, no error
    if (is.na(tab)) return(character(0))
    if (identical(field, "band_range")) {
      c(output_tabs = "CR Model simulation", out_sim_tabs = tab)
    } else {
      c(input_tabs = tab)
    }
  }

  # Snapshot of the entire input surface. The design table is normalized to a
  # plain 2-column frame so widget round-trips (row names, integer/double) can
  # never make an unchanged table look changed.
  capture_state <- function() {
    s <- lapply(HIST_INPUTS, function(id) input[[id]])
    names(s) <- HIST_INPUTS
    d <- design_rv()
    # Column order must match default_design / scen_parse_design, since
    # field_equal() compares the frames whole.
    s$.design <- data.frame(dose_mg = as.numeric(d$dose_mg),
                            dose    = as.numeric(d$dose),
                            rho     = as.numeric(d$rho))
    u <- uboin_design_rv()
    s$.uboin_design <- data.frame(dose = as.numeric(u$dose))
    s
  }

  # Tolerant comparison: numerics compare with a small tolerance because values
  # make a JSON round-trip through the browser; everything else compares
  # exactly. NAs compare equal, as all.equal defines.
  #
  # The design table needs a coarser rule. Handsontable hands values back at its
  # DISPLAY precision (hot_col format "0.000"), so clicking "Equal allocation"
  # writes rho = 1/3 and the redraw echoes 0.333 — different enough to look like
  # a second edit and cost the user two Ctrl+Z per click. Comparing at the same
  # 3 decimals the table shows makes the echo a no-op. The cost is that a
  # sub-0.0005 cell edit is not its own undo step, which is invisible anyway.
  HIST_DP <- 3
  field_equal <- function(x, y) {
    if (is.null(x) || is.null(y)) return(is.null(x) && is.null(y))
    if (length(x) != length(y)) return(FALSE)
    if (is.data.frame(x)) {
      return(nrow(x) == nrow(y) &&
               isTRUE(all.equal(round(x, HIST_DP), round(y, HIST_DP),
                                tolerance = 1e-9)))
    }
    if (is.numeric(x) && is.numeric(y)) {
      return(isTRUE(all.equal(x, y, tolerance = 1e-8)))
    }
    identical(x, y)
  }

  changed_fields <- function(a, b) {
    if (is.null(a) || is.null(b)) return(character(0))
    nms <- union(names(a), names(b))
    nms[!vapply(nms, function(nm) field_equal(a[[nm]], b[[nm]]), logical(1))]
  }

  states_equal <- function(a, b) {
    if (is.null(a) || is.null(b)) return(FALSE)
    if (!identical(names(a), names(b))) return(FALSE)
    length(changed_fields(a, b)) == 0
  }

  # Decompose "prev -> snap" into the individual user changes it represents:
  # one patch per changed input, and — when the table kept its shape — one patch
  # per changed CELL, so editing three cells costs three Ctrl+Z rather than one.
  # A row insert/delete is a single structural patch. Within one sampling window
  # the true typing order is unknown, so patches come out in declaration order.
  #
  # design_atomic collapses the whole table into one patch: the rho buttons
  # rewrite every row at once, and that is one user action, so it must cost one
  # Ctrl+Z. Only the table is collapsed — any input changed in the same window
  # still gets its own step.
  # Cell-level patches for ONE table field when its shape is unchanged, a single
  # structural patch otherwise. Shared by both dose tables — every table field
  # in the state must be routed through here, or an edit to it produces no
  # patches at all and the recorder drops it SILENTLY (length(patches) == 0 is
  # indistinguishable from a restore echo).
  table_patches <- function(prev_df, snap_df, field, atomic = FALSE) {
    if (field_equal(prev_df, snap_df)) return(list())
    if (atomic || nrow(prev_df) != nrow(snap_df) ||
        ncol(prev_df) != ncol(snap_df)) {
      return(list(list(field = field, cell = NULL)))
    }
    # Compare CELLS at the same display precision the whole-frame check uses.
    # field_equal() applies HIST_DP only to data frames, so a scalar cell would
    # fall through to the 1e-8 numeric rule — and after "Equal allocation" the
    # exact 1/3 held in history vs the 0.333 the widget echoes back would count
    # every rho cell as changed, inflating an unrelated edit by 3 extra steps.
    rp <- round(prev_df, HIST_DP); rs <- round(snap_df, HIST_DP)
    out <- list()
    for (j in seq_along(snap_df)) for (i in seq_len(nrow(snap_df))) {
      if (!field_equal(rp[i, j], rs[i, j])) {
        out[[length(out) + 1]] <- list(field = field, cell = c(i, j))
      }
    }
    out
  }

  state_patches <- function(prev, snap, design_atomic = FALSE) {
    out <- list()
    for (nm in HIST_INPUTS) {
      if (!field_equal(prev[[nm]], snap[[nm]])) {
        out[[length(out) + 1]] <- list(field = nm, cell = NULL)
      }
    }
    out <- c(out, table_patches(prev$.design, snap$.design, ".design",
                                atomic = design_atomic))
    # The ladder has no bulk-rewrite button, so it is never atomic.
    out <- c(out, table_patches(prev$.uboin_design, snap$.uboin_design,
                                ".uboin_design"))
    out
  }

  # Apply one patch, pulling the new value from `snap`. `[nm] <- list(v)` rather
  # than `[[nm]] <- v` because the latter DELETES the element when v is NULL
  # (an all-unchecked checkbox group), which would corrupt the snapshot shape.
  apply_patch <- function(state, snap, p) {
    if (is.null(p$cell)) {
      state[p$field] <- list(snap[[p$field]])
    } else {
      state[[p$field]][p$cell[1], p$cell[2]] <-
        snap[[p$field]][p$cell[1], p$cell[2]]
    }
    state
  }

  # A restore reaches the two halves of the state at different times: design_rv
  # is a server-side value and changes at once, while the input widgets only
  # report back after a browser round-trip. If the recorder happens to sample in
  # between — and it does, because a slow plot render blocks R long enough for
  # the debounce window to expire before the echo is processed — it sees a
  # PHANTOM state (new design, old inputs) that is neither the state being left
  # nor the one being restored, and splits one action into several entries.
  #
  # So a restore marks the history as settling: samples that do not match the
  # target are in flight and dropped, and the first one that matches clears the
  # mark. The countdown bounds it — a value that never echoes back exactly (a
  # rounding difference, say) expires the mark instead of wedging the recorder
  # shut, and whatever divergence is left then records as an ordinary edit.
  HIST_SETTLE <- 3L
  hist_settle <- reactiveVal(0L)

  # Push a snapshot back out to the widgets. Inputs on hidden tabs update fine
  # (their HTML exists from the start); the two dose tables are restored through
  # their reactiveVals + a forced redraw, a no-op until their tab is shown.
  # Both tables are set in the same flush, so they add no new settling phase.
  restore_state <- function(s) {
    hist_settle(HIST_SETTLE)
    for (id in HIST_NUMERIC) updateNumericInput(session, id, value = s[[id]])
    for (id in HIST_TEXT)    updateTextInput(session, id, value = s[[id]])
    updateSelectInput(session, HIST_SELECT, selected = s[[HIST_SELECT]])
    # selected = NULL means "leave alone", so an all-unchecked group needs
    # character(0) to actually clear.
    updateCheckboxGroupInput(session, HIST_CHKGRP,
                             selected = s[[HIST_CHKGRP]] %||% character(0))
    updateSliderInput(session, HIST_SLIDER, value = s[[HIST_SLIDER]])
    design_rv(s$.design)
    table_redraw(table_redraw() + 1)
    # A state captured before the ladder existed (or a partial scenario load)
    # can carry a NULL here; leave the ladder alone rather than blanking it.
    if (!is.null(s$.uboin_design)) {
      uboin_design_rv(s$.uboin_design)
      uboin_table_redraw(uboin_table_redraw() + 1)
    }
  }

  hist_past   <- reactiveVal(list())   # older states, most recent first
  hist_future <- reactiveVal(list())   # undone states, most recent first
  hist_now    <- reactiveVal(NULL)     # last recorded state

  # 350 ms: long enough that consecutive keystrokes in one field arrive as a
  # single sample, short enough that it never lags behind the user. It no longer
  # controls granularity across fields — the patch split below does.
  #
  # The hist_atomic() read is a DEPENDENCY, not a value: arming the flag forces
  # a sample even when the click changed nothing (clicking Normalize on already-
  # normalized weights). Without it the recorder would never run, the flag would
  # stay armed, and the user's NEXT multi-cell edit would wrongly collapse into
  # one step. Clearing the flag costs one extra empty sample, which returns
  # immediately; it cannot loop, because a reactiveVal set to its current value
  # does not invalidate.
  hist_snapshot <- debounce(reactive({
    hist_atomic()
    capture_state()
  }), 350)

  observeEvent(hist_snapshot(), {
    snap <- hist_snapshot()
    prev <- hist_now()
    if (is.null(prev)) { hist_now(snap); return() }   # session baseline
    # Wait out an in-flight restore (see HIST_SETTLE). Checked before the atomic
    # flag is consumed, so a rho click landing inside the window keeps its flag
    # armed for the next sample rather than losing it.
    st <- hist_settle()
    if (st > 0L) {
      if (states_equal(snap, prev)) hist_settle(0L) else hist_settle(st - 1L)
      return()
    }
    # Consume the atomic flag BEFORE the early return, so a rho button that
    # changed nothing (already normalized) cannot leave it armed for the next,
    # unrelated edit.
    atomic <- hist_atomic()
    if (atomic) hist_atomic(FALSE)
    patches <- state_patches(prev, snap, design_atomic = atomic)
    if (length(patches) == 0) return()                # restore echo / no-op
    # Walk prev -> snap one change at a time, pushing each waypoint. The final
    # state is `snap` itself, so the stack gains exactly length(patches) entries.
    p     <- hist_past()
    state <- prev
    for (patch in patches) {
      p     <- c(list(state), p)
      state <- apply_patch(state, snap, patch)
    }
    if (length(p) > HIST_MAX) p <- p[seq_len(HIST_MAX)]
    hist_past(p)
    hist_future(list())                               # new edit forks history
    hist_now(snap)
  }, ignoreNULL = FALSE)

  # src/dst are the two stacks; undo and redo are the same move mirrored.
  hist_go <- function(direction) {
    if (identical(direction, "undo")) {
      src <- hist_past;   dst <- hist_future
    } else {
      src <- hist_future; dst <- hist_past
    }
    stack <- src()
    if (length(stack) == 0) {
      showNotification(sprintf("Nothing to %s.", direction), duration = 2)
      return(invisible(NULL))
    }
    target <- stack[[1]]
    from   <- hist_now()
    dst(c(list(from), dst()))
    src(stack[-1])
    hist_now(target)        # set BEFORE restoring so the echo compares equal
    restore_state(target)
    # Bring the user to the control being rewound — but ONLY when exactly one
    # field differs. Per-change granularity guarantees that for ordinary edits
    # (and for the rho buttons, whose entry is the single field ".design"). A
    # scenario load is deliberately one coarse entry spanning ~24 fields, and
    # jumping to whichever of them happens to be first would be arbitrary, so
    # those leave the current tab alone.
    chg <- changed_fields(from, target)
    if (length(chg) == 1) {
      path <- HIST_TAB_PATH(chg[1])         # empty when the field is unmapped
      for (i in seq_along(path)) {
        updateTabsetPanel(session, names(path)[i], selected = unname(path[i]))
      }
    }
    invisible(NULL)
  }

  observeEvent(input$hist_undo_key, hist_go("undo"), ignoreInit = TRUE)
  observeEvent(input$hist_redo_key, hist_go("redo"), ignoreInit = TRUE)
  observeEvent(input$hist_undo_btn, hist_go("undo"), ignoreInit = TRUE)
  observeEvent(input$hist_redo_btn, hist_go("redo"), ignoreInit = TRUE)

  output$hist_status <- renderUI({
    div(style = "color:#666; font-size:11px; text-align:center; padding-top:4px;",
        sprintf("History: %d undo / %d redo · Ctrl+Z / Ctrl+Y",
                length(hist_past()), length(hist_future())))
  })

  # ===========================================================================
  # Scenarios — parameter sets stored as CSV in ./Scenarios
  # ===========================================================================
  # One file per scenario, two columns (parameter, value), one row per
  # parameter. Multi-valued parameters are comma-joined into a single cell, the
  # same way `n_vals` has always been entered, so the files stay short and
  # hand-editable:
  #
  #   parameter,value
  #   theta1,0.855
  #   dose,"-1.2, 2.02, 4.38"
  #   method,"MLE, FMLE, U-BOIN3"
  #
  # `n_cores` is deliberately NOT stored: worker count is a property of the
  # machine, not of the scenario, so loading a file someone else saved must not
  # reset it. Because it never appears in the parsed values, it survives the
  # load automatically — no special case anywhere below.
  SCEN_DIR <- "Scenarios"

  # CSV row order and per-row parse rule. `dose` and `rho` are two rows that
  # together rebuild the single state field `.design` (the D-LORD design);
  # `uboin_dose` is one row rebuilding `.uboin_design` (the U-BOIN3 ladder).
  #
  # NOTE for files written before the dose inputs were split: back then the
  # Doses tab WAS the ladder, so `dose`/`rho` in an old U-BOIN3 scenario hold
  # ladder values and would land in the D-LORD table. Such files must be
  # migrated by hand — see the migration note in changes.MD.
  SCEN_SPEC <- c(
    cr_model      = "select",
    theta1        = "numeric", theta2 = "numeric",
    theta3        = "numeric", theta4 = "numeric",
    Gamma         = "numeric", Delta  = "numeric",
    x_L           = "numeric", x_U    = "numeric",
    dose          = "design",  rho    = "design",
    uboin_dose    = "udesign",
    n_vals        = "text",
    N_sim         = "numeric", method = "chkgrp",
    stability_lim = "numeric", seed   = "numeric",
    uboin_cohort  = "numeric", uboin_s1 = "numeric", uboin_s2 = "numeric",
    uboin_N       = "numeric", uboin_CT = "numeric", uboin_CN = "numeric",
    psi_neutral   = "numeric", psi_success = "numeric", psi_toxic = "numeric",
    band_range    = "slider"
  )
  SCEN_METHODS <- c("MLE", "FMLE", "U-BOIN3")

  # Guard against drift: any input added to the undo history later must also be
  # added here, or scenarios would silently stop round-tripping it. Warn rather
  # than stop — a stale spec should not prevent the app from starting.
  local({
    gap <- setdiff(HIST_INPUTS,
                   c(setdiff(names(SCEN_SPEC), c("dose", "rho", "uboin_dose")),
                     "n_cores"))
    if (length(gap) > 0) {
      warning("SCEN_SPEC does not cover tracked input(s): ",
              paste(gap, collapse = ", "), call. = FALSE)
    }
  })

  scen_dir <- function() {
    if (!dir.exists(SCEN_DIR)) dir.create(SCEN_DIR, showWarnings = FALSE)
    SCEN_DIR
  }
  scen_list <- function() {
    f <- list.files(scen_dir(), pattern = "\\.csv$", ignore.case = TRUE)
    sort(sub("\\.[Cc][Ss][Vv]$", "", f))
  }
  scen_path    <- function(name) file.path(scen_dir(), paste0(name, ".csv"))
  # SCEN_NONE is the placeholder shown ONLY when the folder is empty; as soon as
  # there is at least one file the menu lists just the files. Its value is the
  # literal "---" rather than "" because selectize.js hides an empty-valued
  # choice, which would leave the box looking blank instead of showing "---".
  SCEN_NONE    <- "---"
  scen_choices <- function(lst) {
    if (length(lst) == 0) setNames(SCEN_NONE, SCEN_NONE) else setNames(lst, lst)
  }

  # ---- Encode ----------------------------------------------------------
  # as.character() on doubles gives up to 15 significant digits and reparses
  # exactly, so a save/load round-trip is lossless.
  scen_encode <- function(v) {
    if (is.null(v) || length(v) == 0) return("")
    v <- as.character(v)
    v[is.na(v)] <- ""
    paste(v, collapse = ", ")
  }

  scen_encode_state <- function(s) {
    vals <- vapply(names(SCEN_SPEC), function(nm) {
      kind <- SCEN_SPEC[[nm]]
      if (identical(kind, "design"))       scen_encode(s$.design[[nm]])
      else if (identical(kind, "udesign")) scen_encode(s$.uboin_design$dose)
      else                                 scen_encode(s[[nm]])
    }, character(1))
    data.frame(parameter = names(SCEN_SPEC), value = unname(vals),
               stringsAsFactors = FALSE)
  }

  # Minimal CSV quoting — only where it is actually required. write.csv would
  # quote every value, which makes the files noisier to read and hand-edit.
  scen_quote <- function(x) {
    if (grepl('["\r\n,]', x)) paste0('"', gsub('"', '""', x), '"') else x
  }
  scen_write <- function(path, rows) {
    writeLines(c("parameter,value",
                 paste0(rows$parameter, ",", vapply(rows$value, scen_quote,
                                                    character(1)))),
               path)
  }

  # ---- Parse -----------------------------------------------------------
  # Returns the typed value, or NULL if the cell is empty or unusable — the
  # caller then leaves that parameter at its current value and reports it.
  scen_parse <- function(txt, kind) {
    txt <- trimws(txt %||% "")
    if (!nzchar(txt)) return(NULL)
    parts <- trimws(strsplit(txt, ",", fixed = TRUE)[[1]])
    parts <- parts[nzchar(parts)]
    num   <- function(p) {
      x <- suppressWarnings(as.numeric(p))
      if (length(x) == 0 || anyNA(x)) NULL else x
    }
    switch(kind,
      numeric = { x <- num(parts); if (length(x) == 1) x else NULL },
      text    = txt,
      select  = if (txt %in% names(CR_MODELS)) txt else NULL,
      chkgrp  = if (all(parts %in% SCEN_METHODS)) intersect(SCEN_METHODS, parts)
                else NULL,
      slider  = { x <- num(parts)
                  if (length(x) == 2) sort(pmin(1, pmax(0, x))) else NULL },
      NULL)
  }

  # dose and rho must arrive together and agree in length. Blank rho cells are
  # allowed (the Doses tab already flags an unnormalized sum); a blank dose is
  # not, since it would silently drop a row from every downstream computation.
  scen_parse_design <- function(dose_txt, rho_txt) {
    sp <- function(t) suppressWarnings(
      as.numeric(trimws(strsplit(trimws(t %||% ""), ",", fixed = TRUE)[[1]])))
    d <- sp(dose_txt); r <- sp(rho_txt)
    if (length(d) < 1 || length(d) != length(r) || !all(is.finite(d))) return(NULL)
    # The CSV stores LOG doses only; the actual-dose column is derived, so the
    # file format is unchanged by the extra column in the table.
    data.frame(dose_mg = exp(d), dose = d, rho = r)
  }

  # The U-BOIN3 ladder is a single row of dose values, no allocation. Two
  # distinct finite levels are the minimum for escalation to mean anything.
  scen_parse_uboin_design <- function(dose_txt) {
    d <- suppressWarnings(as.numeric(
      trimws(strsplit(trimws(dose_txt %||% ""), ",", fixed = TRUE)[[1]])))
    if (length(d) < 2 || !all(is.finite(d))) return(NULL)
    data.frame(dose = d)
  }

  # ---- Load ------------------------------------------------------------
  # Applies as one history entry: `hist_now` is set to the target BEFORE any
  # widget is touched, exactly as hist_go() does, so the input events echoing
  # back from the browser compare equal and the recorder ignores them. That is
  # what makes a 24-parameter load cost exactly one Ctrl+Z — and it is immune
  # to the recorder's 350 ms window, which a flag-based approach would not be.
  scen_load <- function(name) {
    path <- scen_path(name)
    if (!file.exists(path)) {
      showNotification(sprintf("Scenario file '%s.csv' not found.", name),
                       type = "error"); return(invisible(NULL))
    }
    raw <- tryCatch(read.csv(path, stringsAsFactors = FALSE,
                             colClasses = "character"),
                    error = function(e) NULL)
    if (is.null(raw) || !all(c("parameter", "value") %in% names(raw))) {
      showNotification(sprintf(
        "'%s.csv' is not a scenario file (needs 'parameter' and 'value' columns).",
        name), type = "error"); return(invisible(NULL))
    }
    tab <- as.character(raw$value)
    tab[is.na(tab)] <- ""
    names(tab) <- trimws(as.character(raw$parameter))

    vals <- list(); bad <- character(0)
    for (nm in setdiff(names(SCEN_SPEC), c("dose", "rho", "uboin_dose"))) {
      if (!nm %in% names(tab)) next
      v <- scen_parse(tab[[nm]], SCEN_SPEC[[nm]])
      if (is.null(v)) bad <- c(bad, nm) else vals[nm] <- list(v)
    }
    if (all(c("dose", "rho") %in% names(tab))) {
      d <- scen_parse_design(tab[["dose"]], tab[["rho"]])
      if (is.null(d)) bad <- c(bad, "dose/rho") else vals[[".design"]] <- d
    }
    if ("uboin_dose" %in% names(tab)) {
      u <- scen_parse_uboin_design(tab[["uboin_dose"]])
      if (is.null(u)) bad <- c(bad, "uboin_dose")
      else vals[[".uboin_design"]] <- u
    }
    missing <- setdiff(setdiff(names(SCEN_SPEC), names(tab)), bad)
    unknown <- setdiff(names(tab), names(SCEN_SPEC))

    if (length(vals) == 0) {
      showNotification(sprintf("Nothing usable in '%s.csv'.", name),
                       type = "error"); return(invisible(NULL))
    }

    s_from <- capture_state()              # live truth, including n_cores
    s_to   <- s_from
    for (nm in names(vals)) s_to[nm] <- list(vals[[nm]])
    if (states_equal(s_from, s_to)) {
      showNotification(sprintf("Scenario '%s' is already loaded.", name),
                       duration = 3); return(invisible(NULL))
    }
    p <- c(list(s_from), hist_past())
    if (length(p) > HIST_MAX) p <- p[seq_len(HIST_MAX)]
    hist_past(p)
    hist_future(list())                    # a load forks history
    hist_now(s_to)                         # BEFORE restore -> echoes ignored
    restore_state(s_to)

    note <- sprintf("Loaded '%s' — %d parameter%s applied.",
                    name, length(vals), if (length(vals) == 1) "" else "s")
    # A heavily partial file can omit ~20 parameters; list a few and count the
    # rest rather than filling the screen with a notification.
    brief <- function(x, k = 6) {
      if (length(x) <= k) paste(x, collapse = ", ")
      else sprintf("%s and %d more", paste(x[seq_len(k)], collapse = ", "),
                   length(x) - k)
    }
    extra <- c(
      if (length(missing)) sprintf("not in file (kept current): %s",
                                   brief(missing)),
      if (length(bad))     sprintf("unusable: %s", brief(bad)),
      if (length(unknown)) sprintf("unrecognized: %s", brief(unknown))
    )
    if (length(extra) > 0) {
      showNotification(paste0(note, " ", paste(extra, collapse = "; "), "."),
                       type = "warning", duration = 8)
    } else {
      showNotification(note, type = "message", duration = 4)
    }
    invisible(NULL)
  }

  # ---- Wiring ----------------------------------------------------------
  # Holds a name whose appearance in the box must NOT load anything: the file
  # just saved (its contents are already on screen), and whatever the menu falls
  # back to whenever the list is populated. The placeholder is gone as soon as
  # the folder has files, so some file is always shown as selected — and merely
  # showing it must never mean applying it over the user's current inputs.
  scen_skip_load <- reactiveVal(NULL)
  scen_pending   <- reactiveVal(NULL)   # name awaiting overwrite confirmation

  # Which entry the box falls back to when the current one is not in the list.
  scen_fallback <- function(lst) if (length(lst) == 0) SCEN_NONE else lst[1]

  # Populate the menu once, at session start (no reactive dependencies, so this
  # never re-runs).
  observe({
    lst <- scen_list()
    sel <- scen_fallback(lst)
    scen_skip_load(sel)
    updateSelectInput(session, "scenario_sel", choices = scen_choices(lst),
                      selected = sel)
  })

  observeEvent(input$scenario_sel, {
    nm <- input$scenario_sel
    if (is.null(nm) || !nzchar(nm) || identical(nm, SCEN_NONE)) return()
    # Clear the guard on EVERY selection, not only on a match: a stale one
    # would otherwise sit there and swallow a later, genuine load of that file.
    js <- scen_skip_load(); scen_skip_load(NULL)
    if (identical(js, nm)) return()          # selection was set by the app
    scen_load(nm)
  }, ignoreInit = TRUE)

  observeEvent(input$scenario_refresh, {
    lst <- scen_list()
    cur <- input$scenario_sel %||% SCEN_NONE
    sel <- if (cur %in% lst) cur else scen_fallback(lst)
    scen_skip_load(sel)
    updateSelectInput(session, "scenario_sel", choices = scen_choices(lst),
                      selected = sel)
    showNotification(sprintf("Scenarios folder: %d file%s.", length(lst),
                             if (length(lst) == 1) "" else "s"), duration = 2)
  })

  observeEvent(input$scenario_save, {
    showModal(modalDialog(
      title = "Save scenario",
      textInput("scenario_name", "File name (without .csv)",
                value = { cur <- input$scenario_sel %||% SCEN_NONE
                          if (identical(cur, SCEN_NONE)) "" else cur }),
      helpText("Stores every input parameter except 'Worker cores'"),
      footer = tagList(modalButton("Cancel"),
                       actionButton("scenario_save_ok", "Save",
                                    class = "btn-primary")),
      easyClose = TRUE
    ))
  })

  scen_do_save <- function(name) {
    rows <- scen_encode_state(capture_state())
    ok <- tryCatch({ scen_write(scen_path(name), rows); TRUE },
                   error = function(e) {
                     showNotification(paste("Could not save:",
                                            conditionMessage(e)),
                                      type = "error"); FALSE
                   })
    if (!ok) return(invisible(NULL))
    removeModal()
    # Arm the guard only when the selection is actually about to change —
    # overwriting the already-selected file fires no event, so an unconditional
    # arm would never be consumed.
    if (!identical(input$scenario_sel, name)) scen_skip_load(name)
    updateSelectInput(session, "scenario_sel",
                      choices = scen_choices(scen_list()), selected = name)
    showNotification(sprintf("Saved scenario '%s' (%d parameters).",
                             name, nrow(rows)), type = "message", duration = 4)
    invisible(NULL)
  }

  # Strip a redundant extension and anything that cannot appear in a Windows
  # filename — including path separators, so a name can never escape ./Scenarios.
  scen_sanitize <- function(x) {
    x <- trimws(x %||% "")
    x <- sub("\\.[Cc][Ss][Vv]$", "", x)
    gsub('[\\\\/:*?"<>|]', "_", x)
  }

  observeEvent(input$scenario_save_ok, {
    name <- scen_sanitize(input$scenario_name)
    if (!nzchar(name)) {
      showNotification("Enter a file name.", type = "error"); return()
    }
    if (identical(name, SCEN_NONE)) {
      showNotification(sprintf("'%s' is reserved for the empty selection.",
                               SCEN_NONE), type = "error"); return()
    }
    if (file.exists(scen_path(name))) {
      # Stash the name: the confirm modal replaces the one holding the text box,
      # so input$scenario_name is no longer reliable by the time it is answered.
      scen_pending(name)
      showModal(modalDialog(
        title = "Overwrite?",
        sprintf("'%s.csv' already exists. Replace it?", name),
        footer = tagList(modalButton("Cancel"),
                         actionButton("scenario_overwrite_ok", "Overwrite",
                                      class = "btn-danger")),
        easyClose = TRUE))
      return()
    }
    scen_do_save(name)
  })

  observeEvent(input$scenario_overwrite_ok, {
    nm <- scen_pending()
    scen_pending(NULL)
    if (!is.null(nm) && nzchar(nm)) scen_do_save(nm)
  })

  # ---- Reactive: parsed inputs (validated) ----
  # Drop blank / half-added table rows (dose = NA) so they can never reach the
  # simulation or the live plots. rho is passed through as entered (use the
  # Normalize / Equal buttons to make it sum to 1).
  parsed_inputs <- reactive({
    df    <- design_rv()
    ok    <- is.finite(df$dose)
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    n_vec <- suppressWarnings(
      as.integer(trimws(strsplit(input$n_vals, ",", fixed = TRUE)[[1]]))
    )
    u     <- uboin_design_rv()
    list(
      theta_true = theta,
      x_k        = df$dose[ok],
      rho_k      = df$rho[ok],
      uboin_x    = u$dose[is.finite(u$dose)],
      n_sizes    = n_vec[!is.na(n_vec) & n_vec > 0]
    )
  })

  # rho sum tolerance: display rounds to a few decimals, so equal thirds store
  # as 0.333... and can never hit exactly 1. 1e-3 accepts normalized weights
  # while still flagging genuinely-unnormalized ones (e.g. 0.3/0.3/0.3 = 0.9).
  RHO_TOL <- 1e-3

  # ---- Design status indicator ----
  output$design_status <- renderUI({
    df  <- design_rv()
    s   <- sum(df$rho[is.finite(df$dose)], na.rm = TRUE)
    msg <- sprintf("Sum of rho = %.4f", s)
    if (abs(s - 1) > RHO_TOL) {
      div(style = "color: #c0392b;", strong("\u26A0 ", msg,
                                            " (click 'Normalize \u03C1')"))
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
  # not free either, so this reruns on CR Model / CR Model doses tab changes only.
  sensitivity_reactive <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    req(!anyNA(theta))
    x_L <- input$x_L; x_U <- input$x_U
    validate(
      need(!is.na(x_L) && !is.na(x_U),
           "Set dmin and dmax on the CR Model doses tab."),
      need(x_U > x_L, "dmax must be greater than dmin on the CR Model doses tab.")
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
  # Runs the selected steps in sequence: fixed-design MLE / FMLE estimation, and
  # the U-BOIN3 adaptive comparison — all from the single "Run simulation"
  # button, driven by the "Steps to run" checkboxes.
  observeEvent(input$run, {
    old_warn <- options(warn = 1); on.exit(options(old_warn), add = TRUE)
    inp <- parsed_inputs()

    steps <- input$method
    if (length(steps) < 1) {
      showNotification("Select at least one step (MLE, FMLE, or U-BOIN3).",
                       type = "error"); return()
    }
    est_methods    <- intersect(c("MLE", "FMLE"), steps)   # ordered
    run_uboin_step <- "U-BOIN3" %in% steps

    # Small validators reused by the checks below. isTRUE() guards every one
    # against NA (an emptied numeric input) so a blank field halts cleanly
    # instead of propagating NA into downstream comparisons.
    is_pos_int    <- function(x) isTRUE(is.finite(x) && x > 0 && x == round(x))
    is_nonneg_int <- function(x) isTRUE(is.finite(x) && x >= 0 && x == round(x))
    in_range      <- function(x, lo, hi) isTRUE(is.finite(x) && x >= lo && x <= hi)

    # --- Validation: Simulation tab settings (apply to every step) ---
    if (!is_pos_int(input$N_sim)) {
      showNotification("Monte Carlo replicates must be a positive integer (Simulation tab).",
                       type = "error"); return()
    }
    if (!isTRUE(is.finite(input$stability_lim) && input$stability_lim > 0)) {
      showNotification("Stability limit must be a positive number (Simulation tab).",
                       type = "error"); return()
    }
    if (!is_pos_int(input$seed)) {
      showNotification("Random seed must be a positive integer (Simulation tab).",
                       type = "error"); return()
    }
    # 0 is a documented sentinel ("0 = auto") for worker cores, not an error,
    # so this allows it rather than requiring strictly positive.
    if (!is_nonneg_int(input$n_cores)) {
      showNotification("Worker cores must be a non-negative integer (0 = auto; Simulation tab).",
                       type = "error"); return()
    }

    # --- Validation: theta must respect the paper's model domain (Sec 2.1) ---
    # "theta1,theta3 in R; theta2,theta4 > 0" -- the location-scale CR model
    # requires positive efficacy/toxicity slopes for G/F to be increasing in
    # dose. isTRUE() guards against NA (an emptied theta spinbutton).
    if (!isTRUE(inp$theta_true[2] > 0) || !isTRUE(inp$theta_true[4] > 0)) {
      showNotification(
        paste0("theta2 and theta4 must be > 0 (CR Model tab) — the paper's ",
               "contingent response model requires positive efficacy and ",
               "toxicity slopes."),
        type = "error", duration = 8)
      return()
    }

    # --- Validation: the implied therapeutic window must be well-ordered ---
    # LORDs restrict candidate doses to [MinED, MTD] and expect OBD inside it;
    # some theta/Gamma/Delta combinations do not satisfy MinED <= OBD <= MTD
    # (or fail to solve for one of the three at all).
    true_targets <- get_target_doses(inp$theta_true, Gamma = input$Gamma,
                                     Delta = input$Delta, model = input$cr_model)
    if (anyNA(true_targets)) {
      showNotification(
        paste0("Could not solve for MinED/OBD/MTD at the current theta/",
               "Gamma/Delta (CR Model tab) — adjust them and try again."),
        type = "error", duration = 8)
      return()
    }
    # Warn, do NOT halt: a disordered window is a legitimate scenario, not a
    # malformed input. The shipped "UBOIN D - all toxic" scenario (MinED=-1.017,
    # OBD=-1.800, MTD=0.113) is precisely the case where every dose is too toxic
    # and "None" is the CORRECT MTD/OBD recommendation — the thing the U-BOIN3
    # decision-rule study exists to measure. Blocking it made a shipped scenario
    # impossible to run. Targets that cannot be solved at all (anyNA above) are
    # still a hard stop, since nothing downstream can use them.
    ord_tol <- 1e-6
    if (!(true_targets["MinED"] <= true_targets["OBD"] + ord_tol &&
          true_targets["OBD"] <= true_targets["MTD"] + ord_tol)) {
      showNotification(
        sprintf(paste0("MinED <= OBD <= MTD does not hold for the current ",
                       "theta/Gamma/Delta (MinED=%.3f, OBD=%.3f, MTD=%.3f) — ",
                       "the therapeutic window is not well-ordered. Running ",
                       "anyway; interpret the target-dose summaries with care."),
               true_targets["MinED"], true_targets["OBD"], true_targets["MTD"]),
        type = "warning", duration = 10)
    }

    # --- Validation: the D-LORD design ('CR Model doses' tab) ---
    # Used by the MLE/FMLE study AND by the D-LORD arm of the head-to-head.
    if (length(inp$x_k) < 2) {
      showNotification("Need at least 2 dose levels (CR Model doses tab).",
                       type = "error"); return()
    }
    if (length(inp$x_k) != length(inp$rho_k)) {
      showNotification("dose and rho must have same length.", type = "error"); return()
    }
    if (any(!is.finite(inp$rho_k))) {
      showNotification("Some rho cells are blank — fill them or click 'Normalize ρ' on the CR Model doses tab.",
                       type = "error"); return()
    }
    if (abs(sum(inp$rho_k) - 1) > RHO_TOL) {
      showNotification("rho must sum to 1 (click 'Normalize ρ' on the CR Model doses tab).",
                       type = "error"); return()
    }
    if (length(est_methods) > 0) {
      # Strict format check on the RAW string: one or more positive integers
      # separated by single commas (optional surrounding whitespace), no
      # blank entries, non-numeric tokens, or stray leading/trailing commas.
      # The parser downstream (parsed_inputs()) silently drops bad tokens
      # instead of erroring, which hid typos like "30,dsa,45,90" or a
      # trailing "30,45,90,".
      n_vals_fmt_ok <- grepl("^\\s*[1-9][0-9]*\\s*(,\\s*[1-9][0-9]*\\s*)*$",
                             input$n_vals)
      if (!isTRUE(n_vals_fmt_ok)) {
        showNotification(
          paste0("Sample sizes (CR Model doses tab) must be a comma-separated ",
                 "list of positive integers, e.g. '30, 45, 60, 90' — no blank ",
                 "entries, non-numeric values, or stray commas."),
          type = "error", duration = 8)
        return()
      }
    }
    if (length(est_methods) > 0 && length(inp$n_sizes) < 1) {
      showNotification("Provide at least one valid sample size (CR Model doses tab).",
                       type = "error"); return()
    }
    # --- Validation: the U-BOIN3 ladder ('U-BOIN3 doses' tab) ---
    if (run_uboin_step) {
      if (length(inp$uboin_x) < 2) {
        showNotification("Need at least 2 dose levels on the U-BOIN3 doses tab.",
                         type = "error"); return()
      }
      if (anyDuplicated(inp$uboin_x) > 0) {
        showNotification("U-BOIN3 dose levels must be distinct.",
                         type = "error"); return()
      }

      # --- Validation: U-BOIN3 tab settings ---
      if (!in_range(input$psi_neutral, 0, 100) || !in_range(input$psi_success, 0, 100) ||
          !in_range(input$psi_toxic, 0, 100)) {
        showNotification(
          "Utility weights psi (neutral / success / toxic) must each be within [0, 100] (U-BOIN3 tab).",
          type = "error"); return()
      }
      if (!in_range(input$uboin_CT, 0, 1) || !in_range(input$uboin_CN, 0, 1)) {
        showNotification("C_T and C_N must each be within [0, 1] (U-BOIN3 tab).",
                         type = "error"); return()
      }
      if (!is_pos_int(input$uboin_N)) {
        showNotification("Max N must be a positive integer (U-BOIN3 tab).",
                         type = "error"); return()
      }
      if (!is_pos_int(input$uboin_cohort) || input$uboin_cohort > input$uboin_N) {
        showNotification("Cohort size must be a positive integer no greater than Max N (U-BOIN3 tab).",
                         type = "error"); return()
      }
      if (!is_pos_int(input$uboin_s1) || input$uboin_s1 > input$uboin_N) {
        showNotification("s1 must be a positive integer no greater than Max N (U-BOIN3 tab).",
                         type = "error"); return()
      }
      if (!is_pos_int(input$uboin_s2) || input$uboin_s2 > input$uboin_N) {
        showNotification("s2 must be a positive integer no greater than Max N (U-BOIN3 tab).",
                         type = "error"); return()
      }
    }

    n_cores_val <- if (input$n_cores == 0) NULL else input$n_cores
    n_steps     <- length(est_methods) + as.integer(run_uboin_step)
    log_buffer  <- character(0)

    # Workers spawned, not workers busy: this is the cluster size the engines
    # will ask makeCluster() for, so the bar reports what was initiated.
    n_workers    <- resolve_worker_count(n_cores_val)
    progress_msg <- if (n_workers <= 1) {
      "Running simulation (1 worker, sequential)"
    } else {
      sprintf("Running simulation (%d worker cores)", n_workers)
    }

    withProgress(message = progress_msg, value = 0, {
      withCallingHandlers(
        {
          # ---- Fixed-design MLE / FMLE estimation study ----
          if (length(est_methods) > 0) {
            # Pre-generate all Monte Carlo datasets ONCE, under the user's seed,
            # before any parallel work; MLE and FMLE then estimate from the SAME
            # data (paired), reproducible regardless of worker count.
            incProgress(0, detail = "Generating Monte Carlo datasets")
            sim_data <- pregenerate_datasets(
              N_sim = input$N_sim, n_sizes = inp$n_sizes, x_k = inp$x_k,
              rho_k = inp$rho_k, theta_true = inp$theta_true,
              model = input$cr_model, seed = input$seed
            )
            # Denominator for the incremental callback below: total replicates
            # this ONE method's call will process, across all n_sizes. Each
            # chunk of ~100 (see run_simulation's progress_chunk) advances the
            # bar by its share of this method's 1/n_steps slice, instead of
            # the whole slice landing in one jump when the method finishes.
            est_total_reps <- input$N_sim * length(inp$n_sizes)
            combined <- bind_rows(lapply(est_methods, function(m) {
              incProgress(0, detail = paste("Estimator:", m))
              res <- run_simulation(
                method = m, sim_data = sim_data, x_k = inp$x_k,
                theta_true = inp$theta_true, Gamma = input$Gamma,
                Delta = input$Delta, stability_lim = input$stability_lim,
                n_cores = n_cores_val, model = input$cr_model,
                progress_callback = function(n_done) {
                  incProgress(n_done / est_total_reps / n_steps)
                }
              )
              res
            }))
            results_rv$combined     <- combined
            results_rv$oc           <- compute_oc(combined, inp$theta_true,
                                                  Gamma = input$Gamma,
                                                  Delta = input$Delta,
                                                  model = input$cr_model)
            results_rv$theta_true   <- inp$theta_true
            results_rv$model        <- input$cr_model
            results_rv$true_targets <- get_target_doses(
              inp$theta_true, Gamma = input$Gamma, Delta = input$Delta,
              model = input$cr_model
            )
          }

          # ---- U-BOIN3 adaptive comparison (Studies 1 & 2) ----
          if (run_uboin_step) {
            # Two DIFFERENT dose sets, as in paper Sec. 4.2: D-LORD runs on the
            # continuous design from the 'CR Model doses' tab, U-BOIN3 on the
            # ladder from the 'U-BOIN3 doses' tab. Sorted because BOIN
            # escalation is defined over an ordered ladder.
            ord     <- order(inp$x_k)
            dlord_x <- inp$x_k[ord]
            rho     <- inp$rho_k[ord]
            x_doses <- sort(inp$uboin_x)
            theta   <- inp$theta_true
            model   <- input$cr_model
            psi     <- c(input$psi_neutral, input$psi_success, input$psi_toxic)
            N       <- input$uboin_N
            n_sim   <- input$N_sim
            seed    <- input$seed

            # Exact design: approximate weights rho -> integer counts n_k,
            # with the last element absorbing the rounding residual so the
            # allocation sums to N exactly.
            dlord_n <- round(N * rho)
            dlord_n[length(dlord_n)] <- N - sum(dlord_n[-length(dlord_n)])
            td <- true_discrete_doses(theta, x_doses, model, input$Gamma)

            # Denominator for the incremental callback below: total replicates
            # across the whole U-BOIN3 step (2 head-to-head arms + 1
            # decision-rules pass, all counted toward this step's single
            # 1/n_steps slice). Each chunk of ~100 replicates (see
            # run_headtohead/run_decision_rules's progress_chunk) advances the
            # bar by its share, instead of the whole slice landing in two
            # jumps when each sub-study finishes.
            uboin_total_reps <- 3 * n_sim
            uboin_progress <- function(n_done) {
              incProgress(n_done / uboin_total_reps / n_steps)
            }

            incProgress(0, detail = "U-BOIN3: head-to-head vs D-LORD")
            hh <- run_headtohead(
              theta, model = model, x_doses = x_doses,
              dlord_x = dlord_x, dlord_n = dlord_n,
              N_total = N, N_sim = n_sim,
              Gamma = input$Gamma, Delta = input$Delta, psi = psi,
              cohort_size = input$uboin_cohort, s1 = input$uboin_s1,
              s2 = input$uboin_s2, CT = input$uboin_CT, CN = input$uboin_CN,
              x_L = input$x_L, master_seed = seed, n_cores = n_cores_val,
              progress_callback = uboin_progress
            )
            incProgress(0, detail = "U-BOIN3: decision-rule study")
            dr <- run_decision_rules(
              theta, model = model, x_doses = x_doses,
              N_total = N, N_sim = n_sim,
              Gamma = input$Gamma, Delta = input$Delta, psi = psi,
              cohort_size = input$uboin_cohort, s1 = input$uboin_s1,
              s2 = input$uboin_s2, CT = input$uboin_CT, CN = input$uboin_CN,
              true_mtd_dose = td$mtd, true_obd_dose = td$obd,
              master_seed = seed, n_cores = n_cores_val,
              progress_callback = uboin_progress
            )
            uboin_rv$hh      <- hh
            uboin_rv$oc      <- compute_headtohead_oc(hh)
            uboin_rv$dr      <- dr
            uboin_rv$mtd_tbl <- selection_table(dr$results, "MTD", dr$x_doses, td$mtd)
            uboin_rv$obd_tbl <- selection_table(dr$results, "OBD", dr$x_doses, td$obd)
          }
        },
        message = function(m) {
          log_buffer <<- c(log_buffer, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })

    results_rv$log <- paste(log_buffer, collapse = "")
    uboin_rv$log   <- paste(log_buffer, collapse = "")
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
  
  # ---- Section 3.2 sample-size curves (paper Figures 6-8) ----
  # Derived entirely from the run already in results_rv — no extra simulation.
  # They sit in the "CR Model simulation" group, so they honour the same
  # Both/MLE/FMLE switch as the rest of that group.
  rmse_theta_df <- reactive({
    req(results_display())
    compute_rmse_theta(results_display(), results_rv$theta_true)
  })

  existence_df <- reactive({
    req(results_display())
    compute_existence(results_display())
  })

  output$rmse_theta_plot <- renderPlot({
    plot_rmse_theta(rmse_theta_df(), results_rv$model)
  })

  output$rmse_targets_plot <- renderPlot({
    req(oc_display())
    plot_rmse_targets(oc_display(), results_rv$model)
  })

  output$existence_plot <- renderPlot({
    plot_existence(existence_df(), results_rv$model)
  })

  output$existence_table <- renderDT({
    df <- existence_df() |>
      mutate(Pr_Usable = round(Pr_Usable, 4))
    datatable(df, options = list(pageLength = 10, dom = "t"),
              rownames = FALSE)
  })

  output$dl_rmse_theta_plot <- downloadHandler(
    filename = function() paste0("rmse_theta_", Sys.Date(), ".png"),
    content  = function(file) {
      ggsave(file, plot_rmse_theta(rmse_theta_df(), results_rv$model),
             width = 10, height = 5, dpi = 150)
    }
  )

  output$dl_rmse_targets_plot <- downloadHandler(
    filename = function() paste0("rmse_targets_", Sys.Date(), ".png"),
    content  = function(file) {
      req(oc_display())
      ggsave(file, plot_rmse_targets(oc_display(), results_rv$model),
             width = 12, height = 5, dpi = 150)
    }
  )

  output$dl_existence_plot <- downloadHandler(
    filename = function() paste0("pr_estimate_exists_", Sys.Date(), ".png"),
    content  = function(file) {
      ggsave(file, plot_existence(existence_df(), results_rv$model),
             width = 9, height = 5.5, dpi = 150)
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

  # ===========================================================================
  # U-BOIN3 / D-LORD comparison (Studies 1 & 2)
  # ===========================================================================
  uboin_rv <- reactiveValues(hh = NULL, oc = NULL, dr = NULL,
                             mtd_tbl = NULL, obd_tbl = NULL, log = "")

  # True discrete MTD/OBD from theta+grid: MTD = highest safe dose (pi3 <= Gamma);
  # OBD = safe dose maximizing pi2. NA = "None".
  true_discrete_doses <- function(theta, x_doses, model, Gamma) {
    pi3  <- vapply(x_doses, function(x) cr_probs_model(theta, x, model)[3], numeric(1))
    pi2  <- vapply(x_doses, function(x) cr_probs_model(theta, x, model)[2], numeric(1))
    safe <- which(pi3 <= Gamma)
    if (length(safe) == 0) return(list(mtd = NA_integer_, obd = NA_integer_))
    list(mtd = max(safe), obd = safe[which.max(pi2[safe])])
  }

  # (The U-BOIN3 comparison now runs as the "U-BOIN3" step inside the main
  # `observeEvent(input$run, ...)` handler above — no separate run button.)

  # Round numeric columns of a selection table for display.
  .disp_tbl <- function(tbl) {
    num <- vapply(tbl, is.numeric, logical(1))
    tbl[num] <- lapply(tbl[num], function(x) round(x, 1))
    tbl
  }

  # ---- Study 1 outputs ----
  output$uboin_hh_status <- renderUI({
    if (is.null(uboin_rv$hh)) {
      div(style = "color:#666;", em("Not run yet"))
    } else {
      m <- uboin_rv$hh$meta
      div(strong("Last run: "),
          sprintf("%s | N=%d | %d sims | D-LORD doses %s (n = %s)",
                  resolve_model(m$model)$label, m$N_total, m$N_sim,
                  paste(round(uboin_rv$hh$dlord_x, 2), collapse = ", "),
                  paste(uboin_rv$hh$dlord_n, collapse = ":")))
    }
  })
  output$uboin_oc_table <- renderDT({
    req(uboin_rv$oc)
    datatable(uboin_rv$oc, rownames = FALSE,
              options = list(dom = "t", pageLength = 20))
  })
  output$uboin_alloc_plot   <- renderPlot({ req(uboin_rv$hh); plot_allocation_compare(uboin_rv$hh) })
  output$uboin_outcome_plot <- renderPlot({ req(uboin_rv$hh); plot_outcome_compare(uboin_rv$hh) })
  output$uboin_theta_plot   <- renderPlot({ req(uboin_rv$hh); plot_theta_compare(uboin_rv$hh) })
  output$uboin_targets_plot <- renderPlot({ req(uboin_rv$hh); plot_targets_compare(uboin_rv$hh) })

  # ---- Study 2 outputs ----
  output$uboin_dr_status <- renderUI({
    if (is.null(uboin_rv$dr)) {
      div(style = "color:#666;", em("Not run yet."))
    } else {
      d <- uboin_rv$dr
      # Shown as dose VALUE (not level index), matching the MTD/OBD selection
      # tables and the selection-panel plot below.
      dose_lab <- function(idx) {
        if (is.na(idx)) "None" else sprintf("%.3f", d$x_doses[idx])
      }
      div(strong("True doses: "),
          sprintf("MTD = %s, OBD = %s",
                  dose_lab(d$true_mtd_dose), dose_lab(d$true_obd_dose)))
    }
  })
  output$uboin_selection_plot <- renderPlot({ req(uboin_rv$dr); plot_selection_panel(uboin_rv$dr) })
  output$uboin_mtd_table <- renderDT({
    req(uboin_rv$mtd_tbl)
    datatable(.disp_tbl(uboin_rv$mtd_tbl), rownames = FALSE, options = list(dom = "t"))
  })
  output$uboin_obd_table <- renderDT({
    req(uboin_rv$obd_tbl)
    datatable(.disp_tbl(uboin_rv$obd_tbl), rownames = FALSE, options = list(dom = "t"))
  })
  # ---- U-BOIN3 downloads ----
  output$dl_uboin_oc_csv <- downloadHandler(
    filename = function() paste0("uboin_oc_", Sys.Date(), ".csv"),
    content  = function(file) { req(uboin_rv$oc); write.csv(uboin_rv$oc, file, row.names = FALSE) }
  )
  .dl_uboin_plot <- function(plot_fun, w = 10, h = 6) {
    downloadHandler(
      filename = function() paste0("uboin_plot_", Sys.Date(), ".png"),
      content  = function(file) { req(uboin_rv$hh); ggsave(file, plot_fun(uboin_rv$hh), width = w, height = h, dpi = 150) }
    )
  }
  output$dl_uboin_alloc_plot   <- .dl_uboin_plot(plot_allocation_compare)
  output$dl_uboin_outcome_plot <- .dl_uboin_plot(plot_outcome_compare)
  output$dl_uboin_theta_plot   <- .dl_uboin_plot(plot_theta_compare, h = 8)
  output$dl_uboin_targets_plot <- .dl_uboin_plot(plot_targets_compare, h = 7)
  output$dl_uboin_selection_plot <- downloadHandler(
    filename = function() paste0("uboin_selection_", Sys.Date(), ".png"),
    content  = function(file) { req(uboin_rv$dr); ggsave(file, plot_selection_panel(uboin_rv$dr), width = 10, height = 8, dpi = 150) }
  )
  output$dl_uboin_selection_csv <- downloadHandler(
    filename = function() paste0("uboin_selection_", Sys.Date(), ".csv"),
    content  = function(file) {
      req(uboin_rv$mtd_tbl, uboin_rv$obd_tbl)
      m <- uboin_rv$mtd_tbl; m$Target <- "MTD"
      o <- uboin_rv$obd_tbl; o$Target <- "OBD"
      write.csv(dplyr::bind_rows(m, o), file, row.names = FALSE)
    }
  )
}

# Small null-coalescing helper (Shiny ships one but keep self-contained)
`%||%` <- function(a, b) if (is.null(a)) b else a


# ──────────────────────────────────────────────────────────────
# Surface reactive errors in the UI. NOTE: warn = 1 (print warnings), NOT
# warn = 2 — the latter converts every benign ggplot "removed N rows" warning
# (blank/out-of-range data points) into a fatal render error, which is too
# brittle for an interactive app. Warnings still appear in the console/log.
# Set to 2 temporarily if you need to hunt a specific warning during debugging.
if (packageVersion("shiny") >= "1.7") {
  options(shiny.printReactiveErrors = TRUE)
}
options(warn = 1)
# ──────────────────────────────────────────────────────────────


shinyApp(ui, server)
