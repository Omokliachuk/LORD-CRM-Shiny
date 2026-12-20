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
  #
  # The open dropdown is allowed to exceed the control's width and is anchored
  # to its RIGHT edge, so a name longer than the box still reads in full instead
  # of being clipped, and the menu grows leftwards into the empty title row
  # rather than off the side of the page.
  tags$head(tags$style(HTML("
    #scenario_bar .form-group { margin-bottom: 0; }
    #scenario_bar .selectize-control { margin-bottom: 0; text-align: left; }
    #scenario_bar .selectize-input { padding-right: 26px; }
    #scenario_bar .selectize-dropdown {
      text-align: left;
      width: auto !important;
      min-width: 100%;
      right: 0;
      left: auto;
    }
    #scenario_bar .selectize-dropdown .option { white-space: nowrap; }
  "))),

  # The output tabset is two levels deep, and Bootstrap 3 styles a nested
  # .nav-tabs exactly like its parent — two identical strips 20px apart read as
  # one wrapped row, and there is then no way to tell which level a click
  # lands on. This makes the inner strip visibly subordinate: indented, one
  # step down in size, lighter until active. `.subtabs` is an explicit wrapper
  # (see the "CRM Simulation" / "CRM vs Uniform" panels) rather than a
  # descendant selector off #output_tabs, so it does not depend on the DOM
  # shape tabsetPanel() happens to emit.
  tags$head(tags$style(HTML("
    .subtabs { margin-left: 14px; }
    .subtabs > .tabbable > ul.nav-tabs > li > a {
      font-size: 13px;
      padding: 5px 11px;
      color: #777;
    }
    .subtabs > .tabbable > ul.nav-tabs > li.active > a { color: #333; }
  "))),

  # 6/6 rather than 7/5: the widened scenario select plus its two icon buttons
  # need ~450px, which overflowed a 5-column cell at a 1024px window and pushed
  # the buttons off the right edge. The title wraps to two lines either way.
  fluidRow(
    column(6, titlePanel("Phase I-II Dose-Finding Simulation (MLE & FMLE)")),
    column(
      6,
      div(
        id = "scenario_bar",
        # Deliberately NOT nowrap: on a genuinely narrow window the buttons
        # should drop to a second line, right-aligned, rather than be clipped
        # away where they cannot be clicked.
        style = "text-align:right; padding-top:26px;",
        span(style = "font-weight:600; margin-right:6px; vertical-align:middle;",
             "Scenario"),
        # 300px fits the longest shipped name in full — "Scenario E - shallow
        # toxicity - M1-M4" needs 264px including the caret padding — now that
        # every file carries a mode suffix. A longer name a user saves still
        # ellipsises here, but the open dropdown grows past this width (see the
        # CSS above) so it stays readable.
        div(style = "display:inline-block; vertical-align:middle; width:300px;",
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

  # Two pages: the interactive simulator, and the outputs of Sections 5-7,
  # which have their own controls and take none of the simulator's inputs.
  tabsetPanel(id = "page", type = "pills",
  tabPanel("Simulator", br(),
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
          helpText(strong("Nominal θ₀"), " — builds the design and is where ",
                   "FMLE starts: (theta1, theta2, theta3, theta4). With the ",
                   "box below unticked it is also the truth."),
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
          helpText("Target doses implied by θ₀:"),
          verbatimTextOutput("true_targets_preview"),

          hr(),
          checkboxInput("truth_differs", "Data come from a different truth",
                        value = FALSE),
          conditionalPanel(
            "input.truth_differs == true",
            helpText("The design and the analysis keep θ₀. Only the mechanism ",
                     "that generates the data changes, and the results are ",
                     "scored against it."),
            actionButton("truth_copy", "Copy θ₀ into true θ", class = "btn-sm"),
            br(), br(),
            fluidRow(
              column(6, numericInput("theta_true1", "true theta1",
                                     value = default_theta[1], step = 0.1)),
              column(6, numericInput("theta_true2", "true theta2",
                                     value = default_theta[2], step = 0.1))
            ),
            fluidRow(
              column(6, numericInput("theta_true3", "true theta3",
                                     value = default_theta[3], step = 0.1)),
              column(6, numericInput("theta_true4", "true theta4",
                                     value = default_theta[4], step = 0.1))
            ),
            selectInput("true_model", "True efficacy model",
                        choices = true_model_choices, selected = "SAME"),
            tags$details(
              # Bootstrap 3 sets summary to display:block, which drops the
              # arrow and leaves nothing to say it can be opened.
              tags$summary(style = "display:list-item; cursor:pointer;",
                           "Advanced misspecification (click to open)"),
              helpText("Quadratic terms in ln dose: efficacy predictor ",
                       "θ₁ + θ₂x + κx², toxicity θ₃ + θ₄x + υx². The plateau ",
                       "multiplies the efficacy probability."),
              fluidRow(
                column(6, numericInput("kappa", "κ (efficacy x²)",
                                       value = 0, step = 0.01)),
                column(6, numericInput("upsilon", "υ (toxicity x²)",
                                       value = 0, step = 0.01))
              ),
              fluidRow(
                column(6, numericInput("p_max", "Efficacy plateau p_max",
                                       value = 1, min = 0.05, max = 1,
                                       step = 0.05)),
                column(6, selectInput("tox_link", "True toxicity link",
                                      choices = tox_link_choices))
              )
            ),
            br(),
            helpText("True target doses, and what the current design does ",
                     "to patients:"),
            verbatimTextOutput("truth_preview")
          )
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

          # One editor in single-model mode; one PER MODEL under Model
          # Comparison, since the paper simulates each link on its own D-LORD
          # and those designs differ (Figure 1: same outer doses, different
          # middle dose and weights). conditionalPanel rather than a uiOutput so
          # both halves exist in the DOM from the start — the rhandsontable
          # widgets and their buttons then keep their state across mode
          # switches, and the history restore path can reach a table whose tab
          # is not currently visible.
          conditionalPanel(
            sprintf("input.cr_model != '%s'", CMP_KEY),
            design_editor_ui("")
          ),
          conditionalPanel(
            sprintf("input.cr_model == '%s'", CMP_KEY),
            helpText(strong("Model Comparison:"), " one design per contingent ",
                     "response model — the run simulates each link on its own. ",
                     "Defaults are the paper's Figure 1 D-LORDs."),
            do.call(tabsetPanel, c(
              list(id = "design_model_tabs"),
              lapply(MODEL_KEYS, function(k)
                tabPanel(k, br(), design_editor_ui(paste0("_", k))))
            ))
          ),
          helpText("D-Optimal computes the D-optimal ", strong("allocation"),
                   " for the doses currently in that table, at the current ",
                   "theta. It rewrites ρ only — the doses are left exactly as ",
                   "entered. Enter a full candidate ladder and the solver puts ",
                   "ρ = 0 on the rungs it does not want; ", strong("Drop ρ = 0"),
                   " then deletes those rows, leaving the design's support."),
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

          hr(),
          checkboxInput("run_uniform",
                        "Also run the Uniform design",
                        value = FALSE),
          numericInput("uniform_k", "Uniform design dose levels",
                       value = UNIFORM_N_DOSES, min = 2, step = 1),
          helpText("Second arm on equally spaced doses from dmin to the MTD, ",
                   "equal allocation — the comparator in Figures 6-8. Roughly ",
                   "doubles the run time. The first arm is whatever the ",
                   "'CR Model doses' table holds, so press ", strong("D-Optimal"),
                   " first for a true D-LORD ('Model Comparison' does it for you)."),

          hr(),
          checkboxInput("make_report",
                        "Generate report for this run",
                        value = FALSE),
          helpText("Writes a PDF into the ", strong("Reports"), " folder when ",
                   "the run finishes, named after the selected scenario and the ",
                   "run time. Covers the theory, this run's inputs, and every ",
                   "figure it produced. Needs Chrome or Edge installed — the ",
                   "PDF is printed from a browser, not from LaTeX."),
          # Nested under the report checkbox because it means nothing without
          # one. conditionalPanel rather than a disabled input: the option is
          # simply absent until it applies.
          conditionalPanel(
            "input.make_report == true",
            checkboxInput("open_report",
                          "Open it when it is ready",
                          value = TRUE),
            helpText("Hands the finished file to your default PDF ",
                     "application. Ignored unless the browser and R are on ",
                     "the same machine — served from a host it would open a ",
                     "viewer on the server, not here.")
          ),

          hr(),
          # Seeded from DEFAULT_STABILITY_LIM so the box opens on the engine's
          # own default rather than a second copy of the number that could
          # drift from it. min = 1 only; there is no upper bound, and a very
          # large value is how the cap is switched off.
          numericInput("stability_lim", "Stability limit (|target| cap)",
                       value = DEFAULT_STABILITY_LIM, min = 1),
          # One rule, both methods: separation, monotonicity and this cap. The
          # survivors are the only count the app reports — N_Ascertained is
          # nothing left to conflate.
          helpText("Applies to ", strong("both methods."), " Discards any ",
                   "replicate with a missing target dose or one above this. ",
                   "With the separation and monotonicity tests it forms the ",
                   "whole acceptance rule, so the survivors are ",
                   strong("N_Ascertained"), " — the same number Figure 3 plots ",
                   "as Pr(acceptable estimate). Set very large (e.g. 1e6) to ",
                   "disable."),
          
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
          # N_CORES_AUTO is default_worker_cores(), the same call the engine
          # makes, so this figure is the cluster that actually gets spawned
          # rather than a second guess at it.
          helpText(sprintf(paste("This machine reports %d logical cores;",
                                 "auto uses all of them. Lower it if memory,",
                                 "not cores, is the constraint."),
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
      
      uiOutput("display_method_ui"),


      # Output tabs, assembled from two lists so the non-paper ones can be
      # dropped wholesale. Built with do.call() rather than written literally
      # because `tabsetPanel` takes its panels as ..., and c() flattens the two
      # lists into that argument list.
      #
      # Two levels deep. The two analytic figures need no run and stay at the
      # top; the eight run outputs are grouped by WHAT IS BEING COMPARED —
      # "CRM Simulation" is MLE against FMLE on the D-LORD (paper Section 3.2),
      # "CRM vs Uniform" is one design against the other (Section 3.3, and
      # every tab in it is empty unless the Uniform arm was run). Each tab
      # still carries its own paper-section helpText rather than leaning on the
      # group it now sits in, so nothing depends on the grouping to be read.
      #
      # Order follows the paper: Figures 1-8 in sequence, with the OC table
      # (Supplementary Materials in the paper, so it has no figure number) at
      # the end of the group whose figures it summarises, then everything
      # EXTRA_OUTPUTS governs.
      do.call(tabsetPanel, c(
        list(id = "output_tabs"),

        # ---- Paper Sections 3.1-3.3, Figures 1-8, plus the OC summaries ----
        list(
          tabPanel(
            "π curves",
            br(),
            helpText(strong("Paper Section 3.1, Figure 1."), " Theoretical ",
                     "response curves for the selected contingent response ",
                     "model. Analytic, no run required."),
            downloadButton("dl_pi_theoretical_plot", "Download as PNG",
                           class = "btn-sm"),
            downloadButton("dl_pi_theoretical_pdf", "Download as PDF",
                           class = "btn-sm"),
            br(), br(),
            plotOutput("pi_theoretical_plot", height = "550px")
          ),

          tabPanel(
            "Sensitivity function",
            br(),
            helpText(strong("Paper Section 3.1, Figure 2."), " General ",
                     "Equivalence Theorem check on the D-LORD: the sensitivity ",
                     "function φ(d) must be ≤ 0 on [x_L, MTD], with equality at the ",
                     "support points (▲). Analytic, no run required."),
            downloadButton("dl_sensitivity_plot", "Download as PNG",
                           class = "btn-sm"),
            downloadButton("dl_sensitivity_pdf", "Download as PDF",
                           class = "btn-sm"),
            br(), br(),
            plotOutput("sensitivity_plot", height = "550px")
          ),

          tabPanel(
            "Robustness - design",
            br(),
            helpText("Analytic, no run required. ", strong("D-efficiency"),
                     " compares a design with the D-LORD that would have been ",
                     "built had the true θ been known. Above 1 means the ",
                     "design gains information only by dosing above the true ",
                     "MTD, so read it with the share of patients above it."),
            uiOutput("robust_card"),
            hr(),
            helpText("Profile: the design is the D-LORD at θ₀ (not the dose ",
                     "table); each panel moves one component of the truth."),
            sliderInput("robust_pct_max",
                        "Largest relative change in a θ component",
                        min = 0.1, max = 0.5, value = 0.3, step = 0.05),
            downloadButton("dl_deff_profile_plot", "Download as PNG",
                           class = "btn-sm"),
            downloadButton("dl_deff_profile_pdf", "Download as PDF",
                           class = "btn-sm"),
            br(), br(),
            plotOutput("deff_profile_plot", height = "620px")
          ),

          tabPanel(
            "CRM Simulation",
            br(),
            div(class = "subtabs", tabsetPanel(
              id = "sim_tabs",

              tabPanel(
                # "Acceptable", matching the figure's y axis. Finiteness is
                # only the first of the three tests, and naming it alone was
                # wrong on the FMLE arm, which is finite in every cell.
                "Pr(acceptable estimate)",
                br(),
                # No cap value named here: it is the Simulation tab's stability
                # limit and this text is built once at load, so it would go
                # stale the moment the user changed it. Nor does the figure
                # carry it — the subtitle that used to went away with
                # .existence_labels(), because a string long enough to state
                # the whole rule clips when the figure is scaled to the text
                # column. So point at the input instead of quoting a number.
                helpText(strong("Paper Section 3.2, Figure 3."), " Proportion of ",
                         "replicates that returned a finite estimate, were ",
                         "monotone, and had every |target| within the ",
                         strong("Stability limit"), " set on the Simulation ",
                         "tab. The same rule for both methods, and the same ",
                         "count — ", strong("N_Ascertained"), " — that every ",
                         "other tab and the report use."),
                downloadButton("dl_existence_plot", "Download as PNG",
                               class = "btn-sm"),
                downloadButton("dl_existence_pdf", "Download as PDF",
                               class = "btn-sm"),
                br(), br(),
                # No table under this figure: every bar is labelled with its own
                # value, so it repeated the plot line for line. The same counts
                # are on the MLE vs FMLE tab with their denominators.
                plotOutput("existence_plot", height = "480px")
              ),

              tabPanel(
                "RMSE - theta",
                br(),
                helpText(strong("Paper Section 3.2, Figure 4."), " RMSE1 = sqrt(tr M) ",
                         "and RMSE2 = (det M)^(1/8), M the empirical MSE matrix of ",
                         "theta-hat over ", .kept_word(), " replicates."),
                downloadButton("dl_rmse_theta_plot", "Download as PNG",
                               class = "btn-sm"),
                downloadButton("dl_rmse_theta_pdf", "Download as PDF",
                               class = "btn-sm"),
                br(), br(),
                # Taller than the other tabs: Figure 4's panels are fixed at
                # 2:1, so a short container makes ggplot shrink them and centre
                # the result inside white bands rather than filling the width.
                plotOutput("rmse_theta_plot", height = "900px")
              ),

              tabPanel(
                "RMSE - target doses",
                br(),
                helpText(strong("Paper Section 3.2, Figure 5."), " RMSE of the ",
                         "plug-in MED / OBD / MTD estimates against total sample ",
                         "size."),
                downloadButton("dl_rmse_targets_plot", "Download as PNG",
                               class = "btn-sm"),
                downloadButton("dl_rmse_targets_pdf", "Download as PDF",
                               class = "btn-sm"),
                br(), br(),
                # The container height is set in the server, not here: Figure
                # 5's panels are square, so a sweep (3 target rows) and a single
                # model (one row) want very different heights. A fixed tall box
                # left the single-model form floating in the middle of it, with
                # a screenful of white between the buttons and the plot.
                uiOutput("rmse_targets_plot_ui")
              ),

              # The summaries behind the three figures above, so they close the
              # group rather than trailing after the design comparison as they
              # did when every output tab was a sibling.
              tabPanel(
                "MLE vs FMLE",
                br(),
                helpText(strong("Paper Section 3.2."), " Summaries behind Figures ",
                         "3-5 (the paper puts these in its Supplementary Materials)."),
                h4("Operating characteristics"),
                helpText(strong("N_Ascertained / Pr_Ascertained"), " are per ",
                         "(method, n): the replicates that passed the ",
                         "acceptance rule. That is the Figure 3 quantity and ",
                         "also the denominator behind every Mean, Rel_Bias, SD ",
                         "and RMSE on the row — the rule rejects any replicate ",
                         "with a missing target, so all seven estimands share ",
                         "one count."),
                downloadButton("dl_oc_csv", "Download OC table (CSV)",
                               class = "btn-sm"),
                br(), br(),
                DTOutput("oc_table")
              )
            ))
          ),

          tabPanel(
            "CRM vs Uniform",
            br(),
            div(class = "subtabs", tabsetPanel(
              id = "designs_tabs",

              tabPanel(
                "Pr(acceptable) - designs",
                br(),
                helpText(strong("Paper Section 3.3, Figure 6."), " Probability of ",
                         "acceptable estimates, D-LORD vs Uniform design. Needs ",
                         strong("Run the Uniform design"), " on the Simulation ",
                         "tab; the paper uses FMLE only."),
                # One figure per method, each with its own buttons underneath —
                # built in the server, since which methods exist depends on the
                # run and on the "Show outputs for" radio. The "Method: ..."
                # heading above each is page text, deliberately not part of the
                # figure, so it does not travel into the exported file.
                uiOutput("existence_designs_plot_note"),
                uiOutput("existence_designs_blocks")
              ),

              tabPanel(
                "RMSE theta - designs",
                br(),
                helpText(strong("Paper Section 3.3, Figure 7."), " RMSE1 and RMSE2 ",
                         "of theta-hat, D-LORD vs Uniform design. Needs ",
                         strong("Also run the Uniform design"), " on the Simulation ",
                         "tab; the paper uses FMLE only."),
                # One figure per method, each with its own buttons — see the
                # Pr(acceptable) - designs tab.
                uiOutput("rmse_theta_designs_plot_note"),
                uiOutput("rmse_theta_designs_blocks")
              ),

              tabPanel(
                "RMSE targets - designs",
                br(),
                helpText(strong("Paper Section 3.3, Figure 8."), " RMSE of the ",
                         "plug-in MED / OBD / MTD estimates, D-LORD vs Uniform ",
                         "design. Needs ", strong("Also run the Uniform design"),
                         " on the Simulation tab; the paper uses FMLE only."),
                # One figure per method, each with its own buttons — see the
                # Pr(acceptable) - designs tab.
                uiOutput("rmse_targets_designs_plot_note"),
                uiOutput("rmse_targets_designs_blocks")
              )
            ))
          )
        ),

        # ---- No counterpart in Sections 1-3; see EXTRA_OUTPUTS in app.R ----
        if (isTRUE(EXTRA_OUTPUTS)) list(
          tabPanel(
            "Theta plots",
            br(),
            helpText(strong("Paper Section 3.2.")),
            downloadButton("dl_theta_plot", "Download as PNG",
                           class = "btn-sm"),
            downloadButton("dl_theta_pdf", "Download as PDF",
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
            downloadButton("dl_target_pdf", "Download as PDF",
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
                                    style = "margin-top: 25px;"),
                     downloadButton("dl_pi_pdf", "Download as PDF",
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
        ) else list()
      ))
    )
  )),
  tabPanel("Paper (Sections 5-7)", paperUI("paper"))
  )
)
