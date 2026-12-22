# shiny_ui.R — the page: one set of inputs, four steps, one sub-tab per result
# =============================================================================
# Design is drawn from the inputs at once. The other three steps show the
# results computed for exactly the current inputs (shiny_run.R), or say that
# there are none yet. Every figure and every table has a sub-tab of its own.
# =============================================================================

.ui_pair <- function(a, b)
  shiny::fluidRow(shiny::column(6, a), shiny::column(6, b))

.ui_number <- function(id, label, step = NA)
  shiny::numericInput(id, label, APP_DEFAULTS[[id]], step = step)

# One line saying what a sub-tab shows
.ui_about <- function(text)
  shiny::p(class = "text-muted about", text)

# A sub-tab with its downloads and its picture
.ui_figure <- function(key, title, about)
  shiny::tabPanel(
    title, shiny::br(), .ui_about(about),
    shiny::downloadButton(paste0(key, "_png"), "PNG", class = "btn-sm"),
    shiny::downloadButton(paste0(key, "_pdf"), "PDF", class = "btn-sm"),
    shiny::imageOutput(key, height = "auto"))

# A sub-tab with one or more tables (the parts of one table), each with its
# downloads
.ui_table <- function(title, about, ...) {
  one <- function(key, caption = NULL)
    shiny::tagList(
      if (!is.null(caption)) shiny::h4(caption),
      shiny::downloadButton(paste0(key, "_csv"), "CSV", class = "btn-sm"),
      shiny::downloadButton(paste0(key, "_tex"), "LaTeX", class = "btn-sm"),
      shiny::div(style = "overflow-x:auto;", shiny::tableOutput(key)),
      shiny::br())
  parts <- list(...)
  shiny::tabPanel(title, shiny::br(), .ui_about(about),
    if (is.null(names(parts))) one(parts[[1]])
    else lapply(names(parts), function(k) one(k, parts[[k]])))
}

# A step: sub-tabs, one per figure or table
.ui_views <- function(id, ...) shiny::tabsetPanel(id = id, ...)

# A result step: what is missing, or its content
.ui_step <- function(title, part, ...)
  shiny::tabPanel(
    title, shiny::br(),
    shiny::uiOutput(paste0(part, "_status")),
    shiny::conditionalPanel(paste0("output.has_", part),
      shiny::uiOutput(paste0(part, "_note")),
      shiny::downloadButton(paste0(part, "_csv"), "All numbers (CSV)",
                            class = "btn-sm"),
      shiny::br(), shiny::br(),
      .ui_views(paste0(part, "_view"), ...)))

# The saved-results bar sits in the top-right corner, opposite the title. The
# select's own text is left-aligned, and its open list may be wider than the box
# and grows leftwards, so a long name still reads in full.
.ui_saved_css <- "
  #inputs > li > a { padding-left: 8px; padding-right: 8px; }
  #saved_bar .form-group { margin-bottom: 0; }
  #saved_bar .selectize-control { margin-bottom: 0; text-align: left; }
  #saved_bar .selectize-input { padding-right: 26px; }
  #saved_bar .selectize-dropdown {
    text-align: left; width: auto !important; min-width: 100%;
    right: 0; left: auto; }
  #saved_bar .selectize-dropdown .option { white-space: nowrap; }"

.ui_saved_bar <- function()
  shiny::div(
    id = "saved_bar", style = "text-align:right; padding-top:26px;",
    shiny::span(style = "font-weight:600; margin-right:6px; vertical-align:middle;",
                "Saved results"),
    shiny::div(style = "display:inline-block; vertical-align:middle; width:260px;",
               # "---" is a value, not "": selectize hides an empty-valued choice
               shiny::selectInput("saved_sel", label = NULL,
                                  choices = c("---" = "---"), width = "100%")),
    shiny::div(style = "display:inline-block; vertical-align:middle; margin-left:6px;",
               shiny::actionButton("saved_save", label = NULL, class = "btn-sm",
                                   icon = shiny::icon("floppy-disk"),
                                   title = "Save the results for these inputs"),
               shiny::actionButton("saved_refresh", label = NULL, class = "btn-sm",
                                   icon = shiny::icon("arrows-rotate"),
                                   title = "Look in the saved folder again")))

# Ctrl+Z and Ctrl+Y step through the inputs, also from inside a number field,
# where the browser would otherwise undo the typing alone
.ui_keys_js <- "
document.addEventListener('keydown', function(e) {
  if (!(e.ctrlKey || e.metaKey)) return;
  var k = e.key.toLowerCase();
  var undo = k === 'z' && !e.shiftKey;
  var redo = k === 'y' || (k === 'z' && e.shiftKey);
  if (!undo && !redo) return;
  e.preventDefault();
  e.stopPropagation();
  Shiny.setInputValue(undo ? 'undo_key' : 'redo_key', Date.now(),
                      {priority: 'event'});
}, true);
"

ui <- shiny::fluidPage(
  shiny::tags$head(shiny::tags$style(shiny::HTML(.ui_saved_css)),
                   shiny::tags$script(shiny::HTML(.ui_keys_js))),
  shiny::fluidRow(
    shiny::column(
      7, shiny::titlePanel(
        "Locally Optimal Restricted Designs for Phase I-II Dose Finding")),
    shiny::column(5, .ui_saved_bar())),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::tabsetPanel(
        id = "inputs",
        shiny::tabPanel(
          "Model values", shiny::br(),
          .ui_pair(shiny::checkboxGroupInput("tox_link", "Toxicity links F",
                                             APP_TOX, APP_DEFAULTS$tox_link),
                   shiny::checkboxGroupInput("eff", "Efficacy links G",
                                             APP_EFF, APP_DEFAULTS$eff)),
          shiny::helpText("Every ticked toxicity link is run with every ticked",
                          "efficacy link."),
          .ui_pair(.ui_number("theta1", "\u03b81, efficacy intercept", 0.1),
                   .ui_number("theta2", "\u03b82, efficacy slope", 0.1)),
          .ui_pair(.ui_number("theta3", "\u03b83, toxicity intercept", 0.1),
                   .ui_number("theta4", "\u03b84, toxicity slope", 0.1)),
          .ui_pair(.ui_number("Gamma", "\u0393, toxicity limit", 0.05),
                   .ui_number("Delta", "\u0394, neutrality limit", 0.05)),
          .ui_pair(.ui_number("x_L", "Lowest log-dose", 0.1),
                   .ui_number("x_U", "Highest log-dose", 0.1))),
        shiny::tabPanel(
          "True assumptions", shiny::br(),
          shiny::strong("Misspecified parameters"),
          shiny::textInput("deltas", "\u03b4 for D-efficiency",
                           APP_DEFAULTS$deltas),
          .ui_number("delta_sim", "\u03b4 for simulated trials", 0.05),
          shiny::hr(),
          shiny::strong("Misspecified model"),
          .ui_pair(shiny::selectInput("true_tox", "True toxicity link F",
                                      APP_TOX, APP_DEFAULTS$true_tox),
                   shiny::selectInput("true_eff", "True efficacy link G",
                                      APP_TRUE_EFF, APP_DEFAULTS$true_eff))),
        shiny::tabPanel(
          "Simulation", shiny::br(),
          shiny::textInput("n_acc", "Sample sizes", APP_DEFAULTS$n_acc),
          .ui_number("n_par", "Sample size, misspecified parameters"),
          shiny::textInput("n_mod", "Sample sizes, misspecified model",
                           APP_DEFAULTS$n_mod),
          .ui_number("nsim", "Trials per scenario", 100),
          .ui_pair(.ui_number("seed", "Random seed"),
                   shiny::numericInput("cores", "CPU cores",
                     max(1L, parallel::detectCores() - 2L, na.rm = TRUE),
                     min = 1)))),
      shiny::hr(),
      shiny::uiOutput("input_notes"),
      shiny::actionButton("run", "Run", class = "btn-primary"),
      shiny::actionButton("stop", "Stop"),
      shiny::div(
        style = "display:inline-block; float:right;",
        shiny::actionButton("undo", label = NULL, icon = shiny::icon("rotate-left"),
                            title = "Undo (Ctrl+Z)"),
        shiny::actionButton("redo", label = NULL, icon = shiny::icon("rotate-right"),
                            title = "Redo (Ctrl+Y)")),
      shiny::br(), shiny::br(),
      shiny::uiOutput("run_status"),
      shiny::strong("App log"),
      shiny::uiOutput("app_log", style = paste(
        "max-height:190px; overflow-y:auto; font-size:85%;",
        "border:1px solid #ddd; border-radius:4px; background:#fff;",
        "padding:4px 8px;"))),

    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        id = "step",
        shiny::tabPanel(
          "Design", shiny::br(),
          .ui_views(
            "design_view",
            .ui_figure("fig1",
                       "Probability curves, design doses and target doses",
                       paste("Neutrality, efficacy and toxicity probabilities",
                             "under each efficacy model at the model values.",
                             "Bars are the dose levels of the design, with",
                             "their allocation proportions; dotted lines mark",
                             "the target doses MED, OBD and MTD.")),
            .ui_figure("fig2", "Sensitivity functions",
                       paste("Sensitivity function of each design. It is zero",
                             "at the design points and not above zero",
                             "elsewhere, which is what makes the design",
                             "D-optimal in the dose range.")))),

        .ui_step(
          "Accuracy", "s5",
          .ui_figure("fig3", "Probability of an acceptable estimate",
                     paste("Share of simulated trials with an acceptable",
                           "estimate: both slopes positive and the estimated",
                           "MED, OBD and MTD inside the acceptance window.",
                           "Maximum likelihood (MLE) against penalised",
                           "likelihood (FMLE).")),
          .ui_figure("fig4", "Error of the parameter estimates",
                     paste("RMSE1 is the root of the total mean squared error",
                           "of the four parameters; RMSE2 is the square root",
                           "of the geometric mean of the eigenvalues of the",
                           "mean squared error matrix. Accepted trials only.")),
          .ui_figure("fig5", "Error of the estimated target doses",
                     paste("Root mean squared error of the estimated MED, OBD",
                           "and MTD, in log-dose, over accepted trials."))),

        .ui_step(
          "Misspecified parameters", "s61",
          .ui_table("True parameter sets",
                    paste("The true values differ from the model values by a",
                          "fraction \u03b4 of each parameter (\u03b4 for",
                          "simulated trials). For each",
                          "set (signs show the direction of the change in",
                          "\u03b81 to \u03b84): the MTD, the D-efficiency of",
                          "the design built at the model values under each",
                          "efficacy model, and its safety under the true",
                          "values."), "table2"),
          .ui_figure("fig6", "D-efficiency of the design",
                     paste("D-efficiency, relative to the design built at the",
                           "true values, of the design built at the model",
                           "values and of a uniform design on five doses, for",
                           "each true parameter set and each size \u03b4 of",
                           "the difference.")),
          .ui_figure("fig7", "Error of the estimated target doses",
                     paste("Root mean squared error of the estimated MED, OBD",
                           "and MTD for each true parameter set, with the",
                           "design built at the true values (oracle), at the",
                           "model values (nominal) and the uniform design."))),

        .ui_step(
          "Misspecified model", "s62",
          .ui_table("Models, target doses and designs",
                    paste("The truth has the links chosen under True",
                          "assumptions, and there is one working model per",
                          "ticked pair (named toxicity/efficacy), at the same",
                          "model values. Their target doses, and the designs",
                          "each leads to, evaluated under the truth."),
                    table3a = "Models and their target doses",
                    table3b = "Designs evaluated under the true model"),
          .ui_figure("fig8", "Relative efficiency for the OBD",
                     paste("Efficiency for the OBD relative to the oracle",
                           "design (the one built under the true model):",
                           "(RMSE oracle / RMSE)\u00b2. Misspecified design",
                           "only, and misspecified design and analysis.")),
          .ui_table("Simulated trials",
                    paste("Trials simulated under the true model, by sample",
                          "size and scheme: the oracle, and the design and",
                          "the analysis each misspecified or both. RE is the",
                          "efficiency relative to the oracle."), "table4"))))))
