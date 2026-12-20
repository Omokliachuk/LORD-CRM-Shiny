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

# A sub-tab with its downloads and its picture
.ui_figure <- function(key, title)
  shiny::tabPanel(
    title, shiny::br(),
    shiny::downloadButton(paste0(key, "_png"), "PNG", class = "btn-sm"),
    shiny::downloadButton(paste0(key, "_pdf"), "PDF", class = "btn-sm"),
    shiny::imageOutput(key, height = "auto"))

# A sub-tab with one or more tables (the parts of one table), each with its
# downloads
.ui_table <- function(title, ...) {
  one <- function(key, caption = NULL)
    shiny::tagList(
      if (!is.null(caption)) shiny::h4(caption),
      shiny::downloadButton(paste0(key, "_csv"), "CSV", class = "btn-sm"),
      shiny::downloadButton(paste0(key, "_tex"), "LaTeX", class = "btn-sm"),
      shiny::div(style = "overflow-x:auto;", shiny::tableOutput(key)),
      shiny::br())
  parts <- list(...)
  shiny::tabPanel(title, shiny::br(),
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

ui <- shiny::fluidPage(
  shiny::titlePanel(
    "Locally Optimal Restricted Designs for Phase I-II Dose Finding"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::tabsetPanel(
        id = "inputs",
        shiny::tabPanel(
          "Model values", shiny::br(),
          .ui_pair(.ui_number("theta1", "\u03b81, efficacy intercept", 0.1),
                   .ui_number("theta2", "\u03b82, efficacy slope", 0.1)),
          .ui_pair(.ui_number("theta3", "\u03b83, toxicity intercept", 0.1),
                   .ui_number("theta4", "\u03b84, toxicity slope", 0.1)),
          .ui_pair(.ui_number("Gamma", "\u0393, toxicity limit", 0.05),
                   .ui_number("Delta", "\u0394, neutrality limit", 0.05)),
          .ui_pair(.ui_number("x_L", "Lowest log-dose", 0.1),
                   .ui_number("x_U", "Highest log-dose", 0.1))),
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
      shiny::actionButton("run", "Run", class = "btn-primary"),
      shiny::actionButton("stop", "Stop"),
      shiny::br(), shiny::br(),
      shiny::uiOutput("run_status")),

    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        id = "step",
        shiny::tabPanel(
          "Design", shiny::br(),
          .ui_views(
            "design_view",
            .ui_figure("fig1",
                       "Probability curves, design doses and target doses"),
            .ui_figure("fig2", "Sensitivity functions"))),

        .ui_step(
          "Accuracy", "s5",
          .ui_figure("fig3", "Probability of an acceptable estimate"),
          .ui_figure("fig4", "Error of the parameter estimates"),
          .ui_figure("fig5", "Error of the estimated target doses")),

        .ui_step(
          "Misspecified parameters", "s61",
          .ui_table("True parameter sets", "table2"),
          .ui_figure("fig6", "D-efficiency of the design"),
          .ui_figure("fig7", "Error of the estimated target doses")),

        .ui_step(
          "Misspecified model", "s62",
          .ui_table("Models, target doses and designs",
                    table3a = "Models and their target doses",
                    table3b = "Designs evaluated under the true model"),
          .ui_figure("fig8", "Relative efficiency for the OBD"),
          .ui_table("Simulated trials", "table4"))))))
