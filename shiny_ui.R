# shiny_ui.R — the page: one set of inputs, four steps
# =============================================================================
# Design is drawn from the inputs at once. The other three steps show the
# results computed for exactly the current inputs (shiny_run.R), or say that
# there are none yet.
# =============================================================================

.ui_pair <- function(a, b)
  shiny::fluidRow(shiny::column(6, a), shiny::column(6, b))

.ui_number <- function(id, label, step = NA)
  shiny::numericInput(id, label, APP_DEFAULTS[[id]], step = step)

# A heading with its downloads and its picture
.ui_figure <- function(key, title)
  shiny::tagList(
    shiny::h4(title),
    shiny::downloadButton(paste0(key, "_png"), "PNG", class = "btn-sm"),
    shiny::downloadButton(paste0(key, "_pdf"), "PDF", class = "btn-sm"),
    shiny::imageOutput(key, height = "auto"),
    shiny::br())

.ui_table <- function(key, title)
  shiny::tagList(
    shiny::h4(title),
    shiny::downloadButton(paste0(key, "_csv"), "CSV", class = "btn-sm"),
    shiny::downloadButton(paste0(key, "_tex"), "LaTeX", class = "btn-sm"),
    shiny::div(style = "overflow-x:auto;", shiny::tableOutput(key)),
    shiny::br())

# A result step: what is missing, or its content
.ui_step <- function(title, part, ...)
  shiny::tabPanel(
    title, shiny::br(),
    shiny::uiOutput(paste0(part, "_status")),
    shiny::conditionalPanel(paste0("output.has_", part),
      shiny::uiOutput(paste0(part, "_note")), ...))

ui <- shiny::fluidPage(
  shiny::titlePanel(
    "Locally Optimal Restricted Designs for Phase I-II Dose Finding"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::h4("Model values"),
      .ui_pair(.ui_number("theta1", "\u03b81, efficacy intercept", 0.1),
               .ui_number("theta2", "\u03b82, efficacy slope", 0.1)),
      .ui_pair(.ui_number("theta3", "\u03b83, toxicity intercept", 0.1),
               .ui_number("theta4", "\u03b84, toxicity slope", 0.1)),
      .ui_pair(.ui_number("Gamma", "\u0393, toxicity limit", 0.05),
               .ui_number("Delta", "\u0394, neutrality limit", 0.05)),
      .ui_pair(.ui_number("x_L", "Lowest log-dose", 0.1),
               .ui_number("x_U", "Highest log-dose", 0.1)),
      shiny::hr(),
      shiny::h4("Simulation"),
      shiny::textInput("n_acc", "Sample sizes", APP_DEFAULTS$n_acc),
      .ui_number("n_par", "Sample size, misspecified parameters"),
      shiny::textInput("n_mod", "Sample sizes, misspecified model",
                       APP_DEFAULTS$n_mod),
      .ui_number("nsim", "Trials per scenario", 100),
      .ui_pair(.ui_number("seed", "Random seed"),
               shiny::numericInput("cores", "CPU cores",
                 max(1L, parallel::detectCores() - 2L, na.rm = TRUE), min = 1)),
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
          .ui_figure("fig1",
                     "Probability curves, design doses and target doses"),
          .ui_figure("fig2", "Sensitivity functions")),

        .ui_step(
          "Accuracy", "s5",
          .ui_figure("fig3", "Probability of an acceptable estimate"),
          .ui_figure("fig4", "Error of the parameter estimates (RMSE)"),
          .ui_figure("fig5", "Error of the estimated target doses (RMSE)"),
          shiny::downloadButton("s5_csv", "All numbers (CSV)",
                                class = "btn-sm")),

        .ui_step(
          "Misspecified parameters", "s61",
          .ui_table("table2",
                    "True parameter sets: design efficiency and safety"),
          .ui_figure("fig6", "D-efficiency of the design"),
          .ui_figure("fig7", "Error of the estimated target doses (RMSE)"),
          shiny::downloadButton("s61_csv", "All numbers (CSV)",
                                class = "btn-sm")),

        .ui_step(
          "Misspecified model", "s62",
          .ui_table("table3a", "Models and their target doses"),
          .ui_table("table3b", "Designs evaluated under the true model"),
          .ui_figure("fig8", "Relative efficiency for the OBD"),
          .ui_table("table4", "Simulated trials"),
          shiny::downloadButton("s62_csv", "All numbers (CSV)",
                                class = "btn-sm"))))))
