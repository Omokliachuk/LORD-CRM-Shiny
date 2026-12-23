# shiny_ui.R — the page: the link choices, four steps, one sub-tab per result
# =============================================================================
# Design is drawn from the choices at once. The other three steps show the
# shipped results for the chosen links (shiny_run.R).
# =============================================================================

# where the application that runs the simulations is kept
APP_FULL <- "https://github.com/Omokliachuk/LORD-CRM-Shiny"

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

# A figure's place is empty until its first picture arrives; say so. Later
# updates keep the old picture greyed out, so this shows at the start only.
APP_LOADING_CSS <- "
.shiny-image-output:empty::before {
  content: 'Loading the figure, please wait\\2026';
  display: block; padding: 60px 0; text-align: center; color: #555;
  background: #f5f5f5; border: 1px dashed #ccc; border-radius: 4px;
}
.shiny-image-output.recalculating:empty { opacity: 1; }
"

ui <- shiny::fluidPage(
  shiny::tags$head(shiny::tags$style(shiny::HTML(APP_LOADING_CSS))),
  shiny::titlePanel(
    "Locally Optimal Restricted Designs for Phase I-II Dose Finding"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::div(
        class = "alert alert-info",
        "View-only demo: results computed beforehand, 5,000 trials per",
        "scenario. To run your own model values, use the ",
        shiny::a("full application", href = APP_FULL, target = "_blank"), "."),
      shiny::strong("Working links"),
      .ui_pair(shiny::checkboxGroupInput("tox_link", "Toxicity links F",
                                         APP_TOX, APP_DEFAULTS$tox_link),
               shiny::checkboxGroupInput("eff", "Efficacy links G",
                                         APP_EFF, APP_DEFAULTS$eff)),
      shiny::helpText("Every ticked toxicity link is shown with every ticked",
                      "efficacy link."),
      shiny::hr(),
      shiny::strong("Misspecified model: the truth"),
      .ui_pair(shiny::selectInput("true_tox", "True toxicity link F",
                                  APP_TOX, APP_DEFAULTS$true_tox),
               shiny::selectInput("true_eff", "True efficacy link G",
                                  APP_TRUE_EFF, APP_DEFAULTS$true_eff)),
      shiny::hr(),
      shiny::strong("Fixed values"),
      shiny::tableOutput("fixed"),
      shiny::uiOutput("input_notes")),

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
                       paste("Neutrality, success and toxicity probabilities",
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
