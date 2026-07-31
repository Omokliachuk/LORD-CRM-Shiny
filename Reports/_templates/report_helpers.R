# =============================================================================
# report_helpers.R - table builders shared by both report templates
# =============================================================================
# Sourced from the setup chunk of report_single.Rmd and report_compare.Rmd.
# A plain .R file rather than a third child .Rmd because these are functions,
# not prose: a child document would have to be included at a point in the text,
# and would emit a stray blank line there.
#
# Nothing here reads anything but its arguments, so the templates' contract
# ("read report_data and nothing else") still holds.
# =============================================================================

#' Caption for the existence table under Figure 3
#'
#' The table carries two count pairs and which one is headed N_Exists follows
#' EXISTENCE_LOOSE (see existence_table_labels() in dose_sim_v2.R), so the
#' caption has to say which is which or the extra pair reads as noise. It used
#' to say "usable estimate", a word that belonged to a third rule the app no
#' longer offers by default.
#'
#' @param loose report_data$meta$existence_loose. Passed in rather than read
#'   from the payload, so this file keeps its "reads nothing but its arguments"
#'   contract.
#' @param by Extra grouping to name before "method", e.g. "model, " in the
#'   comparison template. Empty in the single-model one.
exist_caption <- function(loose, by = "") {
  loose <- isTRUE(loose)
  paste0(
    "Replicates yielding an estimate, by ", by, "method and total sample size. ",
    "N_EXISTS is the count Figure 3 plots",
    if (loose)
      paste(" — an estimate came back and is biologically admissible.",
            "N_SCREENED is the subset that also passed the target-dose",
            "screening, and is what every Mean, SD and RMSE is computed over.")
    else
      paste(" — the paper's rule, including the target-dose screening for MLE.",
            "N_UNSCREENED is the same count before that screening, so the gap",
            "between the two columns is what the screening removed."),
    " Neither is N_ASCERTAINED in the operating-characteristics table, which is",
    " per estimand."
  )
}

# The statistics that make up the row block under each sample size, in the
# order they are printed. Names are the display labels; values are the columns
# of the frame compute_oc() returns.
OC_STATS <- c(
  N_EXISTS       = "N_Exists",
  PR_EXIST       = "Pr_Exists",
  N_ASCERTAINED  = "N_Ascertained",
  MEAN           = "Mean",
  SD             = "SD",
  REL_BIAS       = "Rel_Bias",
  RMSE           = "RMSE"
)

# Column order: target doses first, then the parameter vector. Fixed, so the
# table's width does not depend on the run - which is the point of pivoting it
# this way round. compute_oc() calls the minimum effective dose "MinED"; every
# user-facing surface calls it MED.
OC_PARAMS <- c(MinED = "MED", MTD = "MTD", OBD = "OBD",
               theta1 = "θ₁", theta2 = "θ₂",
               theta3 = "θ₃", theta4 = "θ₄")

#' Format one cell: counts as integers, everything else to `dp` decimals.
#'
#' N_EXISTS and N_ASCERTAINED are replicate counts and reading "177.0000" for
#' them is noise; the rest are estimates and need the precision.
.oc_cell <- function(value, stat, dp = 4) {
  if (length(value) == 0 || !is.finite(value)) return("&ndash;")
  if (stat %in% c("N_EXISTS", "N_ASCERTAINED")) return(format(round(value)))
  if (stat == "PR_EXIST") return(sprintf("%.3f", value))
  formatC(value, format = "f", digits = dp)
}

#' Operating characteristics as a clinical-study-report table.
#'
#' Rows nest METHOD > SAMPLE SIZE > STATISTIC (and MODEL above all three in a
#' sweep); columns are the seven estimands. That orientation is deliberate:
#' the estimand set is FIXED at three target doses plus a four-parameter theta,
#' so the table can never outgrow the page width, whereas the long form used
#' before grew a row per (method, n, parameter) and ran to ten pages in a
#' four-model sweep.
#'
#' Emitted as raw HTML rather than through knitr::kable() because the indented
#' label column and the row-group banding have no expression in a markdown
#' pipe table.
#'
#' @param oc      data.frame from compute_oc(), optionally with a `model` column
#' @param caption table caption
#' @param dp      decimals for the non-count statistics
#' @return a length-1 character vector of HTML; cat() it from an asis chunk
oc_table_html <- function(oc, caption = NULL, dp = 4) {
  if (is.null(oc) || nrow(oc) == 0) return("")

  params <- OC_PARAMS[names(OC_PARAMS) %in% oc$parameter]
  has_model <- "model" %in% names(oc) && length(unique(oc$model)) > 1

  esc <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x))
  row_html <- function(label, indent, cells = NULL, cls = "") {
    td <- if (is.null(cells)) {
      sprintf('<td class="oc-num" colspan="%d"></td>', length(params))
    } else {
      paste0(sprintf('<td class="oc-num">%s</td>', cells), collapse = "")
    }
    sprintf('<tr class="%s"><th class="oc-lab oc-i%d">%s</th>%s</tr>',
            cls, indent, esc(label), td)
  }

  # Ordered so the printed table reads down the page in the same order the
  # run was executed: model, then method, then ascending sample size.
  models  <- if (has_model) unique(oc$model) else NA_character_
  out <- character(0)
  for (mdl in models) {
    d_m <- if (has_model) oc[oc$model == mdl, , drop = FALSE] else oc
    if (has_model) out <- c(out, row_html(mdl, 0, cls = "oc-group"))
    for (meth in unique(d_m$method)) {
      d_meth <- d_m[d_m$method == meth, , drop = FALSE]
      out <- c(out, row_html(meth, if (has_model) 1 else 0, cls = "oc-group"))
      for (nn in sort(unique(d_meth$n))) {
        d_n <- d_meth[d_meth$n == nn, , drop = FALSE]
        out <- c(out, row_html(paste0("N=", nn),
                               if (has_model) 2 else 1, cls = "oc-sub"))
        for (i in seq_along(OC_STATS)) {
          stat <- names(OC_STATS)[i]
          col  <- OC_STATS[[i]]
          cells <- vapply(names(params), function(p) {
            v <- d_n[[col]][d_n$parameter == p]
            .oc_cell(v, stat, dp)
          }, character(1))
          out <- c(out, row_html(stat, if (has_model) 3 else 2, cells))
        }
      }
    }
  }

  head <- paste0(
    '<tr><th class="oc-lab">METHOD<br><span class="oc-i1">SAMPLE SIZE</span>',
    '<br><span class="oc-i2">STATISTIC</span></th>',
    paste0(sprintf('<th class="oc-num">%s</th>', unname(params)),
           collapse = ""), "</tr>")

  paste0(
    if (!is.null(caption)) sprintf('<p class="oc-caption">%s</p>', esc(caption)) else "",
    '<table class="oc"><thead>', head, '</thead><tbody>',
    paste0(out, collapse = ""), '</tbody></table>')
}
