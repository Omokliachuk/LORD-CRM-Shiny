# =============================================================================
# shiny_const.R - defaults, model registry glue, small helpers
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
# Load order: AFTER dose_sim_v2.R (needs CR_MODELS, default_worker_cores),
# =============================================================================

# BEFORE shiny_ui.R (ui evaluates at load time and reads model_choices,
# default_theta and default_design).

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
  # notes appended to the .tex. Written as exact sixtieths rather than rounded
  # decimals, because the app converts rho to counts with round() and absorbs
  # the residual in the last element, so a coarsely rounded rho1 (e.g. 0.28)
  # yields (17, 22, 21) — neither the paper's split nor symmetric in rho2/rho3.
  data.frame(dose_mg = exp(lg), dose = lg, rho = c(16, 22, 22) / 60)
})
default_n_vals <- "30, 45, 60, 90"
default_model  <- "M1"

# ---------------------------------------------------------------------------
# Per-model designs for Model Comparison mode, one editable table each.
#
# The defaults ARE the paper's Figure 1 D-LORDs: solve_dlord() at default_theta
# on x_L = -1.20 with Gamma = 0.2, rounded to 4 dp (doses) and 6 dp (weights),
# with the rounding residual absorbed in the last weight so every design sums to
# exactly 1 and clears the RHO_TOL check without a Normalize click.
#
# They agree with Section 3.1 of the paper: all four are three-point designs
# sharing the lowest dose (-1.20, the lower bound of X) and the highest (4.38,
# the MTD — common because the toxicity sub-model is shared across M1-M4); only
# the middle dose and the allocation differ, and each middle dose sits to the
# LEFT of that model's own OBD.
#
# Hard-coded rather than solved at startup: four Nelder-Mead runs would delay
# the first paint by seconds, and these values are a fixed property of the
# paper's nominal theta, not of whatever theta the user later types. Press
# D-Optimal on a model's tab (or load a scenario) to move away from them.
default_designs_cmp <- local({
  mk <- function(lg, rho) data.frame(dose_mg = exp(lg), dose = lg, rho = rho)
  list(
    M1 = mk(c(-1.2000, 2.3240, 4.3817),
            c(0.284843, 0.357289, 0.357868)),
    M2 = mk(c(-1.2000, 1.7325, 4.3817),
            c(0.283272, 0.454146, 0.262582)),
    M3 = mk(c(-1.2000, 2.1605, 4.3817),
            c(0.289135, 0.378028, 0.332837)),
    M4 = mk(c(-1.2000, 0.9904, 4.3817),
            c(0.291313, 0.459285, 0.249402))
  )
})

# Parallel backend sizing. "Auto" (the 0 sentinel on the Simulation tab) is
# default_worker_cores() from dose_sim_v2.R — the LOGICAL core count — and both
# run_simulation() and .open_backend() call the same function, so the UI below
# reports exactly the cluster size that gets spawned. Auto and the input's
# upper bound are therefore the same number now; the input still accepts less,
# which is the lever for a machine with more threads than free memory.
N_CORES_LOGICAL <- max(1L, parallel::detectCores())
N_CORES_AUTO    <- default_worker_cores()

#' Worker count a given `n_cores` input resolves to (0 = auto), deferring to
#' default_worker_cores() so the progress bar never disagrees with what the
#' engines actually spawn.
resolve_worker_count <- function(n_cores) {
  if (is.null(n_cores) || is.na(n_cores) || n_cores == 0) default_worker_cores()
  else max(1L, as.integer(n_cores))
}

# Contingent-response efficacy models (toxicity link is always logistic).
# Labels are pulled from the engine's registry so UI and engine stay in sync.
#
# CMP_KEY is a fifth pseudo-model: "sweep all four links at once", reproducing
# the paper's Figures 1-5, each of which grids M1-M4. It is NOT a registry key,
# so resolve_model() must never see it (it would silently fall back to M1) —
# every call site guards with is_cmp() first.
CMP_KEY <- "COMPARE"
is_cmp  <- function(m) identical(m, CMP_KEY)

# The four real models, in registry order. Used wherever the app builds one
# thing per model (the Model Comparison dose tabs, their state fields, their
# scenario rows), so adding a fifth link to CR_MODELS carries through.
MODEL_KEYS <- names(CR_MODELS)
stopifnot(setequal(MODEL_KEYS, names(default_designs_cmp)))

model_choices <- c(
  setNames(
    names(CR_MODELS),
    vapply(names(CR_MODELS),
           function(k) paste0(k, ": ", CR_MODELS[[k]]$label), character(1))
  ),
  setNames(CMP_KEY, "Model Comparison (M1-M4)")
)


# Choices for the Truth panel. "SAME": the truth uses whichever efficacy link is
# being fitted, so only theta (and the advanced terms) differ.
true_model_choices <- c("Same as working model" = "SAME", head(model_choices, -1))
tox_link_choices   <- c("Logistic (as fitted)" = "logit", "Probit" = "probit",
                        "Complementary log-log" = "cloglog")

# Small null-coalescing helper (Shiny ships one but keep self-contained)
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# One dose editor: the handsontable, its four ρ buttons, and its status line.
#
# `sfx` is "" for the single-model editor and "_M1".."_M4" for the Model
# Comparison ones; every input/output id below is that base name plus the
# suffix, and shiny_server.R's register_design_editor() wires the matching set.
# Ids are the contract between the two files — change one and you must change
# the other.
#
# The prose explaining D-Optimal / Drop ρ = 0 deliberately lives ONCE in
# shiny_ui.R, outside this function: repeating it under all five editors would
# be five copies of the same paragraph in one sidebar.
design_editor_ui <- function(sfx) {
  id <- function(base) paste0(base, sfx)
  tagList(
    rHandsontableOutput(id("design_table")),
    br(),
    fluidRow(
      column(6, actionButton(id("normalize_rho"), "Normalize ρ (Σ→1)",
                             class = "btn-sm btn-block")),
      column(6, actionButton(id("equal_rho"), "Equal allocation",
                             class = "btn-sm btn-block"))
    ),
    fluidRow(
      column(6, actionButton(id("dopt_design"), "D-Optimal",
                             class = "btn-sm btn-block btn-info")),
      column(6, actionButton(id("drop_zero_rho"), "Drop ρ = 0",
                             class = "btn-sm btn-block"))
    ),
    br(),
    uiOutput(id("design_status"))
  )
}
