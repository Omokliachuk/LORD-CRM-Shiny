# =============================================================================
# shiny_server.R - the server function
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
# Load order: any time before shinyApp(). This is only a function
# =============================================================================

# DEFINITION - nothing inside runs until Shiny calls it - so input/output/
# session scoping is unaffected by living in its own file.

# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # ---- Reactive: editable design tables ----
  # design_rv holds the single-model design. Its widget, its four rho buttons and
  # its status line are wired by register_design_editor() below, which also wires
  # the four Model Comparison tables — see the comment on that function for how
  # the render/redraw split avoids the "input animation" feedback cycle.
  design_rv <- reactiveVal(default_design)

  # Model Comparison mode edits FOUR designs, one per contingent response model,
  # because the paper simulates each link on its own D-LORD and those designs
  # differ. Kept entirely separate from design_rv: single-model mode is unchanged
  # and switching modes never disturbs the other side's table.
  #
  # A named list of reactiveVals rather than one reactiveVal holding a list, so
  # editing M2 does not invalidate M1's renderer — with a single container every
  # keystroke in one table would redraw all four.
  design_cmp_rv <- setNames(
    lapply(MODEL_KEYS, function(k) reactiveVal(default_designs_cmp[[k]])),
    MODEL_KEYS)

  # State-field name for a design, and the reactiveVal behind it. "" is the
  # single-model editor; "_M1".."_M4" are the comparison ones. These two are the
  # single mapping from a UI suffix to everything else (history field, scenario
  # rows, the run's designs), so a new editor needs no other change here.
  design_field <- function(sfx) paste0(".design", sfx)
  design_slot  <- function(sfx) if (nzchar(sfx)) design_cmp_rv[[sub("^_", "", sfx)]]
                                else             design_rv
  DESIGN_SFX <- c("", paste0("_", MODEL_KEYS))

  # The single-model editor's suffix is the EMPTY string, and `list[[""]]` never
  # matches a name — R treats "" as "no name", so an empty-string key silently
  # returns NULL. Anything keyed by suffix goes through this instead.
  sfx_key <- function(sfx) if (nzchar(sfx)) sfx else "single"
  DESIGN_KEYS <- vapply(DESIGN_SFX, sfx_key, character(1), USE.NAMES = FALSE)

  # Set by the rho buttons so the UI history records their whole-column rewrite
  # as ONE undo step instead of one per cell (see the history section below,
  # where it is read and cleared). One global flag, not one per editor: only one
  # button can be pressed at a time.
  hist_atomic <- reactiveVal(FALSE)

  # Redraw and debounce counters, ONE PER EDITOR. A button on M2's tab must not
  # redraw M1's widget: a redraw re-emits that table's input, so a shared counter
  # would fire four spurious edit events per click — wasted work, and four more
  # chances at the render/edit feedback loop described below.
  table_redraw <- setNames(lapply(DESIGN_KEYS, function(s) reactiveVal(0)),
                           DESIGN_KEYS)

  # Rapid-fire edits (e.g. adding several new dose rows back-to-back, or typing
  # into a new row's Dose cell before the previous row's derived Log Dose has
  # round-tripped) each want a redraw to display the derived value. Redrawing
  # the widget before the browser has settled on the last one lets the two
  # overlap, which can desync row indices and drive rhandsontable into a
  # render/edit feedback loop that hangs the tab. design_sync_tick coalesces a
  # fast burst into a single redraw once the user pauses; the design reactiveVal
  # itself (and every reactive downstream of it — plots, status, history) still
  # updates on every keystroke, so only the visual widget refresh is delayed.
  design_sync_tick <- setNames(lapply(DESIGN_KEYS, function(s) reactiveVal(0)),
                               DESIGN_KEYS)

  # Push every table back out to the browser — used by a history restore and a
  # scenario load, which rewrite all five at once.
  redraw_all <- function() {
    for (k in DESIGN_KEYS) table_redraw[[k]](isolate(table_redraw[[k]]()) + 1)
  }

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

  # ---------------------------------------------------------------------------
  # One dose editor: the table renderer, the Dose/Log-Dose sync, and the four
  # rho buttons. Called once per suffix in DESIGN_SFX — "" for the single-model
  # editor, "_M1".."_M4" for the Model Comparison ones — against the ids that
  # design_editor_ui() in shiny_const.R lays out.
  #
  # `model_key` is NULL for the single-model editor, which takes its model from
  # the CR Model tab, and the fixed model for a comparison editor, which is
  # pinned to its own tab regardless of what cr_model says.
  # ---------------------------------------------------------------------------
  register_design_editor <- function(sfx, model_key) {
    force(sfx); force(model_key)
    id     <- function(base) paste0(base, sfx)
    rv     <- design_slot(sfx)
    redraw <- table_redraw[[sfx_key(sfx)]]
    tick   <- design_sync_tick[[sfx_key(sfx)]]

    # Display headers differ from the internal names (see DESIGN_COLS).
    # hot_to_r() hands back a frame named by colHeaders, so the observer renames
    # on the way in — that keeps `dose`/`rho` as the names the rest of the
    # server reads.
    #
    # The render depends on `redraw` and reads rv() via isolate(), so a user
    # cell edit updates rv (feeding the live plots) WITHOUT re-rendering the
    # widget. Re-rendering on every edit would reset the cursor and re-emit the
    # table input, creating an endless render/emit cycle.
    output[[id("design_table")]] <- renderRHandsontable({
      redraw()                           # only external redraws re-run this
      rhandsontable(isolate(rv()), rowHeaders = NULL,
                    colHeaders = DESIGN_COLS) |>
        hot_col("Dose",     format = "0.000") |>
        hot_col("Log Dose", format = "0.000") |>
        hot_col("ρ",        format = "0.000") |>
        hot_context_menu(allowRowEdit = TRUE, allowColEdit = FALSE)
    })

    # Keep Dose and Log Dose in sync: whichever the user edited regenerates the
    # other. Only a real change triggers the redraw that shows the derived
    # value — a rho edit or a plain echo leaves the widget alone, so the cursor
    # survives. The redraw re-emits the table, but that pass finds nothing
    # changed and stops.
    #
    # Deliberately ROW-LOCAL and stateless: each row is reconciled against
    # ITSELF (does dose == log(dose_mg)?), not against a diff of `new` vs the
    # last rv() snapshot. The redraw that shows a derived value is debounced, so
    # the browser's own copy of an already-synced row can lag the server's by up
    # to a second — a positional new-vs-old diff misreads that lag as a fresh
    # edit and can overwrite the wrong column (observed: pasting a run of values
    # down the Dose column left every other row blank or carrying a stale rho,
    # because a later paste-generated event compared itself against a server
    # snapshot the browser hadn't caught up to yet). Checking each row against
    # itself is immune to how many stale or overlapping snapshots arrive
    # meanwhile, and handles row insert/delete/paste uniformly — no separate
    # nrow-mismatch branch needed.
    observeEvent(input[[id("design_table")]], {
      new <- hot_to_r(input[[id("design_table")]])
      if (is.null(new) || ncol(new) != 3) return(invisible(NULL))
      names(new) <- names(default_design)
      old <- rv()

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

      rv(new)
      if (derived) {
        # One user edit touches two cells; collapse it to a single undo step.
        hist_atomic(TRUE)
        tick(tick() + 1)
      }
    })

    # Debounced redraw for the observer above (see design_sync_tick). Waits a
    # full second of no further edits before redrawing — long enough that a fast
    # typist or a burst of new-row insertions never overlaps a redraw with a
    # live edit.
    sync_debounced <- debounce(reactive(tick()), 1000)
    observeEvent(sync_debounced(), {
      redraw(isolate(redraw()) + 1)
    }, ignoreInit = TRUE)

    # Normalize rho to sum to 1 (blank/non-finite weights treated as 0; if all
    # zero, fall back to equal allocation). Forces a redraw to show the result.
    observeEvent(input[[id("normalize_rho")]], {
      hist_atomic(TRUE)
      df <- rv()
      r  <- df$rho; r[!is.finite(r)] <- 0
      s  <- sum(r)
      df$rho <- if (s > 0) r / s else rep(1 / nrow(df), nrow(df))
      rv(df)
      redraw(redraw() + 1)
    })

    # Equal allocation: rho = 1/n for every dose.
    observeEvent(input[[id("equal_rho")]], {
      hist_atomic(TRUE)
      df <- rv()
      n  <- nrow(df)
      if (n > 0) {
        df$rho <- rep(1 / n, n)
        rv(df)
        redraw(redraw() + 1)
      }
    })

    # Drop rho = 0: delete unallocated rows, leaving the design's support. The
    # companion to D-Optimal, which zeroes the candidate rungs it does not want
    # rather than removing them.
    #
    # "Zero" means what the table SHOWS as 0.000, so the tolerance is half a
    # unit in the last displayed place — the solver returns ~1e-9, never an
    # exact 0. A blank rho counts as zero too, matching normalize_rho(), which
    # already treats non-finite weights as 0.
    #
    # Deliberately does NOT renormalize: unnormalized weights are a legitimate
    # intermediate state here, and silently rescaling them would destroy a
    # half-finished entry. design_status flags the sum, and Normalize is one
    # click.
    observeEvent(input[[id("drop_zero_rho")]], {
      df   <- rv()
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
      rv(kept)
      redraw(redraw() + 1)
      showNotification(sprintf("Dropped %d dose(s) with ρ = 0; %d remain.",
                               sum(drop), sum(!drop)), duration = 5)
    })

    # D-Optimal: optimize the ALLOCATION rho at the doses currently in the
    # table, leaving the doses untouched. This is D-LORD restricted to the
    # entered dose set — the discrete-support problem, which is what the paper's
    # D-LORD(X, MTD') is. Enter the paper's nine-dose ladder and the solver
    # zeroes the rungs it does not want; enter three doses and it just weights
    # them.
    #
    # Deliberately NOT solve_dlord(): that optimizes the dose LOCATIONS over the
    # continuous interval and would replace 2.02 (= ln 7.5 mg, a real dose) with
    # 2.324, silently switching design space. See GET.md section 6.
    #
    # Only rho changes, but every row's rho changes at once, so it is one undo
    # step — same treatment as the two buttons above.
    observeEvent(input[[id("dopt_design")]], {
      theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
      Gamma <- input$Gamma %||% 0.2
      # A comparison editor is pinned to its own model; the single-model editor
      # follows the CR Model tab. resolve_model() would silently fall back to M1
      # on the CMP_KEY pseudo-model, so never let that value through.
      model <- model_key %||% (input$cr_model %||% "M1")
      if (is_cmp(model)) model <- MODEL_KEYS[1]
      if (length(theta) != 4 || anyNA(theta)) {
        showNotification("Set all four theta values first.", type = "error")
        return(invisible(NULL))
      }
      df <- rv()
      ok <- is.finite(df$dose)
      x  <- df$dose[ok]
      if (length(x) < 2 || anyDuplicated(x) > 0) {
        showNotification("Need at least 2 distinct finite log-doses.",
                         type = "error")
        return(invisible(NULL))
      }

      # Softmax parametrization (last weight as reference) keeps rho > 0 and
      # summing to 1 under an unconstrained optimizer, exactly as solve_dlord
      # does.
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
      rv(df)
      redraw(redraw() + 1)

      # The LORD is "restricted" to doses at or below the MTD; say so if the
      # entered set breaks that, rather than silently returning a design that is
      # optimal but not a LORD.
      mtd  <- (log(Gamma / (1 - Gamma)) - theta[3]) / theta[4]
      over <- if (is.finite(mtd)) sum(x > mtd) else 0L
      msg  <- sprintf("%sD-optimal allocation at the entered doses: %s",
                      if (nzchar(sfx)) paste0(model, ": ") else "",
                      paste(sprintf("%.3f", r), collapse = ", "))
      if (over > 0) {
        msg <- paste0(msg, sprintf("  |  NOTE: %d dose(s) exceed the MTD (%.2f), ",
                                   over, mtd),
                      "so this is not a restricted design.")
      }
      showNotification(msg, duration = 10)
    })

    # ---- Design status indicator ----
    output[[id("design_status")]] <- renderUI({
      df  <- rv()
      s   <- sum(df$rho[is.finite(df$dose)], na.rm = TRUE)
      msg <- sprintf("Sum of rho = %.4f", s)
      if (abs(s - 1) > RHO_TOL) {
        div(style = "color: #c0392b;", strong("⚠ ", msg,
                                              " (click 'Normalize ρ')"))
      } else {
        div(style = "color: #27ae60;", strong("✓ ", msg))
      }
    })
  }

  for (.s in DESIGN_SFX) {
    register_design_editor(.s, if (nzchar(.s)) sub("^_", "", .s) else NULL)
  }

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
                    "N_sim", "stability_lim", "seed", "n_cores", "uniform_k")
  HIST_TEXT    <- "n_vals"
  HIST_SELECT  <- "cr_model"
  HIST_CHKGRP  <- "method"
  HIST_CHECK   <- "run_uniform"
  # `band_range` lives on the "π curves - empirical" tab, which EXTRA_OUTPUTS
  # removes from the UI entirely. With no widget there is no input to read, so
  # tracking it would snapshot NULL on every undo entry and write an empty
  # scenario row. Drop it from the tracked set instead — SCEN_SPEC below is
  # filtered to match, so the two stay in step.
  HIST_SLIDER  <- if (isTRUE(EXTRA_OUTPUTS)) "band_range" else character(0)
  HIST_INPUTS  <- c(HIST_NUMERIC, HIST_TEXT, HIST_SELECT, HIST_CHKGRP,
                    HIST_CHECK, HIST_SLIDER)
  HIST_MAX     <- 100        # depth cap; oldest entries are dropped

  # Which tab each field lives on, so undo/redo can bring the user to the
  # control it just changed. `band_range` is the odd one out: it is a view
  # control on an OUTPUT tab, so it drives the output tabset instead.
  HIST_TAB <- c(
    setNames(rep("CR Model", 7),
             c("cr_model", "theta1", "theta2", "theta3", "theta4",
               "Gamma", "Delta")),
    setNames(rep("CR Model doses", 3 + length(DESIGN_SFX)),
             c("x_L", "x_U", "n_vals", vapply(DESIGN_SFX, design_field,
                                              character(1)))),
    setNames(rep("Simulation", 7),
             c("N_sim", "method", "run_uniform", "uniform_k",
               "stability_lim", "seed", "n_cores")),
    c(band_range = "π curves - empirical")   # must match the tabPanel title
  )

  # Where to navigate for a field, as an ordered (tabset id -> tab title) path,
  # outermost first: updateTabsetPanel() reaches ONE tabset per call, so a tab
  # nested inside a group needs the group selected too.
  #
  # Every tracked field currently resolves to a single pair. The output tabset
  # gained two groups ("CRM Simulation", "CRM vs Uniform"), but the only output
  # tab any field maps to is `band_range` -> "π curves - empirical", which is
  # governed by EXTRA_OUTPUTS and still sits at the top level. A field mapping
  # to a grouped tab would need its group prepended here.
  HIST_TAB_PATH <- function(field) {
    tab <- unname(HIST_TAB[field])   # [ not [[ : unmapped -> NA, no error
    if (is.na(tab)) return(character(0))
    if (identical(field, "band_range")) {
      c(output_tabs = tab)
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
    # All five designs, every time: the four comparison tables are part of the
    # app's state whether or not that mode is selected, so undo and scenarios
    # cover them even while they are hidden behind the conditionalPanel.
    for (sfx in DESIGN_SFX) {
      d <- design_slot(sfx)()
      # Column order must match default_design / scen_parse_design, since
      # field_equal() compares the frames whole.
      s[[design_field(sfx)]] <- data.frame(dose_mg = as.numeric(d$dose_mg),
                                           dose    = as.numeric(d$dose),
                                           rho     = as.numeric(d$rho))
    }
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
    # Every design field, or an edit to a comparison table records no patch at
    # all and the recorder drops it silently (see table_patches).
    for (sfx in DESIGN_SFX) {
      f <- design_field(sfx)
      out <- c(out, table_patches(prev[[f]], snap[[f]], f,
                                  atomic = design_atomic))
    }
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
    updateCheckboxInput(session, HIST_CHECK,
                        value = isTRUE(s[[HIST_CHECK]]))
    # character(0) when EXTRA_OUTPUTS is FALSE, so this loop simply does nothing.
    for (id in HIST_SLIDER) updateSliderInput(session, id, value = s[[id]])
    # All five tables in the same flush, so they add no new settling phase.
    for (sfx in DESIGN_SFX) design_slot(sfx)(s[[design_field(sfx)]])
    redraw_all()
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
  # together rebuild the single state field `.design` (the D-LORD design).
  #
  # `dose`/`rho` are the single-model design; `dose_M1`/`rho_M1` ... are the four
  # Model Comparison ones. Old files simply lack the per-model rows and load with
  # a "kept current" note; files written here open in a build without them, since
  # the extra rows are listed in SCEN_LEGACY there. Both directions are lossy but
  # neither errors.
  SCEN_SPEC <- c(
    cr_model      = "select",
    theta1        = "numeric", theta2 = "numeric",
    theta3        = "numeric", theta4 = "numeric",
    Gamma         = "numeric", Delta  = "numeric",
    x_L           = "numeric", x_U    = "numeric",
    dose          = "design",  rho    = "design",
    setNames(rep("design", 2 * length(MODEL_KEYS)),
             c(rbind(paste0("dose_", MODEL_KEYS), paste0("rho_", MODEL_KEYS)))),
    n_vals        = "text",
    N_sim         = "numeric", method = "chkgrp",
    run_uniform   = "logical", uniform_k = "numeric",
    stability_lim = "numeric", seed   = "numeric",
    band_range    = "slider"
  )

  # A "design" row's (state field, column) pair. `dose` -> (.design, "dose");
  # `rho_M2` -> (.design_M2, "rho"). One place decides how a row name maps onto
  # the state, so scen_encode_state() and scen_load() cannot drift apart.
  scen_design_ref <- function(nm) {
    parts <- strsplit(nm, "_", fixed = TRUE)[[1]]
    list(field = design_field(if (length(parts) > 1) paste0("_", parts[2]) else ""),
         col   = parts[1])
  }
  # The design rows grouped into the (dose, rho) pairs a table needs, since
  # neither half is usable alone.
  SCEN_DESIGN_PAIRS <- setNames(lapply(DESIGN_SFX, function(sfx) {
    tag <- sub("^_", "", sfx)
    list(sfx   = sfx,
         field = design_field(sfx),
         dose  = if (nzchar(tag)) paste0("dose_", tag) else "dose",
         rho   = if (nzchar(tag)) paste0("rho_",  tag) else "rho")
  }), DESIGN_KEYS)

  # ---- Which rows a scenario carries, given its mode -----------------------
  # A scenario is a screenshot of the input tabs AS THEY STAND FOR THE SELECTED
  # efficacy model — nothing more. So a single-model file holds `dose`/`rho` and
  # no per-model rows; a Model Comparison file holds the four `dose_Mk`/`rho_Mk`
  # pairs and no single-model design.
  #
  # The consequence that matters: loading an M1 file cannot disturb the four
  # comparison tables, and loading a sweep file cannot disturb the single-model
  # one. Each file only ever writes the tables its own mode displays.
  #
  # (History is NOT scoped this way — capture_state() still snapshots all five
  # designs, so one Ctrl+Z always restores everything the load touched.)
  # Selected on each pair's own `sfx`, not by list name: the names carry the
  # leading underscore ("_M1"), and indexing them with a bare model key silently
  # yields NULLs rather than an error.
  scen_pairs_for <- function(model) {
    want_cmp <- isTRUE(is_cmp(model))
    Filter(function(p) nzchar(p$sfx) == want_cmp, SCEN_DESIGN_PAIRS)
  }
  scen_rows_for <- function(model) {
    keep <- unlist(lapply(scen_pairs_for(model), function(p) c(p$dose, p$rho)))
    drop <- setdiff(names(SCEN_SPEC)[SCEN_SPEC == "design"], keep)
    setdiff(names(SCEN_SPEC), drop)
  }
  # `band_range` has no widget when EXTRA_OUTPUTS is FALSE (see HIST_SLIDER),
  # so drop its row rather than writing an empty one. Files written by the
  # other configuration still LOAD fine either way: an unknown row is reported,
  # and a missing row simply leaves that input alone.
  if (!isTRUE(EXTRA_OUTPUTS)) SCEN_SPEC <- SCEN_SPEC[names(SCEN_SPEC) != "band_range"]

  # Rows this build no longer has an input for, but which a file written by the
  # U-BOIN3 version legitimately contains. Skipped in silence on load rather
  # than reported as "unrecognized", so a scenario saved by that version still
  # opens here cleanly and simply keeps its LORD half.
  SCEN_LEGACY <- c("uboin_dose", "uboin_cohort", "uboin_s1", "uboin_s2",
                   "uboin_N", "uboin_CT", "uboin_CN",
                   "psi_neutral", "psi_success", "psi_toxic")
  # Same idea for the other direction: a file saved with EXTRA_OUTPUTS = TRUE
  # carries a `band_range` row that this configuration has no widget for.
  # Tolerate it silently rather than reporting it as unrecognized — the two
  # configurations are meant to read each other's scenarios.
  if (!isTRUE(EXTRA_OUTPUTS)) SCEN_LEGACY <- c(SCEN_LEGACY, "band_range")

  # Methods a CSV may legally name, and the subset this build can actually run.
  # A legacy file listing "U-BOIN3" parses fine and simply loses that entry,
  # instead of the whole `method` row being rejected as unusable.
  SCEN_METHODS        <- c("MLE", "FMLE", "U-BOIN3")
  SCEN_METHODS_ACTIVE <- c("MLE", "FMLE")

  # Guard against drift: any input added to the undo history later must also be
  # added here, or scenarios would silently stop round-tripping it. Warn rather
  # than stop — a stale spec should not prevent the app from starting.
  # Row names that carry a plain input value — everything except the paired
  # dose/rho rows, which rebuild a table rather than setting an input.
  SCEN_PLAIN <- names(SCEN_SPEC)[SCEN_SPEC != "design"]
  local({
    gap <- setdiff(HIST_INPUTS, c(SCEN_PLAIN, "n_cores"))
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
    rows <- scen_rows_for(s$cr_model)
    vals <- vapply(rows, function(nm) {
      if (identical(SCEN_SPEC[[nm]], "design")) {
        ref <- scen_design_ref(nm)
        scen_encode(s[[ref$field]][[ref$col]])
      } else {
        scen_encode(s[[nm]])
      }
    }, character(1))
    data.frame(parameter = rows, value = unname(vals),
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
      # CMP_KEY is a valid cr_model value even though it is not a registry key,
      # so a scenario saved in Model Comparison mode round-trips. Without it the
      # row parsed to NULL, was reported unusable, and the mode was silently
      # lost on load.
      select  = if (txt %in% c(names(CR_MODELS), CMP_KEY)) txt else NULL,
      chkgrp  = if (all(parts %in% SCEN_METHODS))
                  intersect(SCEN_METHODS_ACTIVE, parts)
                else NULL,
      # scen_encode() writes a logical through as.character(), so the file
      # holds "TRUE"/"FALSE"; accept the R spellings and nothing else.
      logical = if (toupper(txt) %in% c("TRUE", "T"))       TRUE
                else if (toupper(txt) %in% c("FALSE", "F")) FALSE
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

  # ---- Read and parse --------------------------------------------------
  # The read-and-parse half of a load, with no side effects on the app's state.
  # Split out from scen_load() so the Outputs cache can ask "what state would
  # this file produce?" without applying anything — see out_fp_of_file().
  #
  # Returns NULL when the file cannot be read at all, otherwise the four things
  # scen_load() needs: the parsed values and the three report categories.
  # `quiet` suppresses the notifications, for the cache's silent probes.
  scen_file_parse <- function(name, quiet = FALSE) {
    say <- function(fmt, ...) if (!quiet)
      showNotification(sprintf(fmt, ...), type = "error")
    path <- scen_path(name)
    if (!file.exists(path)) {
      say("Scenario file '%s.csv' not found.", name); return(NULL)
    }
    raw <- tryCatch(read.csv(path, stringsAsFactors = FALSE,
                             colClasses = "character"),
                    error = function(e) NULL)
    if (is.null(raw) || !all(c("parameter", "value") %in% names(raw))) {
      say("'%s.csv' is not a scenario file (needs 'parameter' and 'value' columns).",
          name); return(NULL)
    }
    tab <- as.character(raw$value)
    tab[is.na(tab)] <- ""
    names(tab) <- trimws(as.character(raw$parameter))

    # The file's OWN mode decides which design rows it is expected to carry —
    # not whatever mode the app happens to be in. A file with no cr_model row
    # (hand-written, or from a build predating the mode) is judged against the
    # single-model shape, which is what those files hold.
    file_model <- if ("cr_model" %in% names(tab))
                    scen_parse(tab[["cr_model"]], "select") else NULL
    want_pairs <- scen_pairs_for(file_model %||% MODEL_KEYS[1])

    vals <- list(); bad <- character(0)
    for (nm in SCEN_PLAIN) {
      if (!nm %in% names(tab)) next
      v <- scen_parse(tab[[nm]], SCEN_SPEC[[nm]])
      if (is.null(v)) bad <- c(bad, nm) else vals[nm] <- list(v)
    }
    # Apply every design pair the file actually carries, whichever mode it
    # declares — a hand-edited file holding both shapes is honoured rather than
    # half-read. `want_pairs` governs only what counts as MISSING below.
    # A table needs both its rows; one alone is not enough to rebuild it, and a
    # file carrying only one is reported rather than half-applied.
    for (p in SCEN_DESIGN_PAIRS) {
      if (!any(c(p$dose, p$rho) %in% names(tab))) next
      if (!all(c(p$dose, p$rho) %in% names(tab))) {
        bad <- c(bad, paste0(p$dose, "/", p$rho)); next
      }
      d <- scen_parse_design(tab[[p$dose]], tab[[p$rho]])
      if (is.null(d)) bad <- c(bad, paste0(p$dose, "/", p$rho))
      else            vals[[p$field]] <- d
    }
    # Only rows the file's own mode is supposed to carry count as missing: a
    # single-model scenario legitimately has no dose_M1..M4, and saying so on
    # every load would be noise, not information. A table is reported as one
    # name ("dose_M1/rho_M1") rather than two rows.
    missing <- c(
      setdiff(setdiff(SCEN_PLAIN, names(tab)), bad),
      vapply(want_pairs, function(p) {
        if (any(c(p$dose, p$rho) %in% names(tab))) "" else
          paste0(p$dose, "/", p$rho)
      }, character(1))
    )
    missing <- setdiff(missing[nzchar(missing)], bad)
    unknown <- setdiff(names(tab), c(names(SCEN_SPEC), SCEN_LEGACY))

    list(vals = vals, bad = bad, missing = missing, unknown = unknown)
  }

  # ---- Load ------------------------------------------------------------
  # Applies as one history entry: `hist_now` is set to the target BEFORE any
  # widget is touched, exactly as hist_go() does, so the input events echoing
  # back from the browser compare equal and the recorder ignores them. That is
  # what makes a 24-parameter load cost exactly one Ctrl+Z — and it is immune
  # to the recorder's 350 ms window, which a flag-based approach would not be.
  scen_load <- function(name) {
    pr <- scen_file_parse(name)
    if (is.null(pr)) return(invisible(NULL))
    vals    <- pr$vals
    bad     <- pr$bad
    missing <- pr$missing
    unknown <- pr$unknown

    if (length(vals) == 0) {
      showNotification(sprintf("Nothing usable in '%s.csv'.", name),
                       type = "error"); return(invisible(NULL))
    }

    s_from <- capture_state()              # live truth, including n_cores
    s_to   <- s_from
    for (nm in names(vals)) s_to[nm] <- list(vals[[nm]])
    if (states_equal(s_from, s_to)) {
      # The inputs are already these, but the OUTPUTS may not be — re-selecting a
      # scenario to get its cached figures back has to work, so the cache is
      # tried here too and not only on the applying path below.
      got <- scen_cache_load(name, s_to)
      showNotification(
        sprintf("Scenario '%s' is already loaded.%s", name,
                if (got) " Pre-simulated outputs loaded." else ""),
        duration = 3)
      return(invisible(NULL))
    }
    p <- c(list(s_from), hist_past())
    if (length(p) > HIST_MAX) p <- p[seq_len(HIST_MAX)]
    hist_past(p)
    hist_future(list())                    # a load forks history
    hist_now(s_to)                         # BEFORE restore -> echoes ignored
    restore_state(s_to)
    # Outputs after inputs. Both land in the same reactive flush, so the status
    # note under the dropdown renders once against a consistent pair rather than
    # flashing "not yet simulated" in between. This writes only results_rv, which
    # capture_state() does not read, so it cannot add a history entry of its own
    # or disturb the hist_settle countdown restore_state() just armed.
    got <- scen_cache_load(name, s_to)

    note <- sprintf("Loaded '%s' — %d parameter%s applied.%s",
                    name, length(vals), if (length(vals) == 1) "" else "s",
                    if (got) " Pre-simulated outputs loaded." else "")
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
      helpText(
        "Stores every input parameter except 'Worker cores', for the ",
        strong(if (is_cmp(input$cr_model %||% "")) "Model Comparison"
               else input$cr_model %||% ""),
        " mode only — ",
        if (is_cmp(input$cr_model %||% "")) {
          "the four per-model dose tables, not the single-model one."
        } else {
          "that model's dose table, not the Model Comparison ones."
        },
        " Loading it selects that mode and leaves the other's tables alone."),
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
    # The saved file now owns whatever outputs are on screen, if they belong to
    # the inputs just written — a scratch cache is re-serialised under this name
    # and the scratch file dropped. If they do NOT belong to it, out_promote()
    # deletes any cache standing against this name, so the status note can never
    # claim outputs produced from different inputs.
    out_promote(name)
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

  # ===========================================================================
  # Outputs cache — one JSON per scenario in ./Outputs
  # ===========================================================================
  # A run is minutes of work (a full Model Comparison is 320,000 replicate-
  # estimations) and a scenario CSV stores only the INPUTS, so selecting a saved
  # scenario used to mean re-running it to see its figures. Every completed run
  # therefore also writes the numbers behind the simulation-dependent figures to
  # Outputs/<scenario>.json, and selecting that scenario again restores them.
  #
  # SUMMARY tables only, never results_rv$combined: that frame is
  # N_sim x n_sizes x methods x models rows — 160,000 for Scenario A — and is the
  # difference between a 200 KB file and a 30 MB one. Figures 3-8 and the OC
  # table are all driven from summaries; see .by_model_of() and results_rv$summ.
  # The consequence is that the per-replicate panels (theta / target histograms,
  # empirical pi — EXTRA_OUTPUTS only) cannot be drawn from a cache, and say so
  # rather than rendering empty.
  #
  # This section reads results_rv, which is declared further down. Everything
  # here is a closure called from an observer, so definition order is irrelevant;
  # it lives here because the feature is scenario-facing and belongs beside the
  # code that saves and loads scenarios.
  OUT_DIR <- "Outputs"
  # Bumped whenever the payload shape changes. A file from another version is
  # refused rather than half-read: a silently-misread cache would put figures on
  # screen that correspond to nothing.
  OUT_FORMAT <- 1L

  out_dir <- function() {
    if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, showWarnings = FALSE)
    OUT_DIR
  }
  out_path <- function(name) file.path(out_dir(), paste0(name, ".json"))

  # Scratch caches, for a run whose inputs are not (yet) a saved scenario.
  # Tracked in a PLAIN ENVIRONMENT rather than a reactiveVal because
  # onSessionEnded runs outside the reactive domain, where reading a reactiveVal
  # throws — and that throw would be unhandled. try() on every unlink: on Windows
  # it fails on a file the user still has open, and a leftover scratch file is
  # not worth ending a session over.
  out_tmp <- new.env(parent = emptyenv())
  out_tmp$paths <- character(0)
  out_tmp_add  <- function(p) out_tmp$paths <- union(out_tmp$paths, p)
  out_tmp_drop <- function(p) {
    try(unlink(p), silent = TRUE)
    out_tmp$paths <- setdiff(out_tmp$paths, p)
  }
  session$onSessionEnded(function() {
    for (p in out_tmp$paths) try(unlink(p), silent = TRUE)
  })

  # ---- Fingerprint ------------------------------------------------------
  # The inputs a cache is valid for, as one string. scen_encode_state() is reused
  # verbatim rather than re-listing the inputs here: it already yields exactly
  # the results-relevant set, canonically formatted, and it is the definition the
  # scenario files themselves are written from — so the two cannot drift.
  #
  # Excluded, deliberately: n_cores (results are worker-count independent, see
  # the note above SCEN_DIR) and the display / report options, which change what
  # is shown rather than what is computed.
  #
  # MODE-SCOPED, and that is correct rather than an oversight: scen_rows_for()
  # means editing the single-model dose table while in Model Comparison mode
  # leaves the key unchanged, because those inputs cannot affect a sweep result.
  #
  # Rows are sorted by name because a hand-edited CSV may reorder them, and row
  # order is not part of what the key is meant to capture.
  FP_SEP_UNIT <- rawToChar(as.raw(31L))
  FP_SEP_REC  <- rawToChar(as.raw(30L))
  fp_key <- function(s) {
    r <- scen_encode_state(s)
    r <- r[order(r$parameter), , drop = FALSE]
    # ASCII unit / record separators, which no parameter name or encoded value
    # can contain. Without them "theta1" + "0.85" and "theta10" + ".85" would
    # collapse onto the same key. Built with as.raw() rather than written
    # literally: a control byte in a source file is one careless editor away
    # from vanishing, and it would vanish silently.
    paste0(r$parameter, FP_SEP_UNIT, r$value, collapse = FP_SEP_REC)
  }

  # The key the current state WOULD have if `name` were loaded over it. Equal to
  # the current key exactly when the file already accounts for everything in the
  # state that it specifies — which is the test for "these outputs belong to that
  # scenario", and therefore for whether the cache gets the scenario's name.
  #
  # Comparing PARSED values rather than raw CSV text is what makes this immune to
  # formatting drift: "0.20" and "0.2" parse to the same number and re-encode
  # identically. A row the file does not carry is left as it stands, matching
  # scen_load()'s own "kept current" behaviour.
  out_fp_of_file <- function(name) {
    if (is.null(name) || !nzchar(name) || identical(name, SCEN_NONE))
      return(NA_character_)
    pr <- scen_file_parse(name, quiet = TRUE)
    if (is.null(pr) || length(pr$vals) == 0) return(NA_character_)
    s <- capture_state()
    for (nm in names(pr$vals)) s[nm] <- list(pr$vals[[nm]])
    fp_key(s)
  }

  # ---- JSON codec -------------------------------------------------------
  # JSON is lossier than it looks for these structures, and each helper below
  # exists for a specific way the naive round-trip loses data:
  #
  #   * a 0-row data.frame serialises to [] and returns with NO column names;
  #   * a column that is entirely NA/NaN is DROPPED — and RMSE2 is
  #     det(Mhat)^(1/8), which is NaN whenever det(Mhat) < 0, so an all-NaN
  #     column is reachable, not hypothetical;
  #   * a named numeric (true_targets) returns as a plain list, which breaks
  #     every arithmetic consumer downstream;
  #   * character(0) returns as list();
  #   * toJSON DROPS NULL members outright, so key presence cannot distinguish
  #     "absent" from "null" — hence the has_design_cmp sibling boolean.
  #
  # So every frame travels with its column names and types beside it, and is
  # rebuilt against them on the way back.
  .u <- jsonlite::unbox

  .cache_na_of <- function(type) switch(type,
    integer = NA_integer_, numeric = NA_real_, double = NA_real_,
    logical = NA, NA_character_)

  .cache_cast <- function(v, type) {
    na <- .cache_na_of(type)
    # A column carrying nulls arrives as a list; flatten it to the typed vector
    # first, or as.numeric() would silently change its length.
    if (is.list(v)) v <- vapply(v, function(e)
      if (is.null(e) || length(e) == 0) na else e[[1]], na)
    switch(type,
           integer = as.integer(v), numeric = as.numeric(v),
           double  = as.numeric(v), logical = as.logical(v),
           as.character(v))
  }

  .cache_enc_df <- function(d) {
    if (is.null(d)) return(NULL)
    orig <- d
    d <- as.data.frame(d, stringsAsFactors = FALSE)
    # Factors go out as character. Every plotter re-levels its own columns
    # (factor(method, levels = METHOD_LEVELS) and friends), so storing the levels
    # here would be preserving a detail nothing reads back.
    for (j in seq_along(d)) if (is.factor(d[[j]])) d[[j]] <- as.character(d[[j]])
    list(cols  = names(d),
         types = unname(vapply(d, function(cl) class(cl)[1], character(1))),
         # compute_oc() returns a tibble while compute_existence() returns a
         # plain data.frame. Recorded so a restored results_rv is shaped exactly
         # like a live one: everything downstream is dplyr and does not care,
         # but a field that silently changes class between the two paths is a
         # difference waiting to be discovered the hard way.
         tbl   = inherits(orig, "tbl_df"),
         rows  = d)
  }

  .cache_dec_df <- function(x) {
    if (is.null(x)) return(NULL)
    cols  <- as.character(unlist(x$cols))
    types <- as.character(unlist(x$types))
    r     <- x$rows
    as_written <- function(d)
      if (isTRUE(as.logical(x$tbl)[1])) tibble::as_tibble(d) else d
    if (is.null(r) || length(r) == 0 || (is.data.frame(r) && nrow(r) == 0)) {
      d <- as.data.frame(setNames(lapply(types, .cache_na_of), cols),
                         stringsAsFactors = FALSE)
      return(as_written(d[0, , drop = FALSE]))
    }
    d <- as.data.frame(r, stringsAsFactors = FALSE)
    for (i in seq_along(cols)) {
      nm <- cols[i]
      # Rebuilds a column that was dropped for being entirely null — the case
      # the `cols` sidecar exists for.
      if (!nm %in% names(d)) d[[nm]] <- rep(.cache_na_of(types[i]), nrow(d))
      d[[nm]] <- .cache_cast(d[[nm]], types[i])
    }
    as_written(d[, cols, drop = FALSE])
  }

  .cache_enc_nv <- function(v) {
    if (is.null(v)) return(NULL)
    list(nm = names(v) %||% character(0), v = unname(as.numeric(v)))
  }
  .cache_dec_nv <- function(x) {
    if (is.null(x)) return(NULL)
    nm <- as.character(unlist(x$nm))
    v  <- as.numeric(unlist(x$v))
    if (length(nm) == length(v) && length(nm) > 0) setNames(v, nm) else v
  }
  .cache_dec_chr <- function(x)
    if (is.null(x)) character(0) else as.character(unlist(x))

  # ---- Payload ----------------------------------------------------------
  # Reads the production timestamp off results_rv rather than taking one, so that
  # promoting a scratch cache to a scenario name (out_promote) preserves when the
  # outputs were actually produced — which is the whole content of the note.
  out_payload <- function(fp, scenario) {
    dc <- results_rv$design_cmp
    list(
      format         = .u(OUT_FORMAT),
      created_iso    = .u(results_rv$created_iso %||% ""),
      created_disp   = .u(results_rv$created %||% ""),
      scenario       = .u(scenario %||% ""),
      fingerprint    = .u(fp),
      model          = .u(as.character(results_rv$model)),
      stability_lim  = .u(as.numeric(results_rv$stability_lim)),
      methods        = results_rv$methods,
      theta_true     = as.numeric(results_rv$theta_true),
      true_targets   = .cache_enc_nv(results_rv$true_targets),
      has_design_cmp = .u(!is.null(dc)),
      tables = list(
        existence  = .cache_enc_df(results_rv$summ$existence),
        rmse       = .cache_enc_df(results_rv$summ$rmse),
        oc         = .cache_enc_df(results_rv$oc),
        design_cmp = if (is.null(dc)) NULL else list(
          exist_all = .cache_enc_df(dc$exist_all),
          rmse_all  = .cache_enc_df(dc$rmse_all),
          oc_all    = .cache_enc_df(dc$oc_all),
          uniform   = lapply(dc$uniform, .cache_enc_nv))
      )
    )
  }

  out_restore <- function(p, path, named) {
    # NULLed explicitly, not left as they were: a cache carries no replicate-level
    # data, and a previous run's `combined` sitting behind a restored summary
    # would feed the per-replicate panels rows belonging to different inputs.
    results_rv$combined      <- NULL
    results_rv$cmp           <- NULL
    results_rv$log           <- ""
    results_rv$model         <- as.character(p$model)[1]
    results_rv$stability_lim <- as.numeric(p$stability_lim)[1]
    results_rv$theta_true    <- as.numeric(unlist(p$theta_true))
    results_rv$true_targets  <- .cache_dec_nv(p$true_targets)
    results_rv$methods       <- .cache_dec_chr(p$methods)
    results_rv$oc            <- .cache_dec_df(p$tables$oc)
    results_rv$summ          <- list(
      existence = .cache_dec_df(p$tables$existence),
      rmse      = .cache_dec_df(p$tables$rmse))
    results_rv$design_cmp <-
      if (!isTRUE(as.logical(p$has_design_cmp)[1])) NULL else {
        d <- p$tables$design_cmp
        list(exist_all = .cache_dec_df(d$exist_all),
             rmse_all  = .cache_dec_df(d$rmse_all),
             oc_all    = .cache_dec_df(d$oc_all),
             uniform   = lapply(d$uniform, .cache_dec_nv))
      }
    results_rv$fingerprint <- as.character(p$fingerprint)[1]
    results_rv$created     <- as.character(p$created_disp)[1]
    results_rv$created_iso <- as.character(p$created_iso)[1]
    results_rv$cache_path  <- path
    results_rv$cache_named <- named
    invisible(TRUE)
  }

  # ---- File I/O ---------------------------------------------------------
  out_write <- function(path, payload) {
    # digits = I(17), i.e. SEVENTEEN SIGNIFICANT digits — the IEEE 754 round-trip
    # guarantee for a double. Not digits = NA: despite what "maximum precision"
    # suggests, that writes 15 significant digits and silently loses the last
    # bits, so a restored figure would not be quite the figure that was produced.
    # _cache_check.R asserts the round-trip is exact over 4,000 random doubles;
    # I(16) already fails it.
    #
    # auto_unbox = FALSE because it is VALUE-dependent — it would silently turn a
    # one-element n_sizes into a scalar and a named numeric into an object. The
    # genuine scalars are wrapped in unbox() individually, above.
    #
    # NaN and Inf have no JSON spelling and travel as null, returning as NA.
    # RMSE2 is det(Mhat)^(1/8) and is NaN when det(Mhat) < 0, so this is a real
    # case — but every plotter and summary already treats NA and NaN alike.
    txt <- jsonlite::toJSON(payload, dataframe = "rows", digits = I(17),
                            na = "null", null = "null", auto_unbox = FALSE,
                            pretty = TRUE)
    writeLines(txt, path, useBytes = TRUE)
    invisible(path)
  }

  out_read <- function(path) {
    if (!file.exists(path)) return(NULL)
    p <- tryCatch(jsonlite::fromJSON(path, simplifyVector = TRUE,
                                     simplifyDataFrame = TRUE),
                  error = function(e) NULL)
    # is.list(), not is.null(). A file that is VALID JSON but not an object —
    # `[1,2,3]`, `42`, `"str"` — parses without error into an atomic vector, and
    # `p$format` on one of those is an ERROR, not NULL. That threw straight out
    # of scen_cache_load() and up through the scenario observer, which ENDS THE
    # SHINY SESSION; and because the cache is loaded after restore_state(), it
    # did so having already applied the inputs. is.list(NULL) is FALSE, so this
    # subsumes the null check it replaces.
    if (!is.list(p)) return(NULL)
    if (!identical(as.integer(p$format)[1], OUT_FORMAT)) {
      showNotification(sprintf(
        "Ignoring '%s': it is cache format %s and this build writes %d.",
        basename(path), as.character(p$format)[1], OUT_FORMAT),
        type = "warning", duration = 8)
      return(NULL)
    }
    p
  }

  # ---- Write at the end of a run ----------------------------------------
  # Names the file after the selected scenario when the run's inputs ARE that
  # scenario's, and otherwise writes a session-scoped scratch file: a run the
  # user has not saved anywhere still gets its outputs back across undo/redo, it
  # just does not outlive the session.
  out_save_run <- function() {
    when <- Sys.time()
    fp   <- fp_key(capture_state())
    sel  <- input$scenario_sel %||% ""
    named <- nzchar(sel) && !identical(sel, SCEN_NONE) &&
             identical(fp, out_fp_of_file(sel))
    path  <- if (named) out_path(sel)
             else file.path(out_dir(), format(when, "Output_%d%m%y_%H%M%S.json"))

    results_rv$fingerprint <- fp
    results_rv$created     <- format(when, "%d%m%y %H:%M")
    results_rv$created_iso <- format(when, "%Y-%m-%dT%H:%M:%S%z")
    results_rv$cache_path  <- path
    results_rv$cache_named <- named

    out_write(path, out_payload(fp, if (named) sel else NULL))
    if (!named) out_tmp_add(path)
    invisible(path)
  }

  # ---- Restore on scenario load -----------------------------------------
  # `s` is the state the load produced — or the live state, when the scenario was
  # already loaded — so the check is against what is actually on screen.
  #
  # Silent on mismatch, by design: a cache whose scenario has since been edited
  # is simply not a cache for this scenario, and saying so on every load would be
  # noise. It stays on disk and the next run overwrites it.
  # The tryCatch covers the READ as well as the restore. Everything in here is
  # driven by a file on disk that the app did not necessarily write — a truncated
  # write, a hand-edit, a stray file dropped into Outputs/ — and this runs from
  # the scenario observer, where an unhandled error ENDS THE SESSION. Losing the
  # cache is the correct cost of a bad cache file; losing the session is not.
  scen_cache_load <- function(name, s) {
    # Branches to a VALUE rather than return()ing out of the block: tryCatch
    # forces its expression inside its own frame, so a return() in there unwinds
    # something other than what it looks like it unwinds (the same trap the
    # withProgress() call in the run handler documents).
    isTRUE(tryCatch({
      p <- out_read(out_path(name))
      if (is.null(p)) FALSE
      else if (!identical(as.character(p$fingerprint)[1], fp_key(s))) FALSE
      else { out_restore(p, out_path(name), TRUE); TRUE }
    }, error = function(e) {
      showNotification(
        sprintf("Could not read cached outputs for '%s': %s",
                name, conditionMessage(e)),
        type = "warning", duration = 8)
      FALSE
    }))
  }

  # ---- Take ownership when a scenario is saved --------------------------
  # A scenario saved under `name` adopts the outputs on screen, if those outputs
  # belong to the inputs that were just saved. Re-serialised rather than renamed:
  # one code path, and it still works when the scratch write had failed.
  #
  # The else branch is the one that is easy to forget — overwriting a scenario
  # whose cache is stale must DELETE that cache, or the status note will
  # confidently claim outputs belonging to different inputs.
  out_promote <- function(name) {
    fp <- fp_key(capture_state())
    if (identical(results_rv$fingerprint, fp)) {
      old  <- results_rv$cache_path
      path <- out_path(name)
      ok <- isTRUE(tryCatch({ out_write(path, out_payload(fp, name)); TRUE },
                            error = function(e) FALSE))
      if (ok) {
        if (!is.null(old) && !identical(old, path)) out_tmp_drop(old)
        results_rv$cache_path  <- path
        results_rv$cache_named <- TRUE
      }
    } else {
      try(unlink(out_path(name)), silent = TRUE)
    }
    invisible(NULL)
  }

  # ---- Status note under the scenario dropdown --------------------------
  # Keyed off hist_now() rather than capture_state(): it is the last SETTLED
  # state and it is set explicitly before every restore, which is what makes
  # Ctrl+Z flip the note back with no extra machinery. `%||%` is lazy, so the
  # capture_state() fallback — needed only for the first ~350 ms of a session,
  # before the recorder has taken its baseline — costs no per-keystroke
  # dependency once hist_now() is non-NULL.
  fp_now <- reactive(fp_key(hist_now() %||% capture_state()))

  # One base line and two INDEPENDENT qualifiers, rather than a flat list of
  # states: "not yet saved" and "inputs changed" can hold at once (a run whose
  # inputs were never saved, then edited), and modelling them as booleans makes
  # that case fall out instead of needing a branch of its own.
  #
  # Three separate comparisons, and conflating any two is a bug: whether there is
  # a fingerprint at all decides simulated-or-not; fp_now() against it decides
  # `changed`; and fp_now() against the selected CSV decided `cache_named` back
  # when the file was written, which is what `unsaved` reads.
  scen_status <- reactive({
    if (is.null(results_rv$fingerprint)) return(list(kind = "none"))
    list(kind    = "produced",
         when    = results_rv$created %||% "",
         unsaved = !isTRUE(results_rv$cache_named),
         changed = !identical(fp_now(), results_rv$fingerprint))
  })

  # TRUE exactly when the figures on screen belong to the inputs on screen. The
  # note, the blink and the Run button's label all read this one predicate, so
  # they cannot drift apart.
  scen_current <- reactive({
    st <- scen_status()
    identical(st$kind, "produced") && !isTRUE(st$changed)
  })

  scen_st_prev <- reactiveVal(NULL)
  scen_blink   <- reactiveVal(0L)
  run_btn_lab  <- reactiveVal("Run simulation")

  # Blink on ENTRY to a matching state, which covers all three cases: a run
  # finishing, a cache being loaded, and Ctrl+Z landing back on a state that was
  # already run. Never while `changed`, and never on "not yet simulated".
  #
  # observe/observeEvent fire on INVALIDATION, not on a change of value, so the
  # previous-value check is what stops the note blinking on every reactive tick.
  # isolate() around the writes, or the observer would invalidate itself.
  observe({
    st  <- scen_status()
    sig <- paste(st$kind, isTRUE(st$unsaved), isTRUE(st$changed),
                 st$when %||% "")
    fresh <- identical(st$kind, "produced") && !isTRUE(st$changed)
    isolate({
      if (identical(scen_st_prev(), sig)) return()
      scen_st_prev(sig)
      if (fresh) scen_blink(scen_blink() + 1L)
    })
  })

  output$scen_status <- renderUI({
    st <- scen_status()
    # The blink counter goes in the ID so the emitted markup provably differs and
    # the browser is guaranteed a NEW node — that is what restarts the CSS
    # animation. Trusting renderUI to replace an identical node is not.
    span(
      id    = paste0("scen_status_i", scen_blink()),
      class = paste("scen-note", if (isTRUE(scen_current())) "scen-fresh"),
      if (identical(st$kind, "none")) "Scenario was not yet simulated"
      else tagList(
        sprintf("Outputs produced on %s", st$when),
        if (isTRUE(st$unsaved))
          span(class = "scen-qual scen-unsaved", "not yet saved"),
        if (isTRUE(st$changed))
          span(class = "scen-qual scen-changed", "inputs changed"))
    )
  })

  # "Re-run simulation" only when a re-run is what the button would actually do.
  # The icon MUST be re-passed: updateActionButton() replaces the button's inner
  # HTML, so omitting it silently drops the play glyph.
  observe({
    lab <- if (isTRUE(scen_current())) "Re-run simulation" else "Run simulation"
    isolate({
      if (identical(run_btn_lab(), lab)) return()
      run_btn_lab(lab)
      updateActionButton(session, "run", label = lab, icon = icon("play"))
    })
  })

  # ---- Reactive: parsed inputs (validated) ----
  # Drop blank / half-added table rows (dose = NA) so they can never reach the
  # simulation or the live plots. rho is passed through as entered (use the
  # Normalize / Equal buttons to make it sum to 1).
  parsed_inputs <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    n_vec <- suppressWarnings(
      as.integer(trimws(strsplit(input$n_vals, ",", fixed = TRUE)[[1]]))
    )
    c(list(theta_true = theta,
           n_sizes    = n_vec[!is.na(n_vec) & n_vec > 0]),
      parsed_design(""))
  })

  # One editor's design, blank rows dropped, in the (x, rho) shape the engine
  # and the plots take. Shared by parsed_inputs() and the Model Comparison run,
  # so the single-model and per-model paths clean their tables identically.
  parsed_design <- function(sfx) {
    df <- design_slot(sfx)()
    ok <- is.finite(df$dose)
    list(x_k = df$dose[ok], rho_k = df$rho[ok])
  }

  # The four Model Comparison designs as solve_dlord()-shaped lists, so they
  # drop straight into plot_pi_theoretical(designs=), plot_sensitivity_grid()
  # and run_arm(). `mtd` is closed-form from the toxicity sub-model and is
  # therefore the same for all four; the GET plot needs it to bound its domain.
  designs_cmp <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    Gamma <- input$Gamma %||% 0.2
    mtd   <- (log(Gamma / (1 - Gamma)) - theta[3]) / theta[4]
    setNames(lapply(MODEL_KEYS, function(k) {
      d <- parsed_design(paste0("_", k))
      list(x = d$x_k, rho = d$rho_k, mtd = mtd)
    }), MODEL_KEYS)
  })

  # Why a design cannot be run, or NULL if it can. Same rules the single-model
  # branch of the run observer applies to the one table, so a comparison model
  # is held to exactly the standard M1-alone would be.
  design_problem <- function(d) {
    if (length(d$x) < 2)                       return("fewer than 2 dose levels")
    if (length(d$x) != length(d$rho))          return("dose and rho differ in length")
    if (any(!is.finite(d$rho)))                return("blank rho cell(s)")
    if (abs(sum(d$rho) - 1) > RHO_TOL)
      return(sprintf("rho sums to %.4f, not 1", sum(d$rho)))
    NULL
  }

  # rho sum tolerance: display rounds to a few decimals, so equal thirds store
  # as 0.333... and can never hit exactly 1. 1e-3 accepts normalized weights
  # while still flagging genuinely-unnormalized ones (e.g. 0.3/0.3/0.3 = 0.9).
  RHO_TOL <- 1e-3

  # The per-editor status indicators live in register_design_editor() above,
  # so all five read the same rule.

  # ---- True-target preview ----
  output$true_targets_preview <- renderPrint({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    if (any(is.na(theta))) {
      cat("(set all four theta values)")
      return()
    }
    mdl <- input$cr_model %||% "M1"
    # get_target_doses() returns the internal name "MinED"; the paper calls that
    # dose MED throughout, and the plots already relabel it. Relabel here too so
    # no user-facing surface shows the internal spelling.
    one <- function(mk) {
      v <- get_target_doses(theta, Gamma = input$Gamma %||% 0.2,
                            Delta = input$Delta %||% 0.2, model = mk)
      names(v)[names(v) == "MinED"] <- "MED"
      v
    }
    tt <- tryCatch(
      if (is_cmp(mdl)) {
        # MED and OBD depend on the conditional efficacy link, so in comparison
        # mode there is no single answer — one labelled row per model. (MTD is
        # toxicity-only and therefore shared across all four.)
        m <- do.call(rbind, lapply(names(CR_MODELS), one))
        rownames(m) <- names(CR_MODELS)
        m
      } else {
        # Keep the named-vector form here: rbind()-ing a single row would print
        # a bare "[1,]" rowname instead of the plain MinED/OBD/MTD header.
        one(mdl)
      },
      error = function(e) NULL
    )
    if (is.null(tt)) { cat("(could not compute)"); return() }
    print(round(tt, 3))
  })

  # ---- Theoretical pi curve for the currently selected efficacy model ----
  # (M1-M4; analytic, no simulation needed). Reactive to Parameters/Doses
  # tab inputs only — recomputes instantly.
  pi_theoretical_reactive <- reactive({
    theta <- c(input$theta1, input$theta2, input$theta3, input$theta4)
    req(!anyNA(theta))
    df  <- design_rv()
    mdl <- input$cr_model %||% "M1"

    # Model Comparison: facet all four links, each drawn with ITS OWN design
    # from the per-model tables on the CR Model doses tab — which default to the
    # paper's Figure 1 D-LORDs and are what the run will use. Reading the tables
    # rather than re-solving is what keeps this plot, the GET grid and the
    # simulation describing the same four designs.
    if (is_cmp(mdl)) {
      validate(need(!is.na(input$x_L) && !is.na(input$x_U) && input$x_U > input$x_L,
                    "Set dmin < dmax on the CR Model doses tab."))
      dz <- designs_cmp()
      return(plot_pi_theoretical(
        theta_true = theta,
        Gamma      = input$Gamma %||% 0.2,
        Delta      = input$Delta %||% 0.2,
        x_L        = input$x_L,
        x_U        = input$x_U,
        models     = MODEL_KEYS,
        designs    = lapply(dz, function(d)
                       if (length(d$x) >= 1) d else NULL)
      ))
    }

    plot_pi_theoretical(
      theta_true = theta,
      Gamma      = input$Gamma %||% 0.2,
      Delta      = input$Delta %||% 0.2,
      x_k        = df$dose,
      rho_k      = df$rho,
      x_L        = input$x_L,
      x_U        = input$x_U,
      models     = mdl
    )
  })

  # =========================================================================
  # On-screen plot resolution
  # =========================================================================
  # Shiny renders at res = 72 unless told otherwise. It hands the device the
  # panel's PIXEL size, so device inches = px / res: a full-width panel of
  # ~1400 px is a 19.4 inch canvas, and ggplot's 11 pt base type is minute
  # against it. Raising res shrinks the canvas in INCHES while the pixel output
  # is byte-for-byte the same size, so everything specified in points or
  # millimetres - axis text, titles, geom_text labels, point size, line width -
  # grows in proportion.
  #
  # 110 puts a full-width panel at roughly 12.5 in, near the low end of the
  # range the plot builders in dose_sim_v2.R were written for (their PNG
  # exports are 9-12 in). 130 was tried first and read slightly too large.
  # It is the one number to change if the figures want to be larger or smaller
  # on screen; nothing else depends on it, and the PDF and report exports set
  # their own size and are unaffected.
  # =========================================================================
  # On-screen plot sizing
  # =========================================================================
  # Shiny hands the device the panel's PIXEL size, so device inches = px / res.
  # These five numbers were settled by driving them live from a temporary
  # slider strip and reading the result in BOTH RStudio's viewer and a browser,
  # because the two give the plot container different widths and so need one
  # set of values that suits both.
  #
  # The sweep base is SMALLER than the single-panel one: a four-model grid puts
  # four sets of axes on the same canvas, so the same point size crowds them.
  SCREEN_RES         <- 100
  SCREEN_BASE_SINGLE <- 12
  SCREEN_BASE_GRID   <- 10
  SCREEN_STRIP_GRID  <- 10
  SCREEN_WRAP_IN     <- 14

  renderPlotZ <- function(expr, ..., env = parent.frame(), quoted = FALSE) {
    fn <- shiny::exprToFunction(expr, env, quoted)
    shiny::renderPlot(fn(), ..., res = SCREEN_RES)
  }

  # geom_text/geom_label sizes are in MILLIMETRES and are set as fixed layer
  # parameters, so they inherit nothing from theme(text=) and would stay put
  # while everything around them changed.
  #
  # Each layer is COPIED before being changed. ggproto objects have reference
  # semantics, and two of these plots arrive from cached reactives
  # (pi_theoretical_reactive, sensitivity_reactive) - editing in place would
  # compound the scale factor on every re-render.
  .scale_text_layers <- function(p, k) {
    if (isTRUE(all.equal(k, 1))) return(p)
    p$layers <- lapply(p$layers, function(l) {
      if (!inherits(l$geom, "GeomText") && !inherits(l$geom, "GeomLabel"))
        return(l)
      sz <- l$aes_params$size
      if (is.null(sz)) return(l)
      l2 <- ggproto(NULL, l)
      l2$aes_params <- modifyList(l$aes_params, list(size = sz * k))
      l2
    })
    p
  }

  # Wraps a label that would otherwise run off the device. ggplot never wraps
  # titles, subtitles or captions itself - it draws them on one line and lets
  # the surplus fall off.
  #
  # Two things this has to get right:
  #
  #  * A title is drawn at rel(1.2) of the base and a subtitle at rel(1), so
  #    they do NOT share a character budget. Giving both the same width either
  #    lets the title clip or breaks the subtitle for no reason.
  #  * Existing newlines are preserved. Some subtitles carry a deliberate "\n"
  #    at a natural separator; strwrap() flattens the whole string first and
  #    then re-breaks it wherever the count happens to land, which turned
  #    "... green = pi2 (success), red = pi3 (toxicity)" into a break between
  #    "red" and "= pi3". Each authored line is wrapped on its own instead.
  .wrap_labels <- function(p, base, width_in) {
    pt <- width_in * 72
    ch <- function(rel) max(24L, floor(pt / (base * rel * 0.52)))
    w  <- c(title = ch(1.2), subtitle = ch(1), caption = ch(1))
    lab <- p$labels
    for (k in names(w)) {
      v <- lab[[k]]
      if (is.null(v) || !is.character(v) || length(v) != 1L) next
      parts <- strsplit(v, "\n", fixed = TRUE)[[1]]
      out <- vapply(parts, function(x)
        if (nchar(x) > w[[k]]) paste(strwrap(x, width = w[[k]]), collapse = "\n")
        else x, character(1), USE.NAMES = FALSE)
      lab[[k]] <- paste(out, collapse = "\n")
    }
    p$labels <- lab
    p
  }

  # 11 is ggplot's own base size, so the scale factor is relative to that.
  .screen_apply <- function(p, base, strip = NA) {
    p <- .scale_text_layers(p, base / 11)
    p <- .wrap_labels(p, base, SCREEN_WRAP_IN)
    p <- p + theme(text = element_text(size = base))
    if (!is.na(strip)) p <- p + theme(strip.text = element_text(size = strip))
    p
  }

  .screen_grid  <- function(p) .screen_apply(p, SCREEN_BASE_GRID,
                                             SCREEN_STRIP_GRID)
  .screen_scale <- function(p, grid)
    if (isTRUE(grid)) .screen_grid(p) else .screen_apply(p, SCREEN_BASE_SINGLE)


  output$pi_theoretical_plot <- renderPlotZ({
    .screen_scale(pi_theoretical_reactive(), is_cmp(input$cr_model))
  })

  # =========================================================================
  # Figure downloads: PNG for screen, PDF for submission
  # =========================================================================
  # Statistics in Biopharmaceutical Research asks for line art at 1200 dpi "at
  # the correct size". PDF is VECTOR, so the resolution rule is satisfied by
  # construction and the only remaining question is size: the export is drawn
  # at the width of the journal's own manuscript spec (8.5 x 11 page, 1 inch
  # margins = 6.5 in), so 11 pt type is 11 pt on the printed page and nothing
  # is rescaled afterwards. The PNG export is unchanged and stays what it
  # always was — a quick screen grab, at 150 dpi, drawn wide so nothing is
  # clipped.
  #
  # WHY PDF AND NOT PS, which the journal's instructions list by name. The
  # journal's own LaTeX template (usbr_template/) settles it: it is built with
  # pdflatex and its bundled example figures are fig1.pdf and
  # fig-scatter1-1.pdf. pdflatex cannot include PostScript at all — no package
  # or flag changes that — so a PS export forces a Ghostscript detour on the
  # way into the manuscript, and plain ps2pdf ignores the PostScript
  # %%BoundingBox and emits a US Letter page with the figure in one corner.
  # T&F's own "Submission of electronic artwork" document, which the
  # instructions page refers to for other file types, names EPS or PDF as the
  # preferred formats for line art.
  #
  # PDF also fixes something PS could not. PostScript has no alpha model, so
  # cairo_ps rasterises the four alpha layers in dose_sim_v2.R — the
  # semi-transparent plates behind the d_min/d_max and target-dose labels —
  # and fallback_resolution had to be set to 1200 dpi to keep those patches
  # inside the line-art rule. PDF carries transparency natively, so they stay
  # vector. fallback_resolution is still passed: it costs nothing and it keeps
  # the guarantee if cairo ever falls back to raster for some other operation.
  PUB_W   <- 6.5
  PUB_DPI <- 1200

  # Base type sizes are the ON-SCREEN ones. What the exports have to reproduce
  # is not an absolute point size but the app's ratio of TYPE TO PANEL, and the
  # app is the reference the figures were tuned against.
  PUB_BASE_1    <- SCREEN_BASE_SINGLE   # single panel
  PUB_BASE_GRID <- SCREEN_BASE_GRID     # faceted by model

  # The app's device width, which is what that ratio is defined against.
  # Shiny hands renderPlot the CONTAINER's pixel width and res is pinned at
  # SCREEN_RES, so device inches = px / 100 — and the container is only part of
  # the window, roughly 65% of it, the rest being the sidebar and padding.
  # Measured against the running app: 1240 px (12.4 in) in a maximised 1920 px
  # window, 660 px (6.6 in) at 1050 px.
  #
  # 8.0 in is a real app view — roughly a 1250 px browser window — and sits
  # between the two measured above. It is a COMPROMISE, and the reason is that
  # the two ends of that range cannot both be served:
  #
  #   ref 12.4  reproduces a maximised window exactly, but the same ratio on a
  #             6.5 in column prints axis titles at 6.3 pt and ticks at 5.0 pt,
  #             and the four-model grids at 5.2/4.2 pt — under what production
  #             will accept, and the value labels go first.
  #   ref  6.6  is the app in a narrow window; on the page it prints heavier
  #             than the 12 pt body text around it.
  #
  # At 8.0 the single-panel figures print 9.8 pt axis titles and 7.8 pt ticks,
  # and the grids 8.1/6.5 — an ordinary journal figure, and close enough to the
  # app to read as the same design.
  #
  # THIS IS THE ONE NUMBER that sets how heavy the type is in every export:
  # lower it and both exports get larger type, raise it and they get smaller.
  # Printed axis-title size is SCREEN_BASE_* x PUB_W / SCREEN_REF_IN.
  SCREEN_REF_IN <- 8.0

  # Type size for an export of a given width, holding the app's ratio. An
  # export drawn at SCREEN_REF_IN reproduces the app exactly; any other width
  # scales the type with the canvas so the look is preserved.
  #
  # Both the PNG and the PDF go through this, which is the point — before, the
  # PNG carried ggplot's untouched 11 pt default (proportionally SMALLER type
  # than the app) while the PDF used a hand-picked 13 pt at 6.5 in
  # (proportionally much LARGER). Neither matched the app and they did not
  # match each other.
  .export_base <- function(screen_base, width_in)
    screen_base * width_in / SCREEN_REF_IN

  # Scales the whole type hierarchy at once. theme_bw() sizes axis text, strip
  # text and the legend with rel() against `text`, so setting the parent
  # rescales all of them and leaves every other theme setting - the caption
  # colour, the wrapped strip labels - exactly as the builder left it.
  #
  # Titles, subtitles and captions are also re-wrapped, because ggplot does not
  # wrap them: it draws them on one line and lets the surplus run off the
  # device. The builders' subtitles were written for a 9-12 in screen export
  # and are up to 86 characters, which at 13 pt on a 6.5 in page loses the tail
  # ("... & all |tar"). Wrapping happens HERE rather than in the builders so the
  # screen and report figures keep their single-line labels.
  #
  # 0.52 em is a serviceable average glyph width for a proportional sans; the
  # result only has to be close enough to break before the right margin.
  # A legend cannot be wrapped the way a subtitle can - ggplot lays a
  # horizontal guide out on one row and lets it run off the device. Figure 1's
  # key strip is the whole header (three curves, the dose square, then Gamma
  # and Delta), and at 13 pt on 6.5 in it loses its tail. Setting the legend
  # text smaller RELATIVE to the base leaves the screen figures alone - they
  # never come through here - and brings the strip back inside the page.
  #
  # .scale_text_layers FIRST, exactly as .screen_apply() does it, and for the
  # same reason: geom_text/geom_label sizes are millimetres set as fixed layer
  # parameters, so they inherit nothing from theme(text = ). Without this the
  # export grew the axes, strips and legend by base/11 and left the on-plot
  # labels — the rho values, MED/OBD/MTD, d_min/d_max — at their built-in size,
  # so they came out proportionally too small against everything around them.
  # Invisible on the four-model grids, where base is 11 and the factor is 1;
  # it was only ever wrong on the single-panel exports, which use 13.
  # NO legend.text override. There used to be a rel(0.72) here, because a
  # horizontal guide is laid out on ONE row and ggplot lets it run off the
  # device rather than wrapping or warning — and Figure 1's key is the whole
  # header (three curves, the dose square, then Gamma and Delta), which at the
  # old hand-picked 13 pt base lost its tail at 6.5 in.
  #
  # That base is gone. Measured with ggplotGrob at the sizes actually exported
  # now, Figure 1's guide — the widest of the eight — comes to 5.16 in single
  # and 4.74 in grid against a 6.5 in device, and still fits at 6.06 in even
  # with the legend at full base size. The shrink now only makes the key
  # smaller than the tick labels beside it, so it is gone and legend.text falls
  # back to theme_bw's rel(0.8) — the same size the app draws it at.
  .pub_text <- function(p, base, width_in = PUB_W) {
    p <- .scale_text_layers(p, base / 11)
    .wrap_labels(p, base, width_in) +
      theme(text = element_text(size = base))
  }

  # capabilities("cairo") is FALSE on an R built without cairo. Degrade to the
  # base device rather than failing the download: the file is still vector PDF
  # and still meets the format rule, it just loses font embedding.
  .pub_dev <- function() if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf
                         else "pdf"

  #' Register the PNG and PDF download handlers for one figure
  #'
  #' Both call the SAME builder, so the screen export and the submission export
  #' can never drift into being different figures.
  #'
  #' @param id    output id stem; creates dl_<id>_plot (PNG) and dl_<id>_ps
  #'   (PDF — the id kept its original spelling so every ui.R reference and
  #'   every registration call site stays valid; only the file it serves
  #'   changed)
  #' @param stem  filename stem
  #' @param build function() returning one ggplot (or a cowplot grid)
  #' @param w,h   PNG size in inches — the existing screen dimensions
  #' @param ps_h  PDF height in inches. Defaults to preserving the PNG aspect at
  #'   PUB_W, which is right for a single panel and WRONG for a facet grid: a
  #'   12 x 5 grid squeezed to 6.5 in would be 2.7 in tall with four columns of
  #'   facets in it. Those figures pass an explicit height instead.
  #' @param ps_base Base font size in points for the PDF export. May be a
  #'   function, evaluated at download time, for figures that switch between a
  #'   single panel and a four-model grid depending on the run.
  #'
  #' Both ps_h and ps_base accept a function so that a figure whose LAYOUT
  #' depends on the run can size itself: a four-panel grid at 6.5 in has small
  #' panels, so 11 pt type reads large against them, while the same 11 pt on a
  #' single full-width panel reads small. The type is not changing size between
  #' the two — the panel is — so the fix is to set the type against the panel.
  # w/h/ps_h/ps_w may each be a value or a zero-argument function, so a figure
  # whose shape depends on the mode (Figure 4's fixed-aspect panels are much
  # narrower with one model than with four) can size itself per download.
  # ps_w defaults to the journal's single column width; only a figure that
  # cannot fill it should override.
  add_figure_downloads <- function(id, stem, build, w, h, ps_h = NULL,
                                   ps_w = PUB_W, ps_base = PUB_BASE_1) {
    val <- function(x) if (is.function(x)) x() else x
    output[[paste0("dl_", id, "_plot")]] <- downloadHandler(
      filename = function() paste0(stem, "_", Sys.Date(), ".png"),
      content  = function(file) {
        pw <- val(w)
        ggsave(file, .pub_text(build(), .export_base(val(ps_base), pw), pw),
               width = pw, height = val(h), dpi = 150)
      }
    )
    output[[paste0("dl_", id, "_pdf")]] <- downloadHandler(
      filename = function() paste0(stem, "_", Sys.Date(), ".pdf"),
      content  = function(file) {
        pw <- val(ps_w)
        ph <- if (is.null(ps_h)) val(h) * pw / val(w) else val(ps_h)
        ggsave(file, .pub_text(build(), .export_base(val(ps_base), pw), pw),
               device = .pub_dev(),
               width = pw, height = ph, fallback_resolution = PUB_DPI)
      }
    )
  }

  add_figure_downloads(
    "pi_theoretical", "pi_curves_theoretical",
    function() pi_theoretical_reactive(), w = 9, h = 6,
    ps_h    = function() if (is_cmp(input$cr_model)) 6.0 else 4.6,
    ps_base = function() if (is_cmp(input$cr_model)) PUB_BASE_GRID
              else PUB_BASE_1)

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
    # The D-LORD is optimal on [x_L, MTD] and solve_dlord() never sees x_U, so
    # an MTD above dmax is a displayable design, not an error — plot_sensitivity()
    # widens the axis and captions the overrun. Shipped Scenario C is this case.
    # Only MTD <= x_L is fatal: that leaves no restricted domain to optimise over.
    validate(
      need(is.finite(mtd) && mtd > x_L,
           sprintf("MTD (%.2f) must lie strictly above dmin (%.2f).", mtd, x_L))
    )
    # Some theta/model pairs have no D-optimal design at all — M3's efficacy
    # information diverges where its link's support begins, so if that point
    # falls inside [x_L, MTD] the supremum of |M| is unbounded and not attained.
    # solve_dlord() signals that rather than returning a meaningless "best so
    # far"; surface its explanation as a validation message instead of letting
    # a raw error reach the plot panel.
    mdl <- input$cr_model %||% "M1"
    res <- tryCatch(
      if (is_cmp(mdl)) {
        # Comparison: 2x2 grid, one panel per model, drawn for the design in
        # that model's table (paper Figure 2). Defaults are the D-LORDs, so out
        # of the box this is the paper's optimality confirmation; edit a table
        # and the curve rising above 0 is the honest answer that the design you
        # entered is not D-optimal. A model that cannot be drawn at all — an
        # unusable table, or a theta whose efficacy information has a pole
        # inside the domain — keeps its panel and prints the reason there,
        # rather than vanishing or sinking the whole grid.
        plot_sensitivity_grid(
          theta_true = theta, x_L = x_L, x_U = x_U,
          Gamma = Gamma, Delta = input$Delta %||% 0.2,
          designs = lapply(designs_cmp(), function(d) {
            p <- design_problem(d)
            if (is.null(p)) d else list(error = p)
          })
        )
      } else {
        plot_sensitivity(
          theta_true = theta,
          x_L        = x_L,
          x_U        = x_U,
          Gamma      = Gamma,
          Delta      = input$Delta %||% 0.2,
          model      = mdl
        )
      },
      dlord_illposed = function(e) conditionMessage(e)
    )
    if (is.character(res)) validate(need(FALSE, res))
    res
  })

  output$sensitivity_plot <- renderPlotZ({
    .screen_scale(sensitivity_reactive(), is_cmp(input$cr_model))
  })

  add_figure_downloads(
    "sensitivity", "sensitivity_function",
    function() sensitivity_reactive(), w = 9, h = 6,
    ps_h    = function() if (is_cmp(input$cr_model)) 5.4 else 4.6,
    ps_base = function() if (is_cmp(input$cr_model)) PUB_BASE_GRID
              else PUB_BASE_1)

  # ---- Results storage ----
  results_rv <- reactiveValues(
    combined     = NULL,
    oc           = NULL,
    theta_true   = NULL,
    true_targets = NULL,
    model        = default_model,
    # The |target| cap this run was given. Held here rather than read from
    # input$stability_lim at draw time because the input is live: editing the
    # box after a run must not relabel a figure that was produced under the old
    # value. It applies to both methods alike.
    stability_lim = NULL,
    # Populated only by a Model Comparison run: per-model results plus the
    # model-tagged frames the grid plots consume. NULL in single-model mode,
    # which is how the renderers below tell the two apart.
    cmp          = NULL,
    log          = "",
    # The (method, n) summaries Figures 3 and 4 are drawn from, computed once at
    # the end of a run instead of re-derived from `combined` on every method
    # toggle. This is what lets the Outputs cache exist at all: `combined` is
    # replicate-level and far too large to store, while these are tens of rows.
    summ         = NULL,
    # The methods the run actually covered. Kept separately because the display
    # radio below used to read them off `combined`, which a cache restore leaves
    # NULL — the radio would then vanish while Shiny held on to its last value.
    methods      = NULL,
    # Outputs-cache bookkeeping: the input fingerprint these results were
    # produced under, when they were produced (display string and ISO), and
    # where they are cached. Declared here rather than created on the fly so
    # every consumer can read them without an existence check.
    fingerprint  = NULL,
    created      = NULL,
    created_iso  = NULL,
    cache_path   = NULL,
    cache_named  = FALSE,
    # Populated by a run that included the Uniform arm; NULL otherwise. Assigned
    # further down rather than only here, but listed so the field is never a
    # surprise.
    design_cmp   = NULL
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
      showNotification("Select at least one step (MLE or FMLE).",
                       type = "error"); return()
    }
    est_methods <- intersect(c("MLE", "FMLE"), steps)   # ordered

    # Every caveat this run raises, kept as text so the report can repeat it.
    # On screen these are transient toasts that expire long before a big run
    # finishes; a report that omitted them would present the numbers as
    # unqualified when the user had in fact been warned about them.
    #
    # Only WARNINGS go through here. The type = "error" validators all return()
    # before any simulation starts, so there is no run for them to annotate.
    run_notes <- character(0)
    note <- function(msg, duration = 10) {
      run_notes <<- c(run_notes, msg)
      showNotification(msg, type = "warning", duration = duration)
    }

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

    # Which efficacy links this run covers. CMP_KEY is not a registry key, so
    # it must be expanded here — passing it to resolve_model() would silently
    # fall back to M1 and quietly simulate the wrong thing.
    cmp        <- is_cmp(input$cr_model)
    run_models <- if (cmp) names(CR_MODELS) else input$cr_model

    # --- Validation: the implied therapeutic window must be well-ordered ---
    # LORDs restrict candidate doses to [MinED, MTD] and expect OBD inside it;
    # some theta/Gamma/Delta combinations do not satisfy MinED <= OBD <= MTD
    # (or fail to solve for one of the three at all). MED and OBD depend on the
    # efficacy link, so in comparison mode this is checked per model; MTD is
    # toxicity-only and therefore shared.
    targets_by_model <- lapply(run_models, function(mk)
      get_target_doses(inp$theta_true, Gamma = input$Gamma,
                       Delta = input$Delta, model = mk))
    names(targets_by_model) <- run_models
    unsolved <- run_models[vapply(targets_by_model, anyNA, logical(1))]
    if (cmp && length(unsolved) > 0 && length(unsolved) < length(run_models)) {
      note(
        sprintf(paste0("Could not solve for MinED/OBD/MTD for %s at the current ",
                       "theta/Gamma/Delta; %s excluded from the comparison."),
                paste(unsolved, collapse = ", "),
                if (length(unsolved) == 1) "it is" else "they are"))
      run_models       <- setdiff(run_models, unsolved)
      targets_by_model <- targets_by_model[run_models]
    }
    true_targets <- targets_by_model[[1]]
    if (anyNA(true_targets)) {
      showNotification(
        paste0("Could not solve for MinED/OBD/MTD at the current theta/",
               "Gamma/Delta (CR Model tab) — adjust them and try again."),
        type = "error", duration = 8)
      return()
    }
    # Warn, do NOT halt: a disordered window is a legitimate scenario, not a
    # malformed input. The shipped "Scenario D - all toxic" scenario (MinED=-1.017,
    # OBD=-1.800, MTD=0.113) is precisely that case — every dose is too toxic,
    # so no therapeutic window exists — and estimating theta there is still a
    # meaningful robustness check. Blocking it made a shipped scenario
    # impossible to run. Targets that cannot be solved at all (anyNA above) are
    # still a hard stop, since nothing downstream can use them.
    ord_tol  <- 1e-6
    ill_ord  <- run_models[vapply(run_models, function(mk) {
      tt <- targets_by_model[[mk]]
      !(tt["MinED"] <= tt["OBD"] + ord_tol && tt["OBD"] <= tt["MTD"] + ord_tol)
    }, logical(1))]
    if (length(ill_ord) > 0) {
      tt <- targets_by_model[[ill_ord[1]]]
      note(
        sprintf(paste0("MinED <= OBD <= MTD does not hold%s at the current ",
                       "theta/Gamma/Delta (e.g. %s: MinED=%.3f, OBD=%.3f, ",
                       "MTD=%.3f) — the therapeutic window is not well-ordered. ",
                       "Running anyway; interpret the target-dose summaries ",
                       "with care."),
               if (cmp) sprintf(" for %s", paste(ill_ord, collapse = ", ")) else "",
               ill_ord[1], tt["MinED"], tt["OBD"], tt["MTD"]))
    }

    # --- Validation: the design(s) on the 'CR Model doses' tab ---
    # Single-model mode checks the one table; comparison mode checks each
    # model's own. Both go through design_problem() so the rules cannot diverge.
    cmp_designs <- NULL
    if (!cmp) {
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
    } else {
      # Drop a model whose table is unusable rather than aborting the sweep —
      # the same treatment models with no solvable target doses already get.
      cmp_designs <- designs_cmp()
      probs <- vapply(run_models,
                      function(mk) design_problem(cmp_designs[[mk]]) %||% "",
                      character(1))
      bad_d <- run_models[nzchar(probs)]
      if (length(bad_d) == length(run_models)) {
        showNotification(
          sprintf("No usable design on any model's tab (%s: %s).",
                  bad_d[1], probs[[bad_d[1]]]),
          type = "error", duration = 10); return()
      }
      if (length(bad_d) > 0) {
        note(
          sprintf("Excluded from the comparison — %s. Fix on the CR Model doses tab.",
                  paste(sprintf("%s (%s)", bad_d, probs[bad_d]), collapse = "; ")),
          duration = 12)
        run_models       <- setdiff(run_models, bad_d)
        targets_by_model <- targets_by_model[run_models]
      }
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

    # Warn, do NOT halt (same rationale as the window-ordering warning above):
    # doses above the MTD mean the design is no longer "restricted" in the
    # paper's sense (Sec 3.1), but the run is still a meaningful robustness
    # check. Shipped "Scenario D - all toxic" is exactly this case — MTD=0.113,
    # so its 2.02 and 4.38 both sit above it. The D-Optimal button makes the
    # same point, but only when pressed; this covers a scenario that is loaded
    # and run without ever touching that button.
    # The MTD is toxicity-only and therefore shared across M1-M4, so comparison
    # mode checks each model's own table against the same bound. (This used to
    # be skipped in that mode, when the designs were solved rather than entered
    # and so could not exceed it by construction.)
    # A SEPARATE tolerance from ord_tol, which compares two exactly-computed
    # target doses. Here one side is a table value, and handsontable hands cells
    # back at its display format ("0.000") — so a dose stored exactly AT the MTD
    # comes back rounded up to half a unit in the last shown place. Every D-LORD
    # puts its top dose exactly at the MTD, so at ord_tol = 1e-6 the default
    # comparison tables warned that all four designs exceed it, by 3e-4. Half a
    # displayed unit is the smallest tolerance that cannot be a rounding echo.
    dose_tol <- 0.5 * 10^(-HIST_DP)
    over_msg <- function(x_k, label) {
      idx <- which(x_k > true_targets[["MTD"]] + dose_tol)
      if (length(idx) == 0) return(NULL)
      sprintf("%s%d of %d dose(s) exceed the MTD (%.3f): %s",
              label, length(idx), length(x_k), true_targets[["MTD"]],
              paste(sprintf("%.2f", x_k[idx]), collapse = ", "))
    }
    overs <- if (cmp) {
      Filter(Negate(is.null),
             lapply(run_models, function(mk)
               over_msg(cmp_designs[[mk]]$x, paste0(mk, ": "))))
    } else {
      Filter(Negate(is.null), list(over_msg(inp$x_k, "")))
    }
    if (length(overs) > 0) {
      note(paste0(paste(unlist(overs), collapse = ". "),
                  ". This is not a restricted design (D-LORD). Running anyway; ",
                  "interpret the target-dose summaries with care."))
    }

    n_cores_val <- if (input$n_cores == 0) NULL else input$n_cores
    n_steps     <- length(est_methods)
    log_buffer  <- character(0)

    # --- Uniform comparator arm (paper Section 3.3, Figures 6-8) ------------
    # One design serves every model: it is fixed by x_L and the MTD, and the
    # toxicity sub-model is shared across M1-M4. Solved once here so a failure
    # is reported before any simulation starts, and so the arm can be dropped
    # cleanly rather than aborting the whole run.
    want_uniform <- isTRUE(input$run_uniform) && length(est_methods) > 0
    uni_d <- NULL
    if (want_uniform) {
      uni_d <- tryCatch(
        uniform_design(inp$theta_true, x_L = input$x_L, Gamma = input$Gamma,
                       k = input$uniform_k),
        error = function(e) {
          note(paste("Uniform design skipped:", conditionMessage(e)))
          NULL
        })
      want_uniform <- !is.null(uni_d)
    }
    # Named list of arms; every model is simulated on each. "Optimal" is the
    # paper's word for the D-LORD arm — in comparison mode it genuinely is one
    # (solved per model below); in single-model mode it is whatever design the
    # Doses tab holds, which the tab's help text spells out.
    n_arms <- 1L + as.integer(want_uniform)

    # Weight of one dataset-generation pass relative to one estimation pass,
    # for the progress bar only. Generation costs far less CPU than estimation,
    # but it runs SEQUENTIALLY in this process while estimation is spread over
    # the workers — so its share of WALL time is much larger than its share of
    # work, and at a big N_sim it is long enough to look like a hang. This buys
    # it a visible slice of the bar; it is a felt-duration estimate, not an
    # accounting of cost.
    GEN_SHARE <- 0.25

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
          # Run one (model, design) cell: generate its data, then estimate with
          # every ticked method. Shared by the comparison and single-model
          # branches below and by the Uniform arm, so all three stay in step —
          # in particular they all pass the SAME seed, which keeps a run
          # reproducible without making the two designs see the same data
          # (they cannot: different doses and allocation).
          # `units` is the whole run's work expressed in method-passes (see
          # GEN_SHARE), so both phases advance the same single bar.
          run_arm <- function(mk, d, design_label, units) {
            gen_step <- GEN_SHARE / units
            est_step <- 1 / units
            # Name the arm only when there IS more than one. With the Uniform
            # comparison off — the default — every cell would otherwise be
            # labelled "Optimal", which discriminates nothing; and in
            # single-model mode it would be a claim we cannot make, since that
            # arm is whatever design the Doses tab holds and is a D-LORD only
            # if "D-Optimal" was pressed.
            what <- if (n_arms > 1L) paste0(mk, " / ", design_label) else mk
            # Report BEFORE the first chunk as well: with a small N_sim the
            # callback might not fire before generation is over, and the bar
            # would still show the previous phase's text.
            incProgress(0, detail = sprintf("%s - generating data", what))
            sd_mk <- pregenerate_datasets(
              N_sim = input$N_sim, n_sizes = inp$n_sizes, x_k = d$x,
              rho_k = d$rho, theta_true = inp$theta_true,
              model = mk, seed = input$seed,
              progress_callback = function(n_done, n_val) {
                incProgress(n_done * gen_step,
                            detail = sprintf("%s - generating data (n = %d)",
                                             what, n_val))
              }
            )
            comb <- bind_rows(lapply(est_methods, function(m) {
              incProgress(0, detail = sprintf("%s - %s", what, m))
              run_simulation(
                method = m, sim_data = sd_mk, x_k = d$x,
                theta_true = inp$theta_true, Gamma = input$Gamma,
                Delta = input$Delta, stability_lim = input$stability_lim,
                n_cores = n_cores_val, model = mk,
                progress_callback = function(n_done) {
                  incProgress(n_done * est_step)
                }
              )
            }))
            # Deliberately NOT tagged with `design` here: the Optimal frame is
            # what every existing tab reads, and an extra column would ride
            # along into results_rv$combined. summarise_arm() attaches the tag
            # to the summaries instead, which is the only place it is needed.
            comb
          }

          # Summaries for the Section 3.3 tabs, tagged with both grouping
          # variables. Reuses the same three engine functions the Figure 3-5
          # tabs call, so the two families cannot drift apart.
          summarise_arm <- function(comb, mk, design_label) {
            tag <- function(d) { d$model <- mk; d$design <- design_label; d }
            list(
              exist = tag(compute_existence(comb)),
              rmse  = tag(compute_rmse_theta(comb, inp$theta_true)),
              oc    = tag(compute_oc(comb, inp$theta_true, Gamma = input$Gamma,
                                     Delta = input$Delta, model = mk))
            )
          }
          uni_parts <- list()
          # ---- Model Comparison: sweep M1-M4, each on its OWN design ----
          # Paper Sec 3.2 simulates "a trial using D-LORD for the given model",
          # so the design is per model rather than shared. Those designs come
          # from the four tables on the CR Model doses tab, which default to the
          # paper's Figure 1 D-LORDs and which a scenario can override — the run
          # never re-solves behind the user's back, so what the tables show, the
          # π-curve bars show, and the simulation uses are the same three things.
          # Models whose table failed validation were already dropped from
          # run_models above.
          if (cmp && length(est_methods) > 0) {
            usable <- run_models

            # Total work in replicate-passes: every (model, arm) cell runs one
            # generation pass (weighted GEN_SHARE) plus one estimation pass per
            # ticked method.
            est_total_reps <- input$N_sim * length(inp$n_sizes)
            units <- est_total_reps * length(usable) * n_arms *
                     (n_steps + GEN_SHARE)
            per <- lapply(usable, function(mk) {
              d    <- cmp_designs[[mk]]
              comb <- run_arm(mk, d, "Optimal", units)
              if (want_uniform) {
                uc <- run_arm(mk, uni_d, "Uniform", units)
                uni_parts[[length(uni_parts) + 1]] <<-
                  summarise_arm(uc, mk, "Uniform")
                uni_parts[[length(uni_parts) + 1]] <<-
                  summarise_arm(comb, mk, "Optimal")
              }
              list(
                model   = mk,
                design  = d,
                combined = comb,
                oc      = compute_oc(comb, inp$theta_true, Gamma = input$Gamma,
                                     Delta = input$Delta, model = mk),
                rmse    = compute_rmse_theta(comb, inp$theta_true),
                exist   = compute_existence(comb),
                targets = targets_by_model[[mk]]
              )
            })
            names(per) <- usable
            tag <- function(field) bind_rows(lapply(per, function(z) {
              d <- z[[field]]; d$model <- z$model; d
            }))
            results_rv$cmp <- list(
              per      = per,
              oc_all   = tag("oc"),
              rmse_all = tag("rmse"),
              exist_all= tag("exist"),
              designs  = lapply(per, `[[`, "design"),
              dropped  = setdiff(MODEL_KEYS, usable),
              reasons  = setNames(rep("no usable design or target doses",
                                      length(setdiff(MODEL_KEYS, usable))),
                                  setdiff(MODEL_KEYS, usable))
            )
            results_rv$combined     <- bind_rows(lapply(per, function(z) {
              z$combined$model <- z$model; z$combined
            }))
            results_rv$oc           <- results_rv$cmp$oc_all
            results_rv$theta_true   <- inp$theta_true
            results_rv$model        <- CMP_KEY
            results_rv$true_targets <- targets_by_model[[usable[1]]]
            results_rv$stability_lim <- input$stability_lim
            # Any exclusion was already reported at the point it was decided
            # (unsolvable target doses, or an unusable design table), with the
            # specific reason — no second, vaguer notification here.
          }

          # ---- Fixed-design MLE / FMLE estimation study (single model) ----
          if (!cmp && length(est_methods) > 0) {
            # run_arm() pre-generates all Monte Carlo datasets ONCE, under the
            # user's seed, before any parallel work; MLE and FMLE then estimate
            # from the SAME data (paired), reproducible regardless of worker
            # count. The Uniform arm gets its own datasets — it has to, since
            # its doses and allocation differ — under the same seed.
            # Denominator for the incremental callbacks inside run_arm(): the
            # run's total work in replicate-passes, generation included. Each
            # chunk (see progress_chunk in pregenerate_datasets, and
            # .progress_chunk_for() for the estimation side, which sizes itself
            # from N_sim) advances the bar by its share, instead of a whole
            # slice landing in one jump when a phase finishes.
            est_total_reps <- input$N_sim * length(inp$n_sizes)
            units <- est_total_reps * n_arms * (n_steps + GEN_SHARE)
            mk    <- input$cr_model
            combined <- run_arm(mk, list(x = inp$x_k, rho = inp$rho_k),
                                "Optimal", units)
            if (want_uniform) {
              uc <- run_arm(mk, uni_d, "Uniform", units)
              uni_parts <- list(summarise_arm(combined, mk, "Optimal"),
                                summarise_arm(uc,       mk, "Uniform"))
            }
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
            results_rv$stability_lim <- input$stability_lim
          }

          # ---- Section 3.3 (Figures 6-8): Optimal vs Uniform ----------------
          # Kept in its own slot, NOT row-bound into results_rv$combined:
          # every Figure 1-5 tab filters that frame, and pooling two designs
          # into it would silently change all of them. Cleared when the arm was
          # not run, so a previous run's comparison cannot linger behind a
          # result it does not belong to.
          results_rv$design_cmp <- if (length(uni_parts) > 0) {
            gather <- function(field)
              bind_rows(lapply(uni_parts, `[[`, field))
            list(exist_all = gather("exist"),
                 rmse_all  = gather("rmse"),
                 oc_all    = gather("oc"),
                 uniform   = uni_d)
          } else NULL
        },
        message = function(m) {
          log_buffer <<- c(log_buffer, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })

    results_rv$log <- paste(log_buffer, collapse = "")

    # ---- Figure 3/4 summaries, and the Outputs cache ----------------------
    # BEFORE the optional report, which is slow and opt-in: the cache must not
    # be hostage to it. .by_model_of() rather than .by_model() so this does not
    # depend on results_rv$model having been assigned in a particular order.
    #
    # NOTHING here may throw. This is inside observeEvent(input$run), and an
    # unhandled observer error ENDS THE SHINY SESSION — see report_generate()'s
    # own comment on the same rule. The results are already in results_rv, so
    # every failure below costs the cache and nothing else.
    if (!is.null(results_rv$combined)) {
      results_rv$methods <- sort(unique(as.character(results_rv$combined$method)))
      results_rv$summ <- list(
        existence = .by_model_of(results_rv$combined, compute_existence,
                                 results_rv$model),
        rmse      = .by_model_of(results_rv$combined,
                                 function(d) compute_rmse_theta(d, inp$theta_true),
                                 results_rv$model)
      )
      tryCatch(out_save_run(), error = function(e)
        showNotification(paste("Outputs not cached:", conditionMessage(e)),
                         type = "warning", duration = 8))
    }

    showNotification("Simulation complete.", type = "message")

    # ---- Optional PDF report (Simulation tab checkbox) --------------------
    # LAST, and only after the results are in results_rv: a report that fails
    # must not cost a simulation that succeeded. report_generate() swallows
    # everything and reports through notifications — see its own comment on why
    # nothing here may throw.
    if (isTRUE(input$make_report) && !is.null(results_rv$combined)) {
      # Designs arrive as solve_dlord()-shaped lists (x, rho, mtd) in comparison
      # mode and as two parsed vectors in single-model mode; the templates want
      # one shape, so normalize here rather than branching in the Rmd.
      as_design_df <- function(d) data.frame(dose = d$x, rho = d$rho)
      report_generate(
        run = list(
          n_sizes = inp$n_sizes, workers = n_workers,
          methods = est_methods, want_uniform = want_uniform,
          uniform = uni_d,
          designs = if (cmp) lapply(cmp_designs[run_models], as_design_df)
                    else data.frame(dose = inp$x_k, rho = inp$rho_k),
          targets = targets_by_model,
          models  = run_models,
          dropped = if (cmp) setdiff(MODEL_KEYS, run_models) else character(0),
          notes   = run_notes
        )
      )
    }
  })
  
  # ---- Display-method selector (only meaningful when BOTH were run) ----
  # Reads results_rv$methods, NOT unique(results_rv$combined$method): outputs
  # restored from the Outputs cache carry no replicate-level frame, and gating on
  # `combined` made the radio DISAPPEAR after a cache load while Shiny kept
  # input$display_method at its last value — so a run of both methods could come
  # back showing MLE only, with no control on screen to change it. That is the
  # same stale-selection trap filter_methods() guards against below.
  output$display_method_ui <- renderUI({
    req(results_rv$methods)
    if (length(results_rv$methods) < 2) return(NULL)
    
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
    if (sel == "BOTH" || is.null(df)) return(df)
    # The radio is rendered only when BOTH methods ran, but Shiny keeps its last
    # value after renderUI drops it. So "MLE only" can still be in force when the
    # next run is FMLE-only, and filtering on it would empty EVERY downstream
    # frame — which used to take the session down (see panel_keys() below).
    # A selection the results cannot honour is treated as no selection.
    if (!"method" %in% names(df) || !sel %in% df$method) return(df)
    dplyr::filter(df, method == sel)
  }
  
  oc_display       <- reactive(filter_methods(results_rv$oc))
  results_display  <- reactive(filter_methods(results_rv$combined))

  # The |target| cap to LABEL a figure with: the one the plotted run used, not
  # whatever is in the box right now. Falls back to the live input before the
  # first run, when there is no figure to mislabel anyway.
  run_stability_lim <- reactive(results_rv$stability_lim %||% input$stability_lim)
  
  # ---- OC table ----
  output$oc_table <- renderDT({
    req(oc_display())
    df <- oc_display() |>
      mutate(across(where(is.numeric), \(x) round(x, 4)))
    # Scrolled, not paged. In comparison mode this is 7 estimands x 2 methods x
    # every n x 4 models — several hundred rows — and reading one method
    # against the other meant walking pages to find the matching row. One
    # scrolling body under a frozen header keeps them together; the column
    # filters still narrow it.
    datatable(df,
              options = list(paging = FALSE, scrollX = TRUE, scrollY = "520px",
                             scrollCollapse = TRUE, dom = "ft"),
              filter = "top", rownames = FALSE)
  })
  
  # ---- Per-panel blocks: theta histograms, target histograms, empirical pi ----
  # These three are inherently single-model views (a histogram pooling four
  # different efficacy links would be meaningless), so in Model Comparison mode
  # each method splits further by model: one panel per (method, model) pair.
  # In single-model mode `model` is NA and the behaviour is exactly as before.
  # NOTE the mode test is is_cmp(results_rv$model), NOT the presence of a
  # `model` column: run_simulation() tags every row with its model regardless of
  # mode, so a column check is always TRUE and would push single-model runs down
  # the comparison path (grid plots, model-suffixed ids) by mistake.
  cmp_results <- reactive(isTRUE(is_cmp(results_rv$model)))

  panel_keys <- reactive({
    df <- results_display()
    req(df)
    if (cmp_results() && "model" %in% names(df)) {
      k <- unique(df[, c("method", "model")])
      k[order(k$model, k$method), , drop = FALSE]
    } else {
      # rep() rather than a scalar NA: data.frame() refuses to recycle a
      # length-1 column against a length-0 one and throws "arguments imply
      # differing number of rows: 0, 1". That throw lands inside the observe()
      # in register_panels(), and an unhandled observer error ENDS THE SESSION —
      # the browser freezes on stale output with no visible cause. Returning an
      # honest zero-row frame lets the req(nrow(k) > 0) guards do their job.
      m <- sort(unique(df$method))
      data.frame(method = m, model = rep(NA_character_, length(m)),
                 stringsAsFactors = FALSE)
    }
  })

  # Output id per panel. Model keys are alphanumeric registry keys, so pasting
  # them into an id needs no sanitising.
  panel_id <- function(prefix, meth, mdl)
    if (is.na(mdl)) paste0(prefix, "_plot_", meth)
    else            paste0(prefix, "_plot_", meth, "_", mdl)

  # Rows of `combined` / `oc` for one panel.
  panel_slice <- function(df, meth, mdl) {
    if (is.null(df)) return(NULL)
    out <- dplyr::filter(df, method == meth)
    if (!is.na(mdl) && "model" %in% names(out)) out <- dplyr::filter(out, model == mdl)
    out
  }

  # Registers the uiOutput and one renderPlot per panel. build(res, oc, mdl)
  # returns the ggplot for a single panel.
  register_panels <- function(prefix, height, build) {
    output[[paste0(prefix, "_plots_ui")]] <- renderUI({
      k <- panel_keys()
      req(nrow(k) > 0)
      do.call(tagList, lapply(seq_len(nrow(k)), function(i)
        plotOutput(panel_id(prefix, k$method[i], k$model[i]), height = height)))
    })
    observe({
      k <- panel_keys()
      req(nrow(k) > 0)
      for (i in seq_len(nrow(k))) local({
        meth <- k$method[i]
        mdl  <- k$model[i]
        output[[panel_id(prefix, meth, mdl)]] <- renderPlotZ({
          build(panel_slice(results_rv$combined, meth, mdl),
                panel_slice(results_rv$oc,       meth, mdl),
                mdl)
        })
      })
    })
  }

  register_panels("theta", "600px", function(res, oc, mdl) {
    plot_theta(res, oc, results_rv$theta_true)
  })

  register_panels("target", "600px", function(res, oc, mdl) {
    # True targets are per efficacy link (MED and OBD depend on G), so a
    # comparison panel must use its own model's, not the run-level ones.
    tt <- if (!is.na(mdl) && !is.null(results_rv$cmp))
            results_rv$cmp$per[[mdl]]$targets else results_rv$true_targets
    plot_targets(res, oc, tt)
  })

  register_panels("pi", "550px", function(res, oc, mdl) {
    # Likewise the design: in comparison mode each model was simulated on its
    # own D-LORD, so the reference doses come from that design, not the table.
    xk <- if (!is.na(mdl) && !is.null(results_rv$cmp))
            results_rv$cmp$designs[[mdl]]$x else parsed_inputs()$x_k
    plot_pi_curves(
      res,
      theta_true = results_rv$theta_true,
      Gamma      = input$Gamma,
      Delta      = input$Delta,
      x_k        = xk,
      band_lo    = input$band_range[1],
      band_hi    = input$band_range[2],
      model      = if (is.na(mdl)) results_rv$model else mdl
    )
  })
  
  # Stacks one panel per (method, model) when several are on show. cowplot is
  # optional, so without it only the first panel is exported — the same
  # behaviour as before, kept in one place for all three multi-panel figures.
  .stack <- function(plots) {
    if (length(plots) == 1 || !requireNamespace("cowplot", quietly = TRUE))
      plots[[1]]
    else cowplot::plot_grid(plotlist = plots, ncol = 1)
  }
  .n_stacked <- function(plots)
    if (length(plots) > 1 && requireNamespace("cowplot", quietly = TRUE))
      length(plots) else 1

  bld_pi <- function() {
    req(results_display())
    inp <- parsed_inputs()
    k   <- panel_keys()
    lapply(seq_len(nrow(k)), function(i) {
      meth <- k$method[i]; mdl <- k$model[i]
      xk <- if (!is.na(mdl) && !is.null(results_rv$cmp))
              results_rv$cmp$designs[[mdl]]$x else inp$x_k
      plot_pi_curves(
        panel_slice(results_rv$combined, meth, mdl),
        theta_true = results_rv$theta_true,
        Gamma = input$Gamma, Delta = input$Delta,
        x_k = xk,
        band_lo = input$band_range[1], band_hi = input$band_range[2],
        model = if (is.na(mdl)) results_rv$model else mdl
      )
    })
  }

  # A stacked figure grows downwards, so its height cannot be a constant. These
  # are written out rather than routed through add_figure_downloads(), which
  # assumes a fixed size.
  output$dl_pi_plot <- downloadHandler(
    filename = function() paste0("pi_curves_", Sys.Date(), ".png"),
    content  = function(file) {
      p <- bld_pi()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, 11), 11),
             width = 11, height = 7 * .n_stacked(p), dpi = 150)
    }
  )
  output$dl_pi_pdf <- downloadHandler(
    filename = function() paste0("pi_curves_", Sys.Date(), ".pdf"),
    content  = function(file) {
      p <- bld_pi()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, PUB_W)), device = .pub_dev(),
             width = PUB_W, height = 4.8 * .n_stacked(p),
             fallback_resolution = PUB_DPI)
    }
  )
  
  # ---- Section 3.2 sample-size curves (paper Figures 3-5) ----
  # Derived entirely from the run already in results_rv — no extra simulation.
  # They sit in the "CR Model simulation" group, so they honour the same
  # Both/MLE/FMLE switch as the rest of that group.
  # compute_rmse_theta()/compute_existence() group by (method, n) only, so in
  # comparison mode they must be applied PER MODEL and re-tagged — otherwise all
  # four links get pooled into one MSE matrix, which is silently meaningless.
  # Gated on cmp_results(), not on the column, for the reason noted above.
  #
  # Two forms of the same thing. The `_of` one takes the mode explicitly and
  # reads no reactive, so it can be called at the end of a run — where the
  # summaries are computed once — without depending on the assignment order of
  # results_rv$model. The reactive form is the one the renderers use.
  .by_model_of <- function(df, f, mdl) {
    if (!isTRUE(is_cmp(mdl)) || !("model" %in% names(df))) return(f(df))
    bind_rows(lapply(split(df, df$model), function(d) {
      out <- f(d); out$model <- d$model[1]; out
    }))
  }
  .by_model <- function(df, f) .by_model_of(df, f, results_rv$model)

  # Figures 3 and 4 read the SUMMARIES computed at the end of the run, not the
  # replicate-level frame. Filtering by method and then summarising is identical
  # to summarising and then filtering, because compute_existence() and
  # compute_rmse_theta() both group by (method, n) and `model` is orthogonal to
  # both — so this changes nothing about the numbers, and _regress.R asserts it.
  #
  # What it buys: the two frames survive in results_rv without `combined`, which
  # is what the Outputs cache stores. It also stops re-summarising 160,000 rows
  # every time the Both / MLE / FMLE radio moves.
  rmse_theta_df <- reactive({
    req(results_rv$summ$rmse)
    filter_methods(results_rv$summ$rmse)
  })

  existence_df <- reactive({
    req(results_rv$summ$existence)
    filter_methods(results_rv$summ$existence)
  })

  output$rmse_theta_plot <- renderPlotZ({
    d    <- rmse_theta_df()
    grid <- cmp_results() && "model" %in% names(d)
    .screen_scale(if (grid) plot_rmse_theta_grid(d)
                  else plot_rmse_theta(d, results_rv$model), grid)
  })

  output$rmse_targets_plot <- renderPlotZ({
    req(oc_display())
    d    <- oc_display()
    grid <- cmp_results() && "model" %in% names(d)
    .screen_scale(if (grid) plot_rmse_targets_grid(d)
                  else plot_rmse_targets(d, results_rv$model), grid)
  })

  # Figure 5's panels are square, so its height is a consequence of its layout:
  # three target rows in the sweep, one row for a single model. With the box
  # fixed at the sweep's height, the single-model form sat centred inside it
  # behind a screenful of white. Only the CONTAINER is re-emitted here — the
  # plot output itself stays registered once, so this is not the nested-render
  # trap described in CLAUDE.md.
  output$rmse_targets_plot_ui <- renderUI({
    d    <- oc_display()
    grid <- isTRUE(cmp_results()) && !is.null(d) && "model" %in% names(d)
    plotOutput("rmse_targets_plot", height = if (grid) "760px" else "520px")
  })

  output$existence_plot <- renderPlotZ({
    d    <- existence_df()
    grid <- cmp_results() && "model" %in% names(d)
    .screen_scale(if (grid) plot_existence_grid(d, run_stability_lim())
                  else plot_existence(d, results_rv$model,
                                      run_stability_lim()), grid)
  })

  # No existence_table output any more: Figure 3 labels every bar with its own
  # value, so the table under it repeated the plot line for line. The counts it
  # carried (N_Total, N_Ascertained) are on the MLE vs FMLE tab, which reports
  # them with the rest of the operating characteristics.

  # ---- Paper Section 3.3, Figures 6-8: D-LORD vs Uniform design ------------
  # Fed from results_rv$design_cmp, which only exists when the run included the
  # Uniform arm. Each frame carries `design` on top of model/method/n, and goes
  # through the same filter_methods() the Figure 3-5 tabs use so the
  # "Show outputs for" radio applies here too.
  design_cmp_df <- function(field) {
    dc <- results_rv$design_cmp
    if (is.null(dc)) return(NULL)
    filter_methods(dc[[field]])
  }

  # Shown in place of a plot when the arm was not run. A note rather than an
  # error: not having run it is the default state, not a failure.
  design_cmp_note <- function() {
    if (!is.null(results_rv$design_cmp)) return(NULL)
    div(class = "alert alert-info", style = "margin-bottom:12px;",
        "No Uniform-design arm in the last run. Tick ",
        strong("Also run the Uniform design"),
        " on the Simulation tab and re-run to populate this tab.")
  }
  output$existence_designs_plot_note    <- renderUI(design_cmp_note())
  output$rmse_theta_designs_plot_note   <- renderUI(design_cmp_note())
  output$rmse_targets_designs_plot_note <- renderUI(design_cmp_note())

  # Figure 6 is one figure PER METHOD, not one figure with a method facet row.
  # Both are registered up front — registering outputs lazily from inside an
  # observer is the trap CLAUDE.md describes — and the UI below shows only the
  # methods the run actually produced.
  .design_methods <- reactive({
    d <- design_cmp_df("exist_all")
    if (is.null(d)) character(0) else intersect(METHOD_LEVELS, unique(d$method))
  })

  for (mm in METHOD_LEVELS) local({
    m <- mm
    fig <- function() { req(design_cmp_df("exist_all"))
                        plot_existence_designs(design_cmp_df("exist_all"),
                                               run_stability_lim(), method = m) }
    output[[paste0("existence_designs_plot_", m)]] <- renderPlotZ({
      .screen_grid(fig())
    })
    # Same geometry as Figure 3's sweep: one row of model panels, so the same
    # width-to-height proportions.
    add_figure_downloads(
      paste0("existence_designs_", m),
      paste0("fig6_existence_designs_", m),
      fig, w = 9, h = 5.5, ps_h = 4.6, ps_base = PUB_BASE_GRID)
  })

  # The method is named HERE, in the page, rather than on the figure — so it is
  # visible while reading and absent from the exported file. .designs_blocks()
  # is defined with Figures 7 and 8 below; it is only called at render time.
  output$existence_designs_blocks <- renderUI(
    .designs_blocks("existence_designs", "480px"))

  # Figures 7 and 8, split by method the same way — see the Figure 6 block
  # above. Their panels have fixed aspects (2:1 and square), so the frame is a
  # consequence of the layout: with four models the sweep grid, with one the
  # transposed single row, and the export sizes differ accordingly.
  .designs_one_model <- function(field) {
    d <- design_cmp_df(field)
    is.null(d) || length(unique(d$model)) <= 1
  }

  for (mm in METHOD_LEVELS) local({
    m <- mm

    fig7 <- function() { req(design_cmp_df("rmse_all"))
                         plot_rmse_theta_designs(design_cmp_df("rmse_all"),
                                                 method = m) }
    output[[paste0("rmse_theta_designs_plot_", m)]] <- renderPlotZ({
      .screen_grid(fig7())
    })
    add_figure_downloads(
      paste0("rmse_theta_designs_", m), paste0("fig7_rmse_theta_designs_", m),
      fig7, w = 9, h = 9.1, ps_h = 6.6, ps_base = PUB_BASE_GRID)

    fig8 <- function() { req(design_cmp_df("oc_all"))
                         plot_rmse_targets_designs(design_cmp_df("oc_all"),
                                                   method = m) }
    output[[paste0("rmse_targets_designs_plot_", m)]] <- renderPlotZ({
      .screen_grid(fig8())
    })
    add_figure_downloads(
      paste0("rmse_targets_designs_", m),
      paste0("fig8_rmse_targets_designs_", m),
      fig8, w = 9,
      h    = function() if (.designs_one_model("oc_all")) 4.15 else 7.1,
      ps_h = function() if (.designs_one_model("oc_all")) 3.2  else 5.3,
      ps_base = PUB_BASE_GRID)
  })

  # One block per method for each: heading, plot, then that method's buttons.
  .designs_blocks <- function(id, height) {
    ms <- .design_methods()
    if (!length(ms)) return(NULL)
    tagList(lapply(ms, function(m) tagList(
      h5(paste0("Method: ", m)),
      plotOutput(paste0(id, "_plot_", m), height = height),
      br(),
      downloadButton(paste0("dl_", id, "_", m, "_plot"),
                     paste0("Download ", m, " as PNG"), class = "btn-sm"),
      downloadButton(paste0("dl_", id, "_", m, "_pdf"),
                     paste0("Download ", m, " as PDF"), class = "btn-sm"),
      br(), br()
    )))
  }
  output$rmse_theta_designs_blocks <- renderUI(
    .designs_blocks("rmse_theta_designs", "900px"))
  output$rmse_targets_designs_blocks <- renderUI(
    .designs_blocks("rmse_targets_designs",
                    if (.designs_one_model("oc_all")) "520px" else "760px"))

  # These three branch on comparison mode exactly as their renderPlot does.
  # Without the branch a sweep exported the single-model builder over a
  # four-model frame, silently overplotting all four links onto one unfacetted
  # panel — wrong on screen, and worse in a submitted figure.
  add_figure_downloads(
    "rmse_theta", "rmse_theta",
    function() { d <- rmse_theta_df()
                 if (cmp_results() && "model" %in% names(d))
                   plot_rmse_theta_grid(d)
                 else plot_rmse_theta(d, results_rv$model) },
    # Figure 4's panels have a FIXED 2:1 aspect, so the page shape is no longer
    # free: too short and ggplot shrinks the panels to fit and centres them,
    # leaving white bands down both sides. Both modes fill the same frame — the
    # sweep is 4x2 panels, the single model 2x1 of the same shape.
    w = 9, h = 9.1,
    ps_h    = 6.6,
    ps_base = function() if (cmp_results()) PUB_BASE_GRID else PUB_BASE_1)

  add_figure_downloads(
    "rmse_targets", "rmse_targets",
    function() { req(oc_display()); d <- oc_display()
                 if (cmp_results() && "model" %in% names(d))
                   plot_rmse_targets_grid(d)
                 else plot_rmse_targets(d, results_rv$model) },
    # Square panels, so the shape follows the layout: 3 rows x 4 models in the
    # sweep, one row of 3 targets for a single model. Undersize the height and
    # ggplot letterboxes rather than stretching.
    w = 9,
    h       = function() if (cmp_results()) 7.1 else 4.15,
    ps_h    = function() if (cmp_results()) 5.3 else 3.2,
    ps_base = function() if (cmp_results()) PUB_BASE_GRID else PUB_BASE_1)

  add_figure_downloads(
    "existence", "pr_estimate_exists",
    function() { d <- existence_df()
                 if (cmp_results() && "model" %in% names(d))
                   plot_existence_grid(d, run_stability_lim())
                 else plot_existence(d, results_rv$model, run_stability_lim()) },
    w = 9, h = 5.5,
    ps_h    = function() if (cmp_results()) 4.6 else 4.2,
    ps_base = function() if (cmp_results()) PUB_BASE_GRID else PUB_BASE_1)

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
  
  bld_theta <- function() {
    req(results_display())
    lapply(unique(results_display()$method), function(m) {
      res_m <- dplyr::filter(results_rv$combined, method == m)
      oc_m  <- dplyr::filter(results_rv$oc,       method == m)
      plot_theta(res_m, oc_m, results_rv$theta_true)
    })
  }
  output$dl_theta_plot <- downloadHandler(
    filename = function() paste0("theta_plot_", Sys.Date(), ".png"),
    content  = function(file) {
      p <- bld_theta()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, 10), 10),
             width = 10, height = 7 * .n_stacked(p), dpi = 150)
    }
  )
  output$dl_theta_pdf <- downloadHandler(
    filename = function() paste0("theta_plot_", Sys.Date(), ".pdf"),
    content  = function(file) {
      p <- bld_theta()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, PUB_W)), device = .pub_dev(),
             width = PUB_W, height = 5.0 * .n_stacked(p),
             fallback_resolution = PUB_DPI)
    }
  )
  
  bld_target <- function() {
    req(results_display())
    lapply(unique(results_display()$method), function(m) {
      res_m <- dplyr::filter(results_rv$combined, method == m)
      oc_m  <- dplyr::filter(results_rv$oc,       method == m)
      plot_targets(res_m, oc_m, results_rv$true_targets)
    })
  }
  output$dl_target_plot <- downloadHandler(
    filename = function() paste0("target_plot_", Sys.Date(), ".png"),
    content  = function(file) {
      p <- bld_target()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, 10), 10),
             width = 10, height = 7 * .n_stacked(p), dpi = 150)
    }
  )
  output$dl_target_pdf <- downloadHandler(
    filename = function() paste0("target_plot_", Sys.Date(), ".pdf"),
    content  = function(file) {
      p <- bld_target()
      ggsave(file, .pub_text(.stack(p), .export_base(PUB_BASE_1, PUB_W)), device = .pub_dev(),
             width = PUB_W, height = 5.0 * .n_stacked(p),
             fallback_resolution = PUB_DPI)
    }
  )

  # ===========================================================================
  # Per-run PDF report ("Generate report for this run", Simulation tab)
  # ===========================================================================
  # Rmd -> HTML (CSS Paged Media) -> PDF, printed by headless Chrome or Edge.
  # NOT through LaTeX: a TeX distribution is a ~200 MB install that most
  # machines running this app will not have, whereas a Chromium-family browser
  # is already there on every desktop platform. pandoc is still required (it is
  # what turns the Rmd into HTML) and is NOT on PATH on a typical R install, so
  # report_pandoc_ok() goes looking for the copy RStudio and Quarto ship.
  #
  # The templates live in Reports/_templates and read a single `report_data`
  # list — no engine globals, no reactives. See the header of
  # report_single.Rmd for why that contract is worth keeping.

  REPORT_DIR <- "Reports"
  report_dir <- function() {
    if (!dir.exists(REPORT_DIR)) dir.create(REPORT_DIR, showWarnings = FALSE)
    REPORT_DIR
  }
  report_tpl_dir <- function() file.path(REPORT_DIR, "_templates")

  # Names the report after the scenario it came from, with the mode token
  # rewritten to the mode that was actually RUN.
  #
  # Why rewrite rather than take the name verbatim: nothing stops a user
  # loading "Scenario A - realistic - M1" and then switching to Model
  # Comparison before pressing Run. Verbatim naming produced
  # "Scenario A - realistic - M1_<ts>.pdf" for a document whose every figure
  # sweeps M1-M4 — a filename contradicting its own contents. Substituting the
  # run's mode keeps the shipped "<name> - <mode>" convention and makes the
  # filename true. The same string is used as the report's subtitle, so the two
  # cannot disagree.
  report_scenario_name <- function() {
    nm <- input$scenario_sel %||% SCEN_NONE
    if (!nzchar(nm) || identical(nm, SCEN_NONE)) nm <- "Unsaved"
    mode <- if (isTRUE(is_cmp(results_rv$model))) "M1-M4" else results_rv$model
    base <- sub(sprintf(" - (%s|M1-M4)$", paste(MODEL_KEYS, collapse = "|")),
                "", nm)
    paste0(base, " - ", mode)
  }

  # Places pandoc hides when it is not on PATH. rmarkdown only looks at PATH and
  # RSTUDIO_PANDOC, and RSTUDIO_PANDOC is set by the RStudio IDE — so an app
  # launched with `Rscript` or `shiny::runApp()` from a plain R session finds
  # nothing, even on a machine with RStudio installed. Each entry is tried in
  # turn and the first that yields a working pandoc wins.
  report_pandoc_dirs <- function() {
    pf  <- Sys.getenv("ProgramFiles")
    c(Sys.getenv("RSTUDIO_PANDOC"),
      file.path(pf, "RStudio/resources/app/bin/quarto/bin/tools"),
      file.path(pf, "RStudio/bin/quarto/bin/tools"),
      file.path(pf, "RStudio/bin/pandoc"),
      file.path(pf, "Quarto/bin/tools"),
      file.path(Sys.getenv("LOCALAPPDATA"), "Pandoc"),
      file.path(pf, "Pandoc"),
      "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools",
      "/Applications/RStudio.app/Contents/Resources/app/bin/pandoc",
      "/usr/lib/rstudio/resources/app/bin/quarto/bin/tools",
      "/usr/lib/rstudio-server/resources/app/bin/quarto/bin/tools",
      "/usr/local/bin", "/opt/homebrew/bin", "/usr/bin")
  }
  report_pandoc_ok <- function() {
    if (rmarkdown::pandoc_available()) return(TRUE)
    for (d in report_pandoc_dirs()) {
      if (!nzchar(d) || !dir.exists(d)) next
      try(rmarkdown::find_pandoc(cache = FALSE, dir = d), silent = TRUE)
      if (rmarkdown::pandoc_available()) return(TRUE)
    }
    FALSE
  }

  # NULL rather than an error when no browser exists, so the caller can fall
  # back to leaving the HTML behind instead of losing the report entirely.
  report_browser <- function() {
    # PAGEDOWN_CHROME first and as the LAST word: it is the documented way to
    # point at a specific browser, and pagedown::find_chrome() does not read it
    # on Windows — it goes straight to the registry, so an override was being
    # silently ignored. If it is set but does not exist, return NULL rather
    # than quietly substituting some other browser: the user named one.
    env <- Sys.getenv("PAGEDOWN_CHROME")
    if (nzchar(env)) return(if (file.exists(env)) env else NULL)
    b <- tryCatch(pagedown::find_chrome(), error = function(e) NULL)
    if (!is.null(b) && nzchar(b)) return(b)
    cand <- c(file.path(Sys.getenv("ProgramFiles(x86)"),
                        "Microsoft/Edge/Application/msedge.exe"),
              file.path(Sys.getenv("ProgramFiles"),
                        "Microsoft/Edge/Application/msedge.exe"),
              "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
              "/usr/bin/chromium", "/usr/bin/chromium-browser",
              "/usr/bin/microsoft-edge")
    hit <- cand[file.exists(cand)]
    if (length(hit) > 0) hit[1] else NULL
  }

  #' Is the browser looking at this app running on the same machine as R?
  #'
  #' The app is normally started with runApp() on 127.0.0.1 and the two are the
  #' same machine, which is what makes "open the report" mean anything. Served
  #' from a host, they are not: R would open a PDF viewer on the SERVER, where
  #' nobody is sitting, and on a headless box the call can block. So the open
  #' is gated on the client being local rather than assumed.
  client_is_local <- function() {
    h <- session$clientData$url_hostname
    !is.null(h) && h %in% c("127.0.0.1", "localhost", "::1", "[::1]")
  }

  #' Hand a file to the OS to open with whatever application owns that type
  #'
  #' shell.exec() on Windows rather than browseURL(): browseURL routes through
  #' the default BROWSER, which opens a PDF in a browser tab. shell.exec()
  #' follows the file association, so the PDF lands in whatever the user set as
  #' their PDF reader — which is what was asked for.
  #'
  #' Never allowed to throw. This runs at the tail of the run observer, and an
  #' error escaping an observer ends the Shiny session; a report that was
  #' written and saved must not be reported as a failure because a viewer is
  #' missing. Returns TRUE only if the handoff itself succeeded.
  open_in_default_app <- function(path) {
    if (!file.exists(path)) return(FALSE)
    ok <- try({
      p <- normalizePath(path, mustWork = TRUE)
      if (.Platform$OS.type == "windows") {
        shell.exec(p)
      } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
        system2("open", shQuote(p), wait = FALSE)
      } else {
        system2("xdg-open", shQuote(p), wait = FALSE,
                stdout = FALSE, stderr = FALSE)
      }
      TRUE
    }, silent = TRUE)
    isTRUE(ok)
  }

  # ---- Figures and tables for the report -----------------------------------
  # Deliberately does NOT go through filter_methods(): that helper serves the
  # "Show outputs for" radio, which is a property of the current VIEW. The
  # report documents the RUN, so it always carries every method that was run.
  # Everything else — the grid-vs-plain choice, .by_model() — is the same logic
  # the renderPlot outputs above use, so the figures are the ones on screen.
  #
  # Each plot is built defensively: pi_theoretical_reactive() and
  # sensitivity_reactive() end in validate(), which throws outside a render
  # context, and a design the GET solver cannot handle raises dlord_illposed.
  # A missing figure drops its section from the report; it does not sink it.
  report_figures <- function() {
    safe <- function(expr) tryCatch(force(expr), error = function(e) NULL)
    grid <- isTRUE(is_cmp(results_rv$model))
    # Figures 6-8 are one figure per method: build the named list the template
    # loops over, in run order rather than whatever order the frame happens to
    # carry.
    .by_method <- function(d, f) {
      ms <- intersect(METHOD_LEVELS, unique(d$method))
      setNames(lapply(ms, function(m) f(d, m)), ms)
    }

    # The same frames the screen draws, read rather than recomputed: report,
    # screen and Outputs cache are then the same numbers by construction instead
    # of by three copies of the same two calls agreeing.
    exist_df <- results_rv$summ$existence
    rmse_df  <- results_rv$summ$rmse
    oc_df    <- results_rv$oc
    dc       <- results_rv$design_cmp
    # The cap the run used, for the figure subtitles. report_payload() reads
    # run_stability_lim() again for the settings row — `lim` is local to this
    # function and is not in scope there.
    lim      <- run_stability_lim()

    list(
      plots = list(
        pi           = safe(pi_theoretical_reactive()),
        get          = safe(sensitivity_reactive()),
        existence    = safe(if (grid) plot_existence_grid(exist_df, lim)
                            else plot_existence(exist_df, results_rv$model,
                                                lim)),
        rmse_theta   = safe(if (grid) plot_rmse_theta_grid(rmse_df)
                            else plot_rmse_theta(rmse_df, results_rv$model)),
        rmse_targets = safe(if (grid) plot_rmse_targets_grid(oc_df)
                            else plot_rmse_targets(oc_df, results_rv$model)),
        # Named LISTS, one figure per method — the method is no longer a facet
        # row (Fig 6) or a linetype (Figs 7-8), so a single frame holding both
        # would overplot them. The template loops and heads each with its
        # method.
        existence_designs    = safe(if (!is.null(dc))
                                      .by_method(dc$exist_all, function(d, m)
                                        plot_existence_designs(d, lim, method = m))),
        rmse_theta_designs   = safe(if (!is.null(dc))
                                      .by_method(dc$rmse_all, function(d, m)
                                        plot_rmse_theta_designs(d, method = m))),
        rmse_targets_designs = safe(if (!is.null(dc))
                                      .by_method(dc$oc_all, function(d, m)
                                        plot_rmse_targets_designs(d, method = m)))
      ),
      tables = list(
        existence  = exist_df,
        rmse       = rmse_df,
        oc         = oc_df,
        design_cmp = dc
      )
    )
  }

  report_payload <- function(run, when) {
    ft   <- report_figures()
    cmpr <- isTRUE(is_cmp(results_rv$model))
    list(
      meta = list(
        scenario  = report_scenario_name(),
        when      = when,
        model     = results_rv$model,
        cmp       = cmpr,
        model_lab = if (cmpr) NA_character_
                    else .model_facet(results_rv$model),
        models    = run$models,
        dropped   = run$dropped,
        tpl_dir   = normalizePath(report_tpl_dir(), winslash = "/",
                                  mustWork = FALSE),
        r_version = R.version.string
      ),
      inputs = list(
        theta = results_rv$theta_true, Gamma = input$Gamma, Delta = input$Delta,
        x_L = input$x_L, x_U = input$x_U, n_sizes = run$n_sizes,
        N_sim = input$N_sim, seed = input$seed, methods = run$methods,
        # run_stability_lim(), not input$stability_lim: the settings row must
        # report the cap the run used, which is also what report_figures()
        # labelled the figures with.
        workers = run$workers, stability_lim = run_stability_lim(),
        run_uniform = run$want_uniform, uniform_k = input$uniform_k
      ),
      designs = run$designs,
      uniform = run$uniform,
      targets = run$targets,
      tables  = ft$tables,
      plots   = ft$plots,
      notes   = run$notes
    )
  }

  # ---- Orchestration -------------------------------------------------------
  # NOTHING in here may throw. This runs inside observeEvent(input$run), and an
  # unhandled observer error ENDS THE SHINY SESSION — the browser freezes on
  # stale output with no visible cause. The results are already in results_rv
  # by the time this is called, so every failure below costs the report and
  # nothing else.
  report_generate <- function(run) {
    tryCatch({
      # servr and websocket are pagedown's dependencies, not this app's, and are
      # checked here anyway because requireNamespace("pagedown") does NOT reach
      # them: chrome_print() calls servr::random_port() at PRINT time, so a servr
      # that cannot load — its xfun floor above the installed xfun is a routine
      # CRAN-lag state — surfaces only after a full render, as a message naming
      # a package nothing here mentions. Checking loadability up front turns
      # that into one sentence the user can act on.
      pkgs    <- c("rmarkdown", "pagedown", "knitr", "servr", "websocket")
      missing <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE),
                              logical(1))]
      if (length(missing) > 0) {
        showNotification(
          sprintf(paste0("Report skipped — package(s) unavailable: %s. If they ",
                         "ARE installed this is a version conflict: run ",
                         "update.packages(ask = FALSE), close other R sessions, ",
                         "and restart. Otherwise install.packages(c(%s))."),
                  paste(missing, collapse = ", "),
                  paste(sprintf('"%s"', missing), collapse = ", ")),
          type = "error", duration = 20)
        return(invisible(NULL))
      }
      if (!report_pandoc_ok()) {
        showNotification(
          paste0("Report skipped — pandoc not found. It ships with RStudio and ",
                 "with Quarto; install either, or set RSTUDIO_PANDOC to the ",
                 "folder holding pandoc, then re-run."),
          type = "error", duration = 15)
        return(invisible(NULL))
      }

      cmpr <- isTRUE(is_cmp(results_rv$model))
      tpl  <- file.path(report_tpl_dir(),
                        if (cmpr) "report_compare.Rmd" else "report_single.Rmd")
      if (!file.exists(tpl)) {
        showNotification(sprintf("Report skipped — template not found: %s", tpl),
                         type = "error", duration = 15)
        return(invisible(NULL))
      }

      when <- Sys.time()
      stem <- sprintf("%s_%s", scen_sanitize(report_scenario_name()),
                      format(when, "%Y%m%d-%H%M%S"))
      # Resolved to an absolute path HERE, not inline in the render() call.
      # R forces arguments lazily, and rmarkdown::render() changes the working
      # directory to the template's folder before it forces output_options — so
      # a relative "Reports/_templates/report.css" was being resolved against
      # Reports/_templates and pandoc was handed the doubled path
      # Reports/_templates/Reports/_templates/report.css.
      css_paths <- vapply(c("pagedown-page.css", "report.css"),
                          function(f) normalizePath(file.path(report_tpl_dir(), f),
                                                    winslash = "/", mustWork = TRUE),
                          character(1), USE.NAMES = FALSE)
      out  <- normalizePath(file.path(report_dir(), paste0(stem, ".pdf")),
                            winslash = "/", mustWork = FALSE)

      # Assigned inside withProgress, read after it. NOT a return() from in
      # there: withProgress() forces its expression inside its own function, so
      # a return() would unwind that rather than this one.
      fallback_html <- NULL
      # Set when the PRINT step specifically is what failed, so the notification
      # can name that step and the browser it used. Same scoping rule as
      # fallback_html above: assigned inside withProgress with <<-, read after.
      print_err     <- NULL
      print_browser <- NULL

      withProgress(message = "Generating report", value = 0, {
        incProgress(0.1, detail = "collecting figures")
        # parent = globalenv(), not the server environment: the templates read
        # `report_data` and nothing else, and an env that could reach the app's
        # internals would let that contract rot silently.
        env <- new.env(parent = globalenv())
        env$report_data <- report_payload(run, when)

        incProgress(0.3, detail = "rendering")
        # The stylesheet is passed HERE rather than named in the templates'
        # YAML. `css:` resolves relative to the working directory, which is the
        # project root, while the file sits in Reports/_templates; and a <style>
        # block emitted from a chunk arrives in the body, after paged.js has
        # already sized the page. See the header of report.css.
        # The three names are pagedown's own defaults, which listing `css` at
        # all would otherwise replace.
        #
        # Because intermediates_dir is set, rmarkdown scans the RAW .Rmd with
        # pandoc before knitting, to find resources worth copying there. Pandoc
        # cannot parse a knitr chunk header like `{r notes, results = "asis"}`
        # as a code-block attribute list, so it does not treat that fence as
        # code and reads the body as markdown — where `rd$inputs$N_sim < 5000`
        # is a pair of dollar signs around text that is not valid TeX, and it
        # logs "[WARNING] Could not convert TeX math ...". Pure pre-pass noise:
        # the knitted markdown never contains that text and the PDF is correct.
        # The two `notes` chunks now use [[ ]] so nothing is emitted at all;
        # keep them dollar-free, or the warnings come back.
        html <- rmarkdown::render(
          input             = normalizePath(tpl, winslash = "/"),
          output_file       = "report.html",
          output_dir        = tempdir(),
          intermediates_dir = tempdir(),
          knit_root_dir     = normalizePath(getwd(), winslash = "/"),
          # "default-page" is deliberately ABSENT: pagedown-page.css is a
          # vendored copy of it with the recto page breaks removed, and loading
          # both would put the original's rules back in play.
          output_options    = list(css = c("default-fonts", css_paths[1],
                                           "default", css_paths[2])),
          envir             = env,
          quiet             = TRUE
        )

        incProgress(0.4, detail = "printing to PDF")
        br <- report_browser()
        if (is.null(br)) {
          # No Chromium-family browser: keep what we have rather than discard
          # the whole render. The HTML is self-contained and opens anywhere.
          fallback_html <- file.path(report_dir(), paste0(stem, ".html"))
          file.copy(html, fallback_html, overwrite = TRUE)
        } else {
          # Caught HERE rather than left to the outer handler. chrome_print()
          # reaches servr, websocket and a separate browser process, and any of
          # those can fail on a machine this app has not run on before — but the
          # raw condition message names none of them ("namespace 'xfun' 0.56 is
          # already loaded, but >= 0.58 is required" is a real example). Keeping
          # the HTML and saying which step broke turns that into something the
          # user can act on, and salvages a render that already succeeded.
          e <- tryCatch({ pagedown::chrome_print(input = html, output = out,
                                                 browser = br, timeout = 120,
                                                 verbose = 0); NULL },
                        error = function(e) conditionMessage(e))
          if (!is.null(e)) {
            print_err     <<- e
            print_browser <<- br
            fallback_html <<- file.path(report_dir(), paste0(stem, ".html"))
            file.copy(html, fallback_html, overwrite = TRUE)
          }
        }
        incProgress(0.2, detail = "done")
      })

      # Whichever file we ended up with is the one to open — the HTML fallback
      # is as much "the report" as the PDF is.
      saved <- if (is.null(fallback_html)) out else fallback_html
      opened <- isTRUE(input$open_report) && client_is_local() &&
                open_in_default_app(saved)

      if (is.null(fallback_html)) {
        showNotification(
          sprintf("Report saved: %s%s", out,
                  if (opened) " — opening it now." else ""),
          type = "message", duration = 12)
      } else if (is.null(print_err)) {
        # report_browser() returns NULL for two different reasons, and saying
        # "none found" when the user NAMED one that is not there sends them
        # looking for the wrong problem — most likely a PAGEDOWN_CHROME carried
        # over from another machine.
        ovr <- Sys.getenv("PAGEDOWN_CHROME")
        showNotification(
          if (nzchar(ovr) && !file.exists(ovr))
            sprintf(paste0("PAGEDOWN_CHROME points at a file that does not ",
                           "exist (%s), so the PDF could not be printed. Unset ",
                           "it to auto-detect a browser. Saved the HTML ",
                           "instead: %s%s"),
                    ovr, fallback_html, if (opened) " — opening it now." else "")
          else
            sprintf(paste0("No Chrome or Edge found, so the PDF could not be ",
                           "printed. Saved the HTML instead: %s%s"),
                    fallback_html, if (opened) " — opening it now." else ""),
          type = "warning", duration = 15)
      } else {
        # The render worked and the PDF step did not. Name the step and the
        # browser: without them this reads as a mystery, because the message
        # comes from inside pagedown's dependencies and mentions nothing the
        # user has heard of.
        showNotification(
          sprintf(paste0("The report rendered, but printing it to PDF failed ",
                         "using %s: %s. Saved the HTML instead: %s%s"),
                  print_browser, print_err, fallback_html,
                  if (opened) " — opening it now." else ""),
          type = "warning", duration = 20)
      }
    },
    error = function(e) {
      # Best effort to salvage the HTML — if the render itself is what failed
      # there is nothing to keep, and file.exists() says so.
      tmp <- file.path(tempdir(), "report.html")
      kept <- ""
      if (file.exists(tmp)) {
        alt <- file.path(report_dir(),
                         sprintf("%s_%s.html",
                                 scen_sanitize(report_scenario_name()),
                                 format(Sys.time(), "%Y%m%d-%H%M%S")))
        if (isTRUE(file.copy(tmp, alt, overwrite = TRUE)))
          kept <- sprintf(" The HTML was saved instead: %s", alt)
      }
      showNotification(
        sprintf("Report failed: %s%s", conditionMessage(e), kept),
        type = "error", duration = 20)
    })
    invisible(NULL)
  }

}
