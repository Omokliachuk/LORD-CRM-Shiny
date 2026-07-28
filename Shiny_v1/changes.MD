# Changelog

Running log of changes made to `app.R` / `dose_sim_v2.R` during this session.
Newest entries at the top.

---

## 2026-07-23 — Doses tab: fixed mouse-wheel scroll being captured by the dose table

**Bug:** with the Doses tab selected, the mouse wheel would not scroll the
page. Root cause: `rhandsontable(design_rv(), rowHeaders = NULL, height =
200)` (app.R, `output$design_table`) forced a fixed-height (200px) internal
scroll viewport for the table (Handsontable's `wtHolder`), and Handsontable's
wheel listener on that viewport calls `preventDefault()` on wheel events even
when the table has nothing left to scroll internally — swallowing the
scroll gesture instead of letting it bubble up to the page. The default
design table only has 3 rows, well short of needing 200px of scroll room.

**Fix:** dropped the `height = 200` argument so the table auto-sizes to its
content (no forced internal scroll viewport, no wheel capture). If rows are
added via the right-click context menu the table will simply grow taller
rather than scroll — acceptable since the row count here is always small.

**Verified:** `app.R` parses cleanly (`Rscript --vanilla -e
'invisible(parse("app.R"))'` → OK). Not yet checked live in-browser (preview
tool still unavailable this session) — please confirm the wheel now scrolls
the page normally with the Doses tab selected.

---

## 2026-07-23 — π curves (theoretical): dmin/dmax markers drawn behind dose bars

**Correction:** the dmin/dmax vline/square markers were added as the last
layer in the `ggplot()` chain, so they rendered *on top of* the gray
design-dose bars (visible artifact when a design dose sits at/near dmin,
e.g. the default design's x1 = dmin = -1.20). Moved the whole dmin/dmax
marker block (`geom_vline` + `geom_point` + `geom_text`) to the *first*
layer in the chain instead, so the design bars (`geom_col`, drawn next)
paint over them — ggplot draws layers in the order they're added, so
earlier layers sit behind later ones.

- **`dose_sim_v2.R`, `plot_pi_theoretical()`**: reordered the dmin/dmax
  marker block to right after `p <- ggplot() +`, before `geom_col`
  (design bars). No logic changes, purely a layer-order fix.

**Verified:** re-rendered M4 with a design dose at x1 = dmin — the gray bar
and its border now sit cleanly on top of the black boundary line/square,
instead of the line cutting across the bar.

---

## 2026-07-23 — π curves (theoretical): add dmin/dmax markers (not axis bounds)

**Distinct from the earlier revert:** that entry undid forcing the plot's
*x-axis zoom* to `[x_L, x_U]` (disliked). This adds back `x_L`/`x_U` as
optional **reference markers only** — solid vertical line + small black
square + "d_min"/"d_max" label (same convention as the Sensitivity function
tab) — without changing how the axis range itself is computed.

- **`dose_sim_v2.R`, `plot_pi_theoretical()`**:
  - Re-added `x_L`/`x_U` parameters (optional, `NULL` default).
  - The anchor-based heuristic range (unchanged logic) now additionally
    includes `x_L`/`x_U` in its anchor pool when supplied, so the markers
    are always guaranteed to stay in view — but the range is still the old
    padded-heuristic, not hard-bound to `[x_L, x_U]`.
  - When both bounds are finite and valid, draws `geom_vline(xintercept = c(x_L, x_U))`
    (solid), a small square point at `(x, 0)` for each, and "d_min"/"d_max"
    text labels aligned with the MED/OBD/MTD label row (`y = -0.06`). Omitted
    entirely when `x_L`/`x_U` aren't supplied — fully backward-compatible.
- **`app.R`** — `pi_theoretical_reactive()` passes `x_L = input$x_L`,
  `x_U = input$x_U` again (Doses tab values), now only feeding the marker
  logic above, not an axis override.

**Verified:** rendered with bounds (M4) — dmin/dmax markers appear correctly
and the axis still auto-pads beyond them rather than clipping tight; and
without bounds (M1) — identical to before this change, confirming no
regression for callers that don't pass `x_L`/`x_U`.

---

## 2026-07-23 — π curves (theoretical): full-height MED/OBD/MTD lines; Gamma line direction

Two corrections to the previous entry's MED/MTD connectors:

1. **MED/OBD/MTD are now all full-height vertical dotted lines** — reverted
   the MED/MTD vertical segments from "drop to y=0" back to a plain
   `geom_vline` (same as OBD), so all three are visually consistent.
2. **The Gamma (MTD) horizontal line now runs in from the right edge**
   of the dose grid to MTD, not the left — since π3 (toxicity) is
   *increasing* in dose, the informative side approaching the MTD threshold
   is the high-dose side. Delta's line (MED) is unchanged, still running in
   from the left, since π1 (neutrality) is decreasing and MED is approached
   from the low-dose side.

- **`dose_sim_v2.R`, `plot_pi_theoretical()`**: `geom_vline(data = targets_all, ...)`
  restored to cover all three targets at once (was OBD-only). `connectors_df`
  now has an `x_start` column (`x_min` for MED, `x_max` for MTD) instead of a
  single shared `x_min`, feeding one `geom_segment()` for the horizontal
  threshold line per target; the separate vertical-drop-to-zero
  `geom_segment()` was removed (redundant with the restored full-height vline).

**Verified:** rendered with Gamma=0.15, Delta=0.25 (deliberately different,
so the two horizontal lines don't overlap) — Delta's line clearly runs left→MED,
Gamma's clearly runs right→MTD, and all three target lines now span the
full panel height.

---

## 2026-07-23 — π curves (theoretical): MED/MTD as threshold-crossing "elbow" connectors

**Goal:** replace the independent full-span reference lines for MED/MTD
(a full-height vertical dotted line at the dose, plus a separate full-width
horizontal dotted line at Delta/Gamma) with a single "elbow" connector that
visually demonstrates *why* that dose is MED/MTD: horizontal at the
threshold out to where it meets the defining curve, then a vertical drop
down to the x-axis at that dose — matching the style the user pointed out
(MED against Delta/π1).

- **`dose_sim_v2.R`, `plot_pi_theoretical()`**:
  - Removed the two full-width `geom_hline(yintercept = Gamma/Delta)` layers.
  - Split the old single `geom_vline(data = targets_all, ...)` (which
    covered MED/OBD/MTD together) so **OBD** keeps its own plain full-height
    vertical dotted line (it has no threshold — it's an argmax, not a
    level-crossing, so there's nothing to connect it to), while **MED**
    and **MTD** now use a `connectors_df` (threshold = Delta for MED, Gamma
    for MTD) drawn as two `geom_segment()` layers: a horizontal segment from
    the left edge of the dose grid to the target dose at y = threshold, then
    a vertical segment from (target dose, threshold) down to (target dose, 0).
  - Label placement (`geom_text` below the axis for MED/OBD/MTD) unchanged.
  - Only `plot_pi_theoretical()` was changed — `plot_pi_curves()` (the
    simulation-based "π curves — empirical" tab) still uses the old
    full-span hline/vline style; not touched since it wasn't part of this
    request.

**Verified:** rendered M1 (Gamma=Delta=0.2, lines overlap/appear blended
near y=0.2 since both thresholds are equal by default) and M4 (negative
MED case) — both show the horizontal-then-vertical elbow landing exactly
at MED/MTD on the curve, matching the reference image.

---

## 2026-07-23 — Revert: π curves (theoretical) tab no longer bounded by dmin/dmax

**User feedback:** didn't like the dmin/dmax-bounded x-axis on the
theoretical π-curves tab (see the "π curves (theoretical) tab now bounded
by dmin/dmax" entry below) — reverted back to the prior anchor-based range.

- **`dose_sim_v2.R`, `plot_pi_theoretical()`** — removed the `x_L`/`x_U`
  parameters and the `has_bounds` branch entirely. `dose_grid` (when not
  explicitly supplied) is unconditionally derived from the old heuristic:
  `range(x_k, target doses)` ± `max(0.25 × range, 1)` padding. Removed the
  `xlim_range` block and its use in `coord_cartesian()` — back to
  `coord_cartesian(clip = "off")` with no explicit `xlim`.
- **`app.R`** — `pi_theoretical_reactive()` no longer passes
  `x_L = input$x_L`, `x_U = input$x_U` to `plot_pi_theoretical()`.
- The Doses tab's `dmin`/`dmax` inputs are unaffected and still used by the
  **Sensitivity function** tab (`plot_sensitivity()`), which was not part of
  this revert.

**Verified:** re-rendered M1 with the old call signature (no `x_L`/`x_U`)
— x-axis back to the original ~[-2.6, 6] anchor-based range rather than the
tight [dmin, dmax] window.

---

## 2026-07-23 — π curves (theoretical) tab now bounded by dmin/dmax

**Goal:** use the Doses tab's `dmin`/`dmax` (x_L/x_U) as the actual x-axis
limits for the theoretical π-curves plot, replacing its old anchor-based
heuristic range, for consistency with the Sensitivity function tab.

- **`dose_sim_v2.R`, `plot_pi_theoretical()`** — added `x_L`/`x_U`
  parameters. When both are supplied (finite, x_U > x_L), the dose grid and
  plotted x-axis are set to `[x_L, x_U]` with the same small margin
  convention as `plot_sensitivity()` (4% of the range), taking priority over
  the old anchor-based heuristic (design doses + target doses ± padding).
  When not supplied (`NULL`, the default), falls back to the old heuristic
  unchanged — kept for the standalone `if (FALSE)` script example and any
  other caller that doesn't have design-space bounds handy.
- **`app.R`** — `pi_theoretical_reactive()` now passes `x_L = input$x_L`,
  `x_U = input$x_U` (from the Doses tab) into `plot_pi_theoretical()`.

**Verified:** rendered with and without bounds — bounded version's x-axis
tightly matches `[dmin, dmax]` (was previously a narrower ad hoc range);
no-bounds fallback path still renders correctly (backward-compatible).

---

## 2026-07-23 — Sensitivity plot: curve stops at support points, not dmax

**Correction:** the previous version drew the sensitivity curve across the
full `[x_L, x_U]` domain, clamped flat once it exceeded the y-limit past
MTD — filling the MTD→dmax region with a meaningless flat line. Per the
user's reference figure, the curve should only be drawn over the restricted
domain `[x_L, MTD]` (the design's own support points), leaving the
MTD→dmax region blank, while the axis still spans the full `[x_L, x_U]`
design space with a small margin so dmin/dmax sit just inside the panel
border rather than flush against it (or, previously, past the curve's clamp).

- **`dose_sim_v2.R`, `plot_sensitivity()`**:
  - `d_grid` now spans `[x_L, MTD]` only (was `[x_L, x_U]`) — the y-clamp
    hack from the prior entry is gone entirely, since the curve no longer
    draws the part that used to require clamping.
  - Added explicit solid vertical lines at `x_L` and `x_U` (dmin/dmax) —
    previously these were implied only by the (zero-padding) panel border,
    which no longer works now that the axis has breathing room.
  - `coord_cartesian(xlim = c(x_L - pad, x_U + pad), ...)` with
    `pad = 4% of (x_U - x_L)`, replacing the old `scale_x_continuous(expand = c(0,0))` —
    gives the small margin between dmin/dmax and the picture border the user asked for.

**Verified:** re-rendered all 4 models — curve now stops cleanly at each
model's MTD triangle, blank space visible out to dmax, dmin/dmax lines
sit with visible margin inside the panel edges, matching the reference
figure. **Not yet checked live in-browser** (preview tool unavailable all
session).

---

## 2026-07-23 — Sidebar tab reorganization (UI only, `app.R`)

- **"Design" tab renamed to "Doses"**; its `x_L`/`x_U` numeric inputs
  (added in the previous entry) relabelled from "x_L (dose_min)"/
  "x_U (dose_max)" to plain **"dmin"**/**"dmax"**, matching the terminology
  used on the Sensitivity function plot. Input IDs (`x_L`, `x_U`) unchanged.
- **Gamma/Delta moved from the Simulation tab to the Parameters tab**
  (placed after the theta1-4 inputs, before the "Implied true target doses"
  preview, which already consumed them). No ID changes — confirmed via grep
  that every `input$Gamma`/`input$Delta` reference is ID-based, not
  tab-dependent, so this is a pure layout move with no functional impact.
  Updated the Sensitivity tab's `validate()`/`need()` error text and a code
  comment that referenced the old "Design tab" name.

**Verified:** `app.R` parses cleanly; traced all `input$Gamma`, `input$Delta`,
`input$x_L`, `input$x_U` usages to confirm none depend on tab placement.
**Not yet checked live in-browser** (preview tool still unavailable this
session) — worth a quick look next time to confirm the sidebar layout reads
well with Gamma/Delta now under Parameters.

---

## 2026-07-23 — New "Sensitivity function" tab: GET verification of the D-LORD

**Goal:** Add a tab reproducing the paper's Figure 2 — the General
Equivalence Theorem (GET) sensitivity-function plot that confirms the
restricted D-optimal design (D-LORD) is actually locally optimal.

**Math (derived and numerically verified in the prior turn before writing
any code):** for D-optimality Ψ(M) = −ln|M|, the directional derivative
toward a one-point design at dose d is the classical Kiefer–Wolfowitz (1960)
sensitivity function φ(d;ξ) = tr[M(ξ,θ)⁻¹μ(d,θ)] − p. Because the elemental
FIM μ(d,θ) (paper Section 2.2, eq. `eFIM`) is block-diagonal with each block
a rank-1 outer product, this collapses to
`φ(d) = w_E(d)·x(d)ᵀM_E(ξ)⁻¹x(d) + w_T(d)·x(d)ᵀM_T(ξ)⁻¹x(d) − 4`, where
w_E/w_T are the same elemental information weights `calc_firth_penalty()`
already uses (per-observation rather than per-cohort-n_k). Confirmed the
paper's dose space is 𝔛 = [x_L, x_U] = **[−1.20, 5.77]** (`.tex` line 347).

- **`dose_sim_v2.R`** — new **Section 3.5**:
  - `eff_info_weight()`, `tox_info_weight()`, `design_fim_blocks()` — the
    elemental weight functions and 2×2 efficacy/toxicity FIM blocks for an
    arbitrary design.
  - `solve_dlord(theta_true, x_L, Gamma, model)` — solves the restricted
    D-optimal design (D-LORD): a 3-point design with x1=x_L and x3=MTD
    pinned at the domain extremes (matching the paper's observation that all
    four models share these two boundary doses) and the interior point +
    allocation weights found by maximizing log|M_E|+log|M_T| via multi-start
    Nelder-Mead (~0.7s/model — a small optimization, not a simulation).
  - `sensitivity_function()` — evaluates φ(d;ξ) on a dose grid for a solved design.
  - `plot_sensitivity()` (Section 5) — plots φ(d) for the D-LORD of the
    currently selected model, restricted to exactly `[x_L, x_U]` (no axis
    padding beyond the design space — the panel border *is* d_min/d_max, per
    the paper's convention), with: the MTD boundary as a dashed vertical
    line, the D-LORD's 3 support points marked as black triangles (with the
    interior point's dose value labelled — the two boundary points are
    already identified by d_min/MTD), MED/OBD/MTD as dotted reference lines
    + labels below the axis (same convention as `plot_pi_theoretical()`),
    and d_min/d_max labelled at the panel edges. The curve is clamped at the
    plot's y-limit so it stops cleanly at the top edge past MTD instead of
    bleeding into the title area (a real rendering bug from the first pass,
    caused by `clip="off"` — needed so the below-axis label row renders — also
    letting the escaping curve draw outside the panel).
- **`app.R`**:
  - Added `numericInput("x_L", ...)` / `numericInput("x_U", ...)` to the
    Design tab (defaults −1.20/5.77, the paper's values), framing them as
    the study's dose space 𝔛.
  - New **"Sensitivity function"** tab, second in the output `tabsetPanel`
    (right after "π curves theoretical", before "Summary"), with its own
    reactive (`sensitivity_reactive`) depending only on Parameters/Design
    tab inputs — no dependency on `results_rv`/Run button. Validates
    x_L<x_U and x_L<MTD<x_U with user-facing `validate()`/`need()` messages
    rather than crashing. Includes a PNG download handler.

**Verified:** re-solved the restricted D-optimal design independently for
all 4 models and confirmed φ(x_k)≈0 (1e-6) at each support point and
φ(d)≤0 elsewhere on [x_L,MTD] (true GET optimality, not just a plausible-looking
curve); interior dose x2\* and weights ρ\* match the user's attached paper
figures almost exactly (e.g. M1: x2\*=2.324 vs. figure's 2.32; ρ\*=(0.285,
0.357, 0.358) vs. figure's (0.285, 0.358, 0.358)). Rendered all 4 models'
plots after the clamp fix — curve stays fully inside the panel, no more
bleed above the title. **Not yet checked live in-browser** — the
browser-preview tool's safety classifier remained unavailable for this
entire session; only engine-level rendering (script → saved PNG) was
exercised. Recommend a manual click-through next session.

---

## 2026-07-23 — π curves (theoretical) tab: show only the selected model

**Correction to the previous entry:** the new "π curves" tab was faceting
all four M1–M4 models at once (2×2 grid); it should show only the model
currently selected in the Parameters tab (`input$cr_model`).

- **`app.R`** — `pi_theoretical_reactive()` now passes
  `models = input$cr_model %||% "M1"` to `plot_pi_theoretical()` instead of
  letting it default to all four. `plotOutput("pi_theoretical_plot")` height
  reduced from 850px to 550px (single panel now, matching the empirical
  π-curve tab's per-model height convention); the PNG download size was
  reduced to match (9×6in, was 11×9in for the 2×2 layout).
- **`dose_sim_v2.R`** — `plot_pi_theoretical()` (already generic over a
  `models` vector, so no signature change) now adapts its own presentation
  when only one model is passed: the title becomes
  `"Theoretical Trinomial Response Curves — <Model Label>"` instead of the
  generic multi-model title, and the (now-redundant) facet strip is hidden.
  Still supports the multi-model 2×2 view if called with `models = names(CR_MODELS)`
  (unused by the app currently, but kept for flexibility / the standalone
  script use case).

**Verified:** re-rendered PNGs for each of M1–M4 individually — single clean
panel, correct model name in title and target-dose values, no stray facet
strip.

---

## 2026-07-23 — New "π curves" tab: theoretical response curves (no simulation)

**Goal:** Add an always-available, instantly-updating view of the theoretical
π₁/π₂/π₃ curves (analogous to the paper's Figure 1), separate from the
existing simulation-dependent π-curve plot.

- **`dose_sim_v2.R`**
  - New `plot_pi_theoretical(theta_true, Gamma, Delta, x_k, rho_k, dose_grid, models)`
    — purely analytic (no simulation data required): evaluates π₁/π₂/π₃ for
    `theta_true` across a shared dose grid, faceted 2×2 over all four
    contingent-response models (M1–M4). Each facet shows that model's own
    MED/OBD/MTD markers (MTD is identical across facets since toxicity is
    always logistic); Γ/Δ reference lines are drawn as in the existing
    empirical π-curve plot. Design doses (`x_k`) are overlaid as gray bars
    labelled with their allocation (`rho_k`), on the shared 0–1 probability
    axis — reusing whatever is currently entered in the Design tab. Handles
    an empty design table and mismatched `x_k`/`rho_k` lengths gracefully
    (skips the bars rather than erroring).
- **`app.R`**
  - Renamed the existing simulation-based tab from **"π curves"** to
    **"π curves - empirical"**.
  - Added a new **"π curves"** tab as the *first* tab in the output
    `tabsetPanel` (ahead of "Summary"), showing `plot_pi_theoretical()`
    driven by a dedicated reactive (`pi_theoretical_reactive`) that depends
    only on `input$theta1..4`, `input$Gamma`, `input$Delta`, and
    `design_rv()` — i.e. it recomputes live as those inputs change, with no
    dependency on `results_rv` or the Run button. Includes a PNG download
    handler (`dl_pi_theoretical_plot`).
  - Added `.claude/launch.json` (Shiny dev-server config, port 7645) for
    browser-based UI verification going forward.

**Verified:**
- `plot_pi_theoretical()` runs and saves cleanly for the default design, an
  empty design table, and mismatched `x_k`/`rho_k` lengths.
- Rendered output's MED/OBD/MTD values for all four models match the
  reference image exactly (e.g. M1: 0.92/2.75/4.38; M4: −0.67/1.48/4.38).
- **Not yet verified live in-browser** — the browser-preview tool's safety
  classifier was unavailable for the remainder of this session; only the
  underlying plotting function was exercised directly (script + saved PNG).
  Worth a manual click-through of the new tab next session.
- **Known limitation, called out to the user:** the gray design-dose bars
  show the *same* `rho` (from the single, shared Design tab) in all four
  model facets. The user's reference image showed different bar values per
  model, consistent with each model having its own separately D-optimized
  design (paper Figure 1) — that optimizer isn't implemented anywhere in
  this codebase yet (Section 2.3 design optimization was never built, only
  estimation). Flagged as a possible future feature, not built here.

---

## 2026-07-23 — Reproducible RNG via pre-generated datasets (paired MLE/FMLE)

**Problem:** `app.R` called `set.seed(input$seed)` in the master R session, but
all randomness (`rmultinom()` inside `generate_data()`) actually happened
inside `%dopar%` on separate worker processes spawned by `makeCluster()`.
Those workers get their own default RNG state, never touched by the master's
seed — so the "Random seed" control had no real effect, runs weren't
reproducible, and MLE vs. FMLE (when "Both" selected) drew independent,
unpaired datasets.

**Fix:** Moved all data generation out of the parallel workers entirely.

- **`dose_sim_v2.R`**
  - Added `pregenerate_datasets(N_sim, n_sizes, x_k, rho_k, theta_true, model, seed)`
    — generates every replicate's dataset sequentially in the master process
    under a single `set.seed(seed)` call, before any cluster starts. Returns a
    list keyed by `n`, each element a list of `N_sim` data.frames (with an
    `n_k` attribute).
  - `run_simulation()` refactored: no longer generates data. It now takes a
    `sim_data` argument (the pregenerated list) and only performs estimation
    inside `%dopar%`. Removed `N_sim`, `n_sizes`, `rho_k` params (inferred
    from `sim_data`); dropped `generate_data` from the worker `.export` list.
  - Updated the `if (FALSE)` standalone usage example at the bottom of the
    file to match the new API (pregenerate once, reuse for both MLE and FMLE).
- **`app.R`**
  - Replaced `set.seed(input$seed)` with one `pregenerate_datasets(..., seed = input$seed)`
    call in the run handler, before the per-method `lapply`.
  - Both `run_simulation("MLE", sim_data = sim_data, ...)` and
    `run_simulation("FMLE", sim_data = sim_data, ...)` now consume the *same*
    `sim_data` object — MLE and FMLE are therefore evaluated on identical
    simulated trials at every replicate/n (a paired comparison), isolating
    differences in results to the estimator rather than sampling noise.

**Verified:**
- Same seed → byte-identical pre-generated datasets across independent calls;
  different seed → different data.
- `sim_data` is immutable/shared between the MLE and FMLE calls.
- Full simulation output is now identical regardless of `n_cores` (tested
  2 vs. 3 workers) — reproducibility no longer depends on the parallel
  backend, unlike a `clusterSetRNGStream()`-based fix would.

---

## 2026-07-23 — M1–M4 contingent-response efficacy models

**Goal:** Incorporate the paper's Section 3.1 model family — fixed logistic
toxicity link `F(z)`, with efficacy link `G(z)` one of four options
(M1 Logistic, M2 Probit, M3 Exponential, M4 Negative extreme value) — into
the simulation engine and the Shiny UI.

- **`dose_sim_v2.R`**
  - New **Section 0** — link-function registry `CR_MODELS` (M1–M4), each entry
    holding `label`, `G`, `g` (density), `glm_link` (GLM family link name, or
    `NA` for M3 which isn't a standard GLM family), and `z_lower` (support
    bound, finite only for M3). Fixed toxicity link `F_tox`/`f_tox` (logistic).
    `resolve_model()` resolves `"M1".."M4"`, a label, or an already-resolved
    entry, defaulting to M1.
  - `get_target_doses()` — OBD and MED now use the model-specific `G`/`g` via
    the general first-order condition; MTD stays closed-form (toxicity is
    always logistic). Reduces exactly to the original math for M1.
  - `generate_data()`, `calc_firth_penalty()`, `neg_penalized_ll()`,
    `estimate_fmle()` — all take a `model` argument and use the model-specific
    efficacy link for data generation / the penalized likelihood.
  - `estimate_mle()` — efficacy sub-model fit is link-aware: standard `glm()`
    family for M1/M2/M4, and a new `fit_eff_optim()` helper (direct likelihood
    maximization via `optim()`) for M3, which has no standard GLM family.
    Separation detection (existence check) is unchanged and applies to all
    models.
  - `run_simulation()` — new `model` parameter, threaded to workers; added a
    `model` column to simulation output and to the progress log.
  - `compute_oc()`, `plot_pi_curves()`, and plot titles (`plot_theta`,
    `plot_targets`) — model threaded through; plot titles show the model label.
- **`app.R`**
  - New `selectInput("cr_model", ...)` at the top of the **Parameters** tab,
    populated from the engine's `CR_MODELS` registry so UI and engine stay in
    sync.
  - `input$cr_model` threaded into the target-dose preview, `run_simulation`,
    `compute_oc`, and true-target computation. The model used for a run is
    stored in `results_rv$model` and passed to the π-curve renderer/download
    so plots reflect the model that was actually run.

**Verified:**
- M1 reproduces the paper's canonical targets exactly (MED=0.921, OBD=2.749,
  MTD=4.382); MTD is shared across all four models as the paper states.
- FMLE/MLE round-trips recover θ; estimated OBDs track each model's true OBD.
- Existence-rate pattern matches paper Figure 3: FMLE ≈98% across all models;
  MLE collapses toward 0% for M4 (negative extreme value).

**Environment note:** `Rscript -e "..."` in Git Bash segfaults when
tidyverse + doParallel + detectseparation are all loaded together via an
inline `-e` expression — reproduces identically on the pre-change code, so
it's a pre-existing CLI quirk, not caused by these edits. Running the same
code from a `.R` script file (or from RStudio) is unaffected.

---

## 2026-07-23 — Backup

Created [bak_20260723_130106/](bak_20260723_130106) containing copies of
`app.R` and `dose_sim_v2.R` as they stood before the M1–M4 and RNG changes
above.
