# Phase I–II Dose-Finding Simulation (MLE & FMLE)

An R Shiny application accompanying **"Utility of Locally Optimal Restricted
Designs (LORDs) for Phase I/II Dose Optimization Studies With Contingent
Response Models"** (Sverdlov, Ryeznik, Mokliachuk, Zoljalali and Wong).

The app reproduces every figure in Sections 3.1–3.3 of the paper and lets the
user re-run them under their own parameter values, dose designs, sample sizes
and estimation method. It covers:

* the contingent response model with four conditional-efficacy links
  (M1 logistic, M2 probit, M3 exponential, M4 negative extreme value) and a
  common logistic toxicity link;
* the restricted D-optimal design (**D-LORD**) on doses not exceeding the MTD,
  with a General Equivalence Theorem check;
* a Monte Carlo study of **MLE** and **Firth-penalised MLE (FMLE)** — the
  probability of obtaining finite estimates, the RMSE of `theta` and the RMSE
  of the plug-in MED / OBD / MTD estimates;
* the D-LORD vs. Uniform design comparison of Section 3.3.

This is a standalone app, not an R package — there is nothing to install.

---

## Requirements

**R ≥ 4.1** — the engine uses the native `|>` pipe, and earlier versions fail
with a syntax error. Nothing else is needed: `shiny_deps.R` runs first at
launch and installs whatever is missing (`shiny`, `DT`, `rhandsontable`,
`shinybusy`, `tidyverse`, `ggplot2`, `dplyr`, `doParallel`, `foreach`,
`detectseparation`) into your personal library, then attaches them. On a bare
machine the first launch downloads a lot and takes several minutes; afterwards
it costs nothing, as the file returns early when every package is present.

`cowplot` is installed too, but is optional — it only improves the multi-panel
PNG downloads on the diagnostic tabs, which are hidden by default, and a failed
install is reported rather than fatal.

To install by hand instead, or to check what will be pulled in, the list is at
the top of `shiny_deps.R`.

## Running the app

Open `D-LORDs.Rproj` in RStudio, or set the working directory to the
repository root, then:

```r
shiny::runApp()
```

All paths are resolved relative to the working directory, so run it from the
root rather than from a copy of `app.R`.

## Files

| File | Contents |
|---|---|
| `app.R` | entry point: sources the five files below in order, then `shinyApp()` |
| `shiny_deps.R` | installs and attaches the required packages; base R only |
| `dose_sim_v2.R` | simulation engine — model registry, estimators, D-LORD solver, plots |
| `shiny_const.R` | defaults, model choices, the design-editor UI helper |
| `shiny_ui.R` | the `ui` object |
| `shiny_server.R` | the `server` function |
| `Scenarios/` | saved scenarios (CSV), read and written by the app |
| `D-LORDs.Rproj` | RStudio project file |

Load order matters and is not alphabetical, which is why `app.R` uses explicit
`source()` calls rather than Shiny's auto-sourced `R/` directory. `shiny_deps.R`
must come first, so that a missing package is installed rather than aborting a
later `source()`.

## Output tabs and the paper

| Tab | Paper |
|---|---|
| π curves | Section 3.1, Figure 1 |
| Sensitivity function | Section 3.1, Figure 2 |
| Pr(estimate exists) | Section 3.2, Figure 3 |
| RMSE – theta | Section 3.2, Figure 4 |
| RMSE – target doses | Section 3.2, Figure 5 |
| Pr(exists) – designs | Section 3.3, Figure 6 |
| RMSE theta – designs | Section 3.3, Figure 7 |
| RMSE targets – designs | Section 3.3, Figure 8 |
| MLE vs FMLE | operating-characteristic summaries (Supplementary Materials) |

The first two tabs are analytic and need no run. Figures 6–8 additionally
require **Also run the Uniform design** on the Simulation tab; the paper uses
FMLE only for those.

## Using it

1. **CR Model** — pick the efficacy link and set `theta`, `Gamma` and `Delta`.
   Selecting *Model Comparison (M1–M4)* sweeps all four links in one run and
   lays the output out as the paper's four-panel figures.
2. **CR Model doses** — set the dose range `[dmin, dmax]` and edit the design
   table. Enter either the actual dose or the log dose; editing one fills in
   the other. The simulation works on the log scale throughout.
   * **D-Optimal** rewrites the allocation `ρ` to be D-optimal at the doses
     currently entered, leaving the doses untouched. Enter a full candidate
     ladder and the solver puts `ρ = 0` on the rungs it does not want;
     **Drop ρ = 0** then deletes those rows, leaving the design's support.
   * Under Model Comparison there is one design table per model, defaulting to
     that model's Figure 1 D-LORD.
3. **Simulation** — set the number of Monte Carlo replicates, the estimation
   methods, the seed and the worker count (`0` = one worker per physical core).

Ctrl+Z / Ctrl+Y undo and redo across the whole app, including the design tables.

### Scenarios

The bar in the top-right corner saves the current inputs to
`Scenarios/<name>.csv` and reloads them later. The files are plain
`parameter,value` CSVs storing log doses, so they can be edited by hand or
diffed.

Seven ship with the app: **A–D** are the paper's four scenarios (realistic,
plateau efficacy, no toxicity, all toxic), **E** and **F** are additional
exploration cases (shallow toxicity, and the canonical Rabie–Flournoy
parameterisation). Files ending `- M1` load a single model; those ending
`- M1-M4` open in Model Comparison mode.

## Configuration

Two switches change behaviour and are set in source, not in the UI:

| Flag | Where | Default | Effect |
|---|---|---|---|
| `ORIGINAL_PROB_ESTIMATE` | `dose_sim_v2.R` | `TRUE` | `TRUE` applies the paper's own acceptance rule for a "converged" replicate, which is asymmetric across methods and is what makes Pr(MLE) as low as 2% while Pr(FMLE) stays near 1. `FALSE` applies a stricter, method-symmetric rule driven by the UI's stability limit; useful for exploration, but it reads lower than the published Figure 3. |
| `EXTRA_OUTPUTS` | `app.R` | `FALSE` | `TRUE` adds four diagnostic tabs (parameter and target-dose histograms, empirical π curves, run log) that have no counterpart in Sections 1–3. |

Both flags move Figures 3, 4 and 5 together, because every downstream summary
is computed on the accepted replicates only — as in the paper.

## Reproducing the published figures

Load the scenario **A – realistic – M1-M4**, set the Monte Carlo replicates to
5,000 on the Simulation tab, keep the sample sizes at `30, 45, 60, 90`, and
run. That reproduces Figures 1–5. For Figures 6–8 also tick **Also run the
Uniform design**; the paper uses FMLE only for those three.

Checkpoints from full runs — 5,000 replicates for the first three rows, 2,000
for the last — against the values printed in the paper:

| Quantity | This code | Paper |
|---|---|---|
| max Pr(MLE), M1 at n = 90 | 0.629 | 0.63 |
| Pr(MLE), M4, n = 30 → 90 | 0.017 → 0.147 | 0.02 → 0.15 |
| Pr(FMLE), range over all cells | 0.863 – 1.000 | 0.85 – 1.00 |
| Pr(finite), M4 at n = 30, Uniform vs D-LORD | 0.922 vs 0.960 | 0.88 vs 0.94 |

The paper uses 5,000 replicates; the app defaults to 200 for interactive use.
A default run (200 replicates, four sample sizes, one model, both estimators)
takes roughly 20 seconds on eight physical cores, and cost scales close to
linearly in replicates × models × design arms — so the full published
configuration is on the order of an hour.

### Reproducibility

* Every replicate's data is generated up front, sequentially, in the master
  process under a single `set.seed()`. Results therefore do not depend on the
  worker count, chunk size or scheduling.
* MLE and FMLE consume byte-identical datasets at every replicate and every
  sample size, so any difference between them reflects the estimator alone.
* The D-LORD solver touches no RNG, so pressing **D-Optimal** cannot perturb a
  seeded run.

## Availability

Unpublished work in progress, circulated privately pending publication. No
licence has been granted for redistribution or reuse — please contact the
authors first.
