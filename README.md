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

Four more are installed but are **optional**, in that a failed install costs
that one feature and is reported rather than fatal: `cowplot` (improves the
multi-panel PNG downloads on the diagnostic tabs, which are hidden by default)
and `rmarkdown`, `knitr`, `pagedown` (the per-run PDF report — see
[Reports](#reports)).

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
| `Reports/_templates/` | R Markdown templates and CSS for the per-run PDF report |
| `Reports/` | where generated reports land |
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

### Reports

Tick **Generate report for this run** on the Simulation tab (off by default) and
a completed run writes a PDF to `Reports/`, named after the selected scenario
and the time the run finished, e.g.
`Scenario A - realistic - M1_20260730-174233.pdf`. With no scenario selected the
name falls back to `Unsaved - M1` or `Unsaved - M1-M4`.

The report states the theory first — the contingent response model, the target
doses, the D-LORD and the General Equivalence Theorem, MLE versus Firth, and the
summary measures — then the run's own inputs, designs, figures and tables. Only
the figures the run actually produced are included, so Figures 6–8 appear only
when the Uniform arm was run. Both estimation methods are always shown,
regardless of the *Show outputs for* filter: the report documents the run, not
the current view. Any warnings the run raised are repeated in a closing
**Notes** section, where they outlive the on-screen notifications.

Two demonstration reports are committed, one per mode:
`Scenario A - realistic - M1.pdf` and `Scenario A - realistic - M1-M4.pdf`.
Everything else written to `Reports/` is deliberately untracked — reports are
dated, large and reproducible from the scenario that made them.

**Requires Chrome, Chromium or Edge, and pandoc.** The PDF is printed from a
headless browser through CSS Paged Media (`pagedown`), not through LaTeX, so no
TeX distribution is needed; Windows always has Edge. pandoc is not on `PATH` on
a typical R install, so the app also looks inside the copies that ship with
RStudio and Quarto. If either is missing the run is unaffected and the failure
is reported in a notification; where the browser is the only thing missing, the
rendered HTML is written to `Reports/` instead.

The operating-characteristics table is laid out as a clinical study report:
rows nest METHOD → SAMPLE SIZE → STATISTIC (with MODEL above them in a sweep)
and the seven estimands are the columns. That orientation fixes the table's
width — MED, OBD, MTD and the four `theta` components are always the same seven
— so adding sample sizes or models grows it downwards rather than off the page.

Templates live in `Reports/_templates/`: `report_single.Rmd` for a single-model
run, `report_compare.Rmd` for an M1–M4 sweep, `_methods.Rmd` and `_designs.Rmd`
shared by both, `report_helpers.R` for the table builders, `report.css`, and
`pagedown-page.css` — a vendored copy of pagedown's own page stylesheet with
its recto page breaks removed, which is the only reliable way to stop paged.js
inserting a blank leaf before every section. The templates read one
`report_data` list and nothing else, which is what lets them be rendered
headlessly from a saved payload without starting Shiny.

## Configuration

Two switches change behaviour and are set in source, not in the UI:

| Flag | Where | Default | Effect |
|---|---|---|---|
| `ORIGINAL_PROB_ESTIMATE` | `dose_sim_v2.R` | `TRUE` | `TRUE` applies the paper's own acceptance rule for a "converged" replicate, which is asymmetric across methods and is what makes Pr(MLE) as low as 2% while Pr(FMLE) stays near 1. `FALSE` applies a stricter, method-symmetric rule. Either way the UI's **Stability limit** supplies the `|target|` cap; the flag decides who it applies to — MLE only under `TRUE`, both methods under `FALSE`. |
| `EXISTENCE_LOOSE` | `dose_sim_v2.R` | `FALSE` | Which of the two per-replicate flags Figure 3 plots — see *Existence and ascertainment* below. `FALSE` is the published rule: the figure and the estimation subset are the same set of replicates. `TRUE` plots the looser "an estimate came back at all" count instead, which reads up to 1.8 points higher for MLE and leaves every other figure unchanged. |
| `EXTRA_OUTPUTS` | `app.R` | `FALSE` | `TRUE` adds four diagnostic tabs (parameter and target-dose histograms, empirical π curves, run log) that have no counterpart in Sections 1–3. |

`ORIGINAL_PROB_ESTIMATE` moves Figures 3, 4 and 5 together, because every
downstream summary is computed on the accepted replicates only — as in the
paper. `EXISTENCE_LOOSE` moves Figure 3 alone.

### Existence and ascertainment

The paper applies **one** acceptance rule. The author's scripts write a single
`exists` flag, plot `mean(exists)` as Figure 3, and then `filter(exists == 1)`
before every summary statistic; Section 3.2 ties the two together in as many
words. The rule is asymmetric across methods, and that asymmetry is why Pr(MLE)
is so much lower than Pr(FMLE):

| | MLE | FMLE |
|---|---|---|
| no separation | ✔ | n/a — the penalty always returns a finite maximiser |
| `theta2 > 0`, `theta4 > 0` | ✔ | ✔ |
| no missing target, all \|target\| ≤ 30 | ✔ | ✘ — commented out in the original |

This app reproduces that, and adds one count the paper leaves implicit:

* **N_Exists** — the accepted replicates, per (method, sample size). What
  Figure 3 plots and what Figures 4–5 are computed over.
* **N_Ascertained** — of those, how many reached a given *estimand's*
  arithmetic, dropping any whose plug-in value is missing. The denominator
  behind that column's Mean, SD, Rel_Bias and RMSE.

The second is in the original too — it counts `sum(!is.na(estimate))` inside
`filter(exists == 1)` — it was simply never displayed. It falls below N_Exists
only on the MED and OBD rows, which come from root-finding, and only for FMLE:
the MLE rule has already rejected any replicate with a missing target, so an
MLE row where the two disagree would indicate a defect.

The two are easy to confuse because they sound alike, so they are kept apart on
screen. **N_Exists** is the whole of the table under the *Pr(estimate exists)*
tab — the numbers the figure above it plots, and nothing else.
**N_Ascertained** appears only in the operating-characteristics table on the
*MLE vs FMLE* tab, alongside N_Exists, where the per-estimand rows make the
distinction visible.

`EXISTENCE_LOOSE = TRUE` moves Figure 3 alone to the looser "an estimate came
back at all" count, dropping the target screen from the MLE rule. That is a
defensible reading of the paper's *prose*, which attributes non-convergence to
separability alone, but a departure from the code behind the figure. It is
close: measured at the paper's `theta` on the paper's own 5,000 replicates per
cell, scoring both rules on identical replicates, the MLE difference
(loose − published) in Pr is

| | n = 30 | n = 45 | n = 60 | n = 90 |
|---|---|---|---|---|
| M1 | +0.001 | +0.008 | +0.004 | +0.001 |
| M2 | +0.012 | +0.010 | +0.007 | +0.001 |
| M3 | **+0.018** | +0.010 | +0.005 | +0.001 |
| M4 | 0.000 | 0.000 | 0.000 | 0.000 |

FMLE is 0.000 throughout, for all four models — its rule already *was* the loose
one. The largest single-cell disagreement is 1.8 percentage points, and every
checkpoint the paper states in prose (max Pr(MLE) 63% at M1/n=90; M4 MLE 2% →
15%; Pr(FMLE) 85–100%) is reproduced under either setting. Most of the low
published Pr(MLE) comes from the separation test, which is part of both rules.
No estimate, bias, SD or RMSE moves either way — the flag touches Figure 3 and
nothing else.

A third rule appears in the author's earliest script (`Prev/`): separation only,
without the `theta2 > 0, theta4 > 0` sign test. That one is ruled out by the
paper itself — it puts Pr(FMLE) at exactly 1.000 in all sixteen cells, against
the paper's stated range of 85–100%: the penalty always returns a finite
maximiser, so without the sign test nothing is ever rejected.

Two things matter more than the choice of rule. The **design** matters five
times more: running M1 on the hard-coded `x = (-1.20, 2.02, 4.38)`,
`rho = (0.28, 0.36, 0.36)` of the author's V1.1 scripts instead of the solved
D-LORD drops Pr(MLE) at n = 90 from 0.630 to 0.529 — so the published Figure 3
was produced with the solved design, as this engine does. The **optimiser** does
not matter at all: Nelder-Mead from the true parameter vector, Nelder-Mead from
a naive start, particle swarm, and particle swarm with a Nelder-Mead polish
agree on Pr(FMLE) to within 0.011 across all sixteen cells, even though the
global search finds a strictly better penalised optimum in 6.4% of replicates.
The paper allows either method (Section 2.4.2) and the choice is immaterial:
FMLE existence is decided by the data, not by the search.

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
