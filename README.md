# Phase I–II Dose-Finding Simulation (MLE & FMLE)

An R Shiny application accompanying **"Utility of Locally Optimal Restricted
Designs (LORDs) for Phase I/II Dose Optimization Studies With Contingent
Response Models"** by Oleksandr Sverdlov, Yevgen Ryeznik, Oleksandr Mokliachuk,
and Weng Kee Wong.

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

This is a standalone app.

---

## Requirements

**R ≥ 4.1** — the engine uses the native `|>` pipe, and earlier versions fail
with a syntax error. 

All required R packages are auto installed: `shiny_deps.R` runs first at
launch and installs whatever is missing (`shiny`, `DT`, `rhandsontable`,
`shinybusy`, `tidyverse`, `ggplot2`, `dplyr`, `doParallel`, `foreach`,
`detectseparation`). On a bare
machine the first launch can take several minutes to download all the required packages.

Additional dependencies installed:

* `cowplot` (improves the multi-panel PNG downloads);
* `rmarkdown`, `knitr`, `pagedown` (the per-run PDF report — see
[Reports](#reports)).

The complete list of packages is included in `shiny_deps.R`.

## Running the app

Open `D-LORDs.Rproj` in RStudio, or set the working directory to the
repository root, then:

```r
shiny::runApp()
```

All paths are resolved relative to the working directory of `app.R`.

## Files

| File | Contents |
|---|---|
| `app.R` | entry point: sources the five files below in order, then `shinyApp()` |
| `shiny_deps.R` | installs and attaches the required packages |
| `dose_sim_v2.R` | simulation engine — model registry, estimators, D-LORD solver, plots |
| `shiny_const.R` | defaults, model choices, the design-editor UI helper |
| `shiny_ui.R` | the `ui` object |
| `shiny_server.R` | the `server` function |
| `Scenarios/` | saved scenarios (CSV), read and written by the app |
| `Reports/_templates/` | R Markdown templates and CSS for the per-run PDF report |
| `Reports/` | generated reports folder |
| `D-LORDs.Rproj` | RStudio project file |

Load order matters and is not alphabetical. `shiny_deps.R` must come first, so that a missing package wont result in aborting a later `source()`.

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

## Using the app

1. **CR Model** — pick the efficacy link and set `theta`, `Gamma` and `Delta`.
   Selecting *Model Comparison (M1–M4)* sweeps all four links in one run and
   lays the output out as the paper's four-panel figures.
2. **CR Model doses** — set the dose range `[dmin, dmax]` and edit the design
   table. Enter either the actual dose or the log dose; editing one fills in
   the other. The simulation works on the log scale throughout.
   * **D-Optimal** rewrites the allocation `ρ` to be D-optimal at the doses
     currently entered, leaving the doses untouched. Enter a full candidate
     ladder and the solver puts `ρ = 0` on the doses it rejects;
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


## Reproducing the published figures

Load the scenario **A – realistic – M1-M4**, set the Monte Carlo replicates to
5,000 on the Simulation tab, keep the sample sizes at `30, 45, 60, 90`, and
run. That reproduces Figures 1–5. For Figures 6–8 also tick **Also run the
Uniform design**; the paper uses FMLE only for those three.
The paper uses 5,000 replicates; the app defaults to 200 for interactive use.

### Reproducibility

* Every replicate's data is generated up front, sequentially, in the master
  process under a single `set.seed()`. Results therefore do not depend on the
  worker count, chunk size or scheduling.
* MLE and FMLE consume byte-identical datasets at every replicate and every
  sample size, so any difference between them reflects the estimator alone.
* The D-LORD solver touches no RNG, so pressing **D-Optimal** cannot perturb a
  seeded run.

## License

This project is licensed under the [MIT License](LICENSE). You are free to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, subject to the conditions in the license file.

## Availability

This is unpublished work in progress, circulated privately pending
publication. Questions and feedback are welcome — please contact the authors.
