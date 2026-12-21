# Locally Optimal Restricted Designs for Phase I–II Dose Finding

An R Shiny application accompanying **"Utility of Locally Optimal Restricted
Designs (LORDs) for Phase I/II Dose Optimization Studies With Contingent
Response Models"** by Oleksandr Sverdlov, Yevgen Ryeznik, Oleksandr Mokliachuk,
and Weng Kee Wong.

One set of inputs — the nominal model values, the toxicity and neutrality
limits, the dose range and the simulation settings, on two sub-tabs (**Model
values** and **Simulation**) — drives four steps:

| Step | What it shows |
|---|---|
| **Design** | Outcome probability curves with the restricted D-optimal design and the target doses, and the sensitivity functions, for four conditional-efficacy links (M1 logistic, M2 probit, M3 Cauchy, M4 negative extreme value) with a logistic toxicity link |
| **Accuracy** | Maximum likelihood (MLE) against Firth-penalised likelihood (FMLE): chance of an acceptable estimate, error of the parameters and of the estimated MED, OBD and MTD |
| **Misspecified parameters** | The design when the true values differ from the nominal ones: D-efficiency, safety and accuracy |
| **Misspecified model** | The design and analysis when the true links are probit and the working links are logistic |

The **Design** step redraws as the inputs change. The other three are filled by
**Run**. Each step has one sub-tab per figure or table, with its downloads:
figures as PNG or PDF, tables as CSV or LaTeX, and all numbers of a step as CSV.

## Running the app

R ≥ 4.1. Open `D-LORDs.Rproj` in RStudio, or set the working directory to the
repository root, then:

```r
shiny::runApp()
```

Missing packages are installed on first launch (`shiny_deps.R` has the list).

## Runs

**Run** simulates in a separate R process, so the page stays usable; **Stop**
ends it. The accuracy study comes first, then the misspecified model, then the
misspecified parameters, which take longest. Each step fills as soon as its part
is done.

Results are kept under `results/app/`, one folder per set of inputs, so a run
never overwrites another and the same inputs show their results again. A step
shows only results computed for exactly the values on screen.

The default is 500 trials per scenario, which is enough to try things out. Use
more for numbers to be reported.

## Saved results

The bar at the top right holds saved results. A saved set is the data of a
finished run and the inputs that made it, nothing drawn: every figure and table
is built again when the set is opened. Pick a set to open it (the inputs change to
its inputs and the results appear at once, without a new run), or press the disk
button to save the results of the current inputs under a name. Changing an input
closes the set. Sets live in `saved/`, one folder each (`saved/<name>/run` and
`saved/<name>/saved.rds`); the folder is not part of the repository.

If a set called `paper` is there, the page opens on it. To make it from the
output folder of `paper_sim.R` (the nine unit folders), with the paper's inputs:

    source("shiny_deps.R"); source("dose_sim_v2.R"); source("robustness.R")
    source("paper_sim.R"); source("paper_figs.R"); source("shiny_run.R")
    app_save("paper", "results/paper", app_settings(APP_DEFAULTS), 5000)

`app_save()` checks that the numbers in the manifests (trials, seed, model
values, dose range) and the sample sizes in the trials are those of the inputs,
and refuses otherwise. A set made by several machines is shown with all their
names and R versions.

## The M3 link

M3 is the Cauchy link G(z) = 1/2 + arctan(z)/π. It is smooth, its density is
positive everywhere and the support does not depend on the parameters, so the
usual regularity conditions (two derivatives, finite information) hold. Every
true parameter set of the study has a D-optimal design. Unlike the logistic,
probit and complementary log-log links it is not log-concave, so the likelihood
can in principle have several maxima; the FMLE search was checked against a much
wider one (1,680 fits, none short).

The earlier M3, the exponential link G(z) = 1 − exp(−z) for z > 0 and 0 otherwise,
has a kink at z = 0 and a support that depends on the parameters. For some true
sets no D-optimal design exists, and in a trial with no success at the lowest
dose the penalised likelihood has no finite maximum. It is still in the code
(`m3_link = "exact"`, and the smoothed version `"smooth"`), and the app reports
both effects for a run that used it, but the app's default is the Cauchy link.

## Files

| File | Contents |
|---|---|
| `app.R` | entry point: sources the files below in order, then `shinyApp()` |
| `shiny_deps.R` | installs and attaches the required packages |
| `dose_sim_v2.R` | simulation engine: models, design solver, estimators, design plots |
| `robustness.R` | a truth that differs from the design's values or links |
| `native/fmle_fast.c` | the FMLE search in C (see Speed); built on first use |
| `paper_sim.R` | the simulation studies: trial-level data, one folder per part |
| `paper_figs.R` | their figures and tables |
| `shiny_run.R` | inputs, result folders, the background run |
| `shiny_ui.R`, `shiny_server.R` | the page and its server side |
| `tests/` | `testthat` suite |
| `docs/CHANGES.md` | what changed against the submitted version, and why |
| `run_study.R`, `run_jbs.R` | command-line scripts, not used by the app |
| `Scenarios/`, `Reports/`, `Manual.pdf` | belong to the earlier interface; not used by the app |

The studies can also be run from a terminal:

```sh
Rscript paper_sim.R --out results/mine --nsim 500
Rscript paper_figs.R --in results/mine
```

## Speed

The penalised-likelihood search is most of the run time. `native/fmle_fast.c`
carries it out in C, with R's own Nelder-Mead routine and distribution
functions, in the same order of operations as the R code, so the estimates are
the same numbers: every file of a 5,000-trial run came out byte-identical, and
120,000 fits of random count tables on Linux (R 4.6) and the laptop's tests
agree estimate by estimate. A fit takes about 3 ms instead of 41 ms, and the
nine parts of the 5,000-trial run take about 20 minutes on one 8-core laptop.

The library is built with `R CMD SHLIB` the first time it is needed (a C
compiler is required: Rtools on Windows, gcc on Linux and macOS) and is loaded on
every worker. Where it cannot be built, or for a link it has no code for (the
exact exponential link, a toxicity link other than logit and probit), the R
search runs instead, with the same numbers, and a message says so once. The
library is looked for in `native/` of the working folder (`options(lord.native
= "<folder>")` to change); `LORD_FAST=0` in the environment, or
`options(lord.fast = FALSE)`, turns it off. The C file is part of the
fingerprint of a run, like the R files.

## Reproducibility

All random numbers are drawn from the seed before estimation starts, so results
do not depend on the number of cores. Within a scenario, MLE and FMLE use the
same simulated trials.

## License

This project is licensed under the [MIT License](LICENSE). You are free to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, subject to the conditions in the license file.

## Availability

This is unpublished work in progress, circulated privately pending
publication. Questions and feedback are welcome — please contact the authors.
