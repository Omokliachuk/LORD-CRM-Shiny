# Locally Optimal Restricted Designs for Phase I–II Dose Finding

An R Shiny application accompanying **"Utility of Locally Optimal Restricted
Designs (LORDs) for Phase I/II Dose Optimization Studies With Contingent
Response Models"** by Oleksandr Sverdlov, Yevgen Ryeznik, Oleksandr Mokliachuk,
and Weng Kee Wong.

One set of inputs — the nominal model values, the toxicity and neutrality
limits, the dose range, the link functions and the simulation settings, on three
sub-tabs (**Model values**, **True assumptions** and **Simulation**) — drives four
steps:

| Step | What it shows |
|---|---|
| **Design** | Outcome probability curves with the restricted D-optimal design and the target doses, and the sensitivity functions, for the chosen working links |
| **Accuracy** | Maximum likelihood (MLE) against Firth-penalised likelihood (FMLE): chance of an acceptable estimate, error of the parameters and of the estimated MED, OBD and MTD |
| **Misspecified parameters** | The design when the true values differ from the nominal ones: D-efficiency, safety and accuracy |
| **Misspecified model** | The design and analysis when the true links differ from the working links |

The **Design** step redraws as the inputs change. The other three are filled by
**Run**. Each step has one sub-tab per figure or table, with its downloads:
figures as PNG or PDF, tables as CSV or LaTeX, and all numbers of a step as CSV.

## Choosing the links

The toxicity link F and the conditional efficacy link G can each be M1 Logistic,
M2 Probit, M3 Cauchy or M4 NegExtr (negative extreme value, also called
complementary log-log). On
the **Model values** tab, tick any of them in each list: every ticked F is run
with every ticked G, and all the combinations are shown.

| Input | Tab | Default |
|---|---|---|
| Working F and G (tick boxes) | Model values | logistic F; all four G |
| True F and G, for the misspecified model (one of each) | True assumptions | probit and probit |
| Size δ of the differences in the misspecified parameters | True assumptions | 0.1, 0.2, 0.3 for D-efficiency; 0.2 for simulated trials |

The same model values θ are used under every link, without rescaling. With one
toxicity link the figures have one panel per efficacy link; with more, the
toxicity links are rows. The misspecified model has one working model per ticked
pair, so its tables and figure show each of them; the logistic/logistic pair is
the one with the paper's settings. Each further toxicity link repeats the
accuracy and parameter studies, and each pair adds a misspecified model, so the
run time grows with the number of ticks. Unticking links after a run only narrows
what is shown.

## Running the app

R ≥ 4.1. Open `D-LORDs.Rproj` in RStudio, or set the working directory to the
repository root, then:

```r
shiny::runApp()
```

Missing packages are installed on first launch (`shiny_deps.R` has the list).
The first run also builds a small C library for the likelihood search (see
Speed); this needs a C compiler (Rtools on Windows, gcc or clang on Linux and
macOS). If the library cannot be built the app still runs, with the same
search written in R, which takes longer.

## Runs

**Run** simulates in a separate R process, so the page stays usable; **Stop**
ends it. The accuracy study comes first, then the misspecified model, then the
misspecified parameters, which take longest. Each step fills as soon as its part
is done.

Results are kept under `results/app/`, one folder per study and the inputs that
study depends on, so a run never overwrites another, the same inputs show their
results again, and changing (say) a true link redoes only its own study. A step
shows only results computed for exactly the values on screen. The misspecified
model shows the pairs already computed and names those that are not.

The default is 500 trials per scenario, which is enough to try things out; all
three studies together take about 5 minutes on a laptop with the default ticks. Use more (the paper uses
5,000) for numbers to be reported.

## Checks on the inputs

A message above **Run** follows the inputs as they are typed. In red, what stops
a run: a slope that is not positive, Γ or Δ outside (0, 1), a dose range
upside down or wider than the search range, an MTD not above the lowest dose, and
sample sizes, trials, seed or CPU cores that are not whole numbers in range. In
yellow, what a run can go ahead with but should be read with care: target doses
out of the order MED ≤ OBD ≤ MTD, outside the doses under study, or an MTD
above the highest dose.

## Undo, redo and the log

Every change of an input, a tick as much as a number, and every opened set is one
step. The two arrow buttons, or Ctrl+Z and Ctrl+Y, go back and forward. The
**App log** under them lists what happened, newest first.

## Saved results

The bar at the top right holds saved results. A saved set is the data of a
finished run and the inputs that made it, nothing drawn: every figure and table
is built again when the set is opened. Pick a set to open it (the inputs change to
its inputs and the results appear at once, without a new run), or press the disk
button to save the results of the current inputs under a name. Changing an input
closes the set. Sets live in `saved/`, one folder each (`saved/<name>/run` and
`saved/<name>/saved.rds`).

Two sets come with the app, both at 5,000 trials with logistic toxicity; sets you
save yourself are not part of the repository.

| Set | Ticked efficacy links | Misspecified model step |
|---|---|---|
| `paper` (the page opens on it) | all four | the four working models |
| `paper - misspecified model` | logistic | the logistic/logistic working model, as in the paper |

To make `paper` again from the
output folder of `paper_sim.R` (the nine unit folders), with the paper's inputs
(such a folder holds the logistic/logistic working model only):

    source("shiny_deps.R"); source("dose_sim_v2.R"); source("robustness.R")
    source("paper_sim.R"); source("paper_figs.R"); source("shiny_run.R")
    s <- app_settings(APP_DEFAULTS)
    plan <- app_plan("results/app", s, 5000)
    plan$dir <- "results/paper"
    app_save("paper", plan, s, 5000)

`app_save()` checks that the numbers in the manifests (trials, seed, model
values, dose range) and the sample sizes in the trials are those of the inputs,
and refuses otherwise. A saved set's manifests keep the R version and the date of each run,
not the machine's name or the time of day.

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

Most of a run is spent finding the maximum of the penalised likelihood. That
search is written in C (`native/fmle_fast.c`) and called from R. It uses R's own
Nelder-Mead routine and distribution functions and evaluates the likelihood in
the same order of operations as the R code, so the estimates are the same
numbers, not just close ones. `tests/testthat/test-native.R` checks this, and so
did a complete 5,000-trial run (every file identical) and about 200,000 fits of
random count tables on two Linux machines.

One fit, n = 60, one core of a laptop (R 4.5.2):

| Efficacy link | M1 logistic | M2 probit | M3 Cauchy | M4 negative extreme |
|---|---|---|---|---|
| Time per fit | 3.1 ms | 3.6 ms | 2.7 ms | 4.5 ms |

Whole parts at 5,000 trials per scenario, design calculation included:

| Part | 1 core (laptop) | Laptop, 14 workers | Linux server, 22 workers |
|---|---|---|---|
| Misspecified parameters, M3 | 16.0 min | 3.8 min | 4.7 min |
| Misspecified parameters, M4 | – | 4.6 min | 5.0 min |
| Misspecified parameters, M1 / M2 | – | 3.8 / 4.1 min | – |
| Misspecified model | – | 0.9 min | – |
| Accuracy, one model | – | 0.3 min | – |
| All nine parts | – | 18.5 min | – |

The laptop has 16 logical cores; the server has 24. With the default 500 trials
all nine parts take about 5 minutes on the laptop, most of it the design
calculations and the start of the workers, which do not grow with the number of
trials.

The library is built with `R CMD SHLIB` the first time it is needed and is
loaded on every worker. For a model it has no code for (the exact exponential
link, a toxicity link other than logit and probit) or where it cannot be built,
the search written in R runs instead, with the same numbers, and a message says
so once. The library is looked for in `native/` of the working folder
(`options(lord.native = "<folder>")` to change); `LORD_FAST=0` in the
environment, or `options(lord.fast = FALSE)`, turns it off. The C file is part
of the fingerprint of a run, like the R files.

## Reproducibility

All random numbers are drawn from the seed before estimation starts, so results
do not depend on the number of cores. Within a scenario, MLE and FMLE use the
same simulated trials. The same seed gives the same numbers on the same
machine; on another machine (another R version or compiler) the estimates of
a very few trials, under 0.1% in the runs compared, differ in the last digits
or occasionally by more; no failure flag changed.

## License

This project is licensed under the [MIT License](LICENSE). You are free to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, subject to the conditions in the license file.

## Availability

This is unpublished work in progress. Questions and feedback are welcome —
please contact the authors.
