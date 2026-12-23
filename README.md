# Locally Optimal Restricted Designs for Phase I–II Dose Finding

An R Shiny application accompanying **"Utility of Locally Optimal Restricted
Designs (LORDs) for Phase I/II Dose Optimization Studies With Contingent
Response Models"** by Oleksandr Sverdlov, Yevgen Ryeznik, Oleksandr Mokliachuk,
and Weng Kee Wong.

**This branch is the view-only version.** It runs no simulations: every figure
and table is drawn from results computed beforehand, 5,000 trials per scenario.
To use your own model values, doses or sample sizes, use the
[full application](https://github.com/Omokliachuk/LORD-CRM-Shiny).

## What you can choose

| Choice | Default |
|---|---|
| Working toxicity link F and efficacy link G (tick any of M1 Logistic, M2 Probit, M3 Cauchy, M4 NegExtr) | logistic F; all four G |
| True F and G, for the misspecified model | probit and probit |

All combinations of these are included. Every other value is fixed and shown in
the side bar.

## Running it

R >= 4.1. From the repository root:

```r
shiny::runApp()
```

Missing packages are installed on first launch (`shiny_deps.R` has the list).
No C compiler is needed.

## The data

`data/` holds, for each study and link combination, the designs, target doses,
efficiencies, the run manifest and a `summary.csv` of the simulated trials. The
trial rows themselves are not included. `build_view_data.R` makes `data/` from
finished runs of the full application's engine, using the same summary
functions that draw the full application's figures and tables.

## License

This project is licensed under the [MIT License](LICENSE). You are free to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, subject to the conditions in the license file.

## Availability

This is unpublished work in progress. Questions and feedback are welcome —
please contact the authors.
