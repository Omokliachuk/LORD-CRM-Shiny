# `ORIGINAL_PROB_ESTIMATE`: the Figure 3 acceptance rule

This note documents the `ORIGINAL_PROB_ESTIMATE` flag in `dose_sim_v2.R` —
what it switches, why the switch is needed, and what it does to the app.

Paper references are to `LORDs_Paper3_v1.1_Jul20.tex`.

---

## 1. What the flag controls

Every simulated replicate gets an `exists` flag, written by `run_simulation()`
and set by `passes_filter()`. `ORIGINAL_PROB_ESTIMATE` chooses **which rule
sets it**:

| | `TRUE` (default) | `FALSE` |
|---|---|---|
| name | Pr(estimate exists) | Pr(usable estimate) |
| source | the author scripts in `Prev/` that produced the published figures | the app's own stricter rule |
| symmetric across MLE/FMLE? | **no** | yes |
| `|target|` cap | fixed per method | from the UI's stability-limit input |

Under `TRUE`:

| check | MLE | FMLE |
|---|---|---|
| separation (`detect_separation`) | yes | n/a — Firth always returns a fit |
| θ₂ > 0 and θ₄ > 0 | yes | yes |
| reject NA target dose | yes | **no** |
| `|target|` cap | **30** | **none** |

Under `FALSE`, both methods get the same rule: converged **and** monotone
**and** no NA target **and** every `|target| <= stability_lim` from the UI.

Provenance of the `TRUE` branch — the two conditions that make it asymmetric
are read directly off the original code, not inferred:

- `Prev/MLE-v1.1.R:76` — `if (est_eff[2] <= 0 || est_tox[2] <= 0) return(exists = 0)`
- `Prev/MLE-v1.1.R:82` — `if (any(is.na(targets)) || any(abs(targets) > 30)) return(exists = 0)`
- `Prev/FMLE-v1.1.R:90` — the same monotonicity test, and nothing else
- `Prev/FMLE-v1.1.R:98-100` — the stability check is **commented out** in the
  original, and no NA-target test was ever written for FMLE

## 2. Why the asymmetry matters

It is the mechanism behind Figure 3. The paper reports Pr(MLE) as low as 2%
while Pr(FMLE) stays in 85%–100%; a symmetric rule cannot produce that spread,
because the extra NA and cap tests knock FMLE down too. Applying them to FMLE
is what made the app read low against the paper before this flag existed.

An FMLE replicate whose plug-in target dose is non-invertible therefore counts
as converged, carrying an `NA` into the summaries. That is deliberate and
matches the original. The `na.rm` / `complete.cases` guards in `compute_oc()`
and `rmse_theta()` absorb it, which is why `N_Ascertained` for *MED* or *OBD*
can sit below `N_Converged` in the OC table.

## 3. Scope — it moves three figures, not one

Everything downstream filters on `exists == 1`, so the flag shifts **Figures 3,
4 and 5 together**. That is what the paper does as well: *"Based on the subset
of 'converged' simulations, ... we derived the summary statistics"* (Section
3.2), and Figure 4's own caveat that its results *"were obtained based only on
the 'converged' simulation runs"*.

What the flag does **not** touch: data generation, the estimators, the D-LORD
solver, and the RNG stream. Only the acceptance rule changes, so the two modes
can be compared on byte-identical replicates.

## 4. Where it shows up

| file | effect |
|---|---|
| `dose_sim_v2.R` | `ORIGINAL_PROB_ESTIMATE`, `ORIGINAL_STABILITY_LIM`, the branch in `passes_filter()` |
| `dose_sim_v2.R` | `.existence_labels()` and `.kept_word()` — one source of truth for plot titles, so a chart cannot claim "Pr(estimate exists)" while the stricter rule is active |
| `shiny_ui.R` | the stability-limit input is labelled **Ignored** when the flag is on; the Figure 3 tab explains the asymmetric rule |
| `shiny_server.R` | existence-table headers read `Pr_Exists` / `N_Converged` (display only — CSV field names are unchanged) |

Both constants are named in `run_simulation()`'s worker export list. They have
to be: `foreach` discovers exports by scanning the `%dopar%` body, where
neither appears, and under Shiny they live in the app's private environment
rather than `globalenv()`, so the workers would not otherwise find them.

## 5. Verification

`_fig3_check.R` reproduces Figure 3 headlessly — each model on its own D-LORD,
θ = (0.855, 0.566, −5.768, 1.0), n ∈ {30, 45, 60, 90}, both methods:

```bash
Rscript _fig3_check.R 5000
```

At the paper's 5,000 replicates, against the published bars (page 32 of the
PDF): **mean absolute error 0.0099, 22 of 32 cells within 0.01**. All three
checkpoints stated in Section 3.2 land — max Pr(MLE) 0.629 at M1/n=90 (paper:
63%), M4 MLE 0.017 → 0.147 (paper: 2% → 15%), Pr(FMLE) 0.863–1.000 (paper:
85%–100%). M1 and M4 are near-exact.

Two residuals are larger than Monte-Carlo error (SE ≈ 0.004 near p = 0.9):
**M2 FMLE at n=30 is −0.047**, and **M3 MLE drifts +0.013 → +0.036** with n.
M1 and M4 being near-exact while M2 and M3 drift points at the efficacy fit
rather than the acceptance rule — the `Prev/` scripts only implement M1's
logistic link, so M2's probit and M3's exponential fits are the app's own (M3
goes through Nelder-Mead in `fit_eff_optim()` rather than a GLM, and the logit
separation oracle is used for all four links). No author code exists for those
two links to check against.
