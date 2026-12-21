# What changed in the code, and why

Branch `LORDS_sensitivity` against `main`. `main` produced the figures of the
submitted paper.

## 1. Changes that move numbers of the submitted paper

The old and new estimators were run on the same simulated trials: the submitted
paper's designs, fixed allocation, seed 42, the rule |target| <= 30, 5000 trials
per cell. These settings are a reconstruction, not the original run files.
"Changed" means that a target dose moved by more than 0.05 or that acceptance
flipped.

**M1 and M2: unchanged** (at most 0.02% of trials, MLE and FMLE).

### M3, MLE

The exponential link is zero below its threshold. The code floored that zero at
1e-12, so each responder below the threshold cost a fixed penalty, and the
search could write off every responder at the lowest dose. Such parameter values
now have zero likelihood.

| n | trials changed | RMSE MED, old -> new | RMSE OBD, old -> new |
|---|---|---|---|
| 30 | 9.3% | 0.84 -> 0.73 | 0.71 -> 0.98 |
| 45 | 19.4% | 0.76 -> 0.65 | 0.61 -> 0.75 |
| 60 | 24.6% | 0.69 -> 0.58 | 0.49 -> 0.61 |
| 90 | 30.6% | 0.62 -> 0.48 | 0.44 -> 0.48 |

The OBD error is larger with the corrected likelihood. The old estimates gave
observed responders zero probability, so they were not maximum likelihood
estimates. Acceptance rates are unchanged.

### M3, FMLE

The penalty is half the log-determinant of the information matrix. R's
`determinant()` returned rounding noise for nearly singular 2x2 matrices, which
could make the penalised likelihood hundreds of units too high. The determinant
is now computed from the Cauchy-Binet sum, which has no cancellation.

| n | trials changed | accepted, old -> new | RMSE MTD, old -> new |
|---|---|---|---|
| 30 | 17.3% | 77.1% -> 90.1% | 1.37 -> 1.49 |
| 45 | 7.2% | 93.0% -> 96.6% | 1.50 -> 1.56 |
| 60 | 3.9% | 96.3% -> 98.9% | 1.52 -> 1.49 |
| 90 | 0.4% | 99.6% -> 99.9% | 1.15 -> 1.15 |

At n = 30 and 45 the MTD error is larger. More trials are accepted now, so the
two errors are not over the same trials.

### M4, FMLE

The penalised likelihood can have several local maxima. One Nelder-Mead search
from the nominal value missed the highest one. At n = 30, 2.4% of trials change
(RMSE OBD 0.89 -> 0.84, MTD 5.06 -> 4.94); at n = 45, 1.5%; from n = 60, none
to speak of.

## 2. Defects in code written for Sections 5-7

These never affected the submitted paper; they were found and fixed before any
number of the new sections was final.

| Defect | Effect |
|---|---|
| The smoothed M3 link had no exact log-probabilities, so they were floored at 1e-12 | an estimate could be 160 log-likelihood units below the maximum on a constructed dataset. In the Section 5 and 6.1 runs no accepted target dose moved by more than 0.002, and no trial changed between accepted and rejected |
| Its OBD was not looked for below z = -0.5 | at some parameter values the OBD was reported as missing; found with a constructed value, no trial of the Section 5 or 6 runs was affected |
| The FMLE with a probit toxicity link could stop at the lower of two maxima | Section 6.2 |
| Sample sizes shared random draws in Section 6.2; values of theta shared one stream in 6.1 | results for different cells were correlated |
| Sections 6.2 and 5 used the same stream | not independent replications |
| A source edit that was not committed did not trigger a rerun; units with different trial counts could be combined | provenance |

## 3. How the FMLE searches now

Starts: the nominal value, a flat toxicity curve, flat curves in both, a
regression fit with 0.5 added to each count, and the best points of two fixed
lattices (slopes at one end dose; probabilities at both end doses). Nelder-Mead
runs from each and the highest maximum is kept. A search that runs out of
iterations is restarted once.

The exact M3 link is searched from the nominal value only (and, with a probit
toxicity link, a flat toxicity start): without any success at the lowest dose
its penalised likelihood has no finite maximum, and a wider search would chase
it. The app uses this link; see section 5.

Evidence that the maximum is found:

- an independent re-implementation, written from the text alone, agreed on all
  1500 datasets it was given (M1-M4 and probit toxicity, n = 30 and 60);
- on 9,200 separate datasets, checked against 80 further starts, one estimate
  was short, by 0.011 in the penalised log likelihood (M4, n = 30, no
  toxicities). It is a second local maximum: OBD 2.9 at the estimate kept, 4.9
  at the higher one. That trial is rejected either way (MTD above 20);
- on 25,000 of the paper's own datasets (Section 5 M4 at n = 30 and 45, M3 at
  n = 30; Section 6.2 oracle and wrong design at n = 30), a wider search found
  no higher maximum.

The last two checks, and the M3 part of the first two, were run while M3 meant
the smoothed link. They have not been repeated for the exact one.

So the search is not exhaustive: a missed maximum is rare, but possible.

## 3b. The search in C

The FMLE search (section 3) now runs in C when a C compiler is available
(`native/fmle_fast.c`, built on first use): the objective of `.make_npll()` and
R's own Nelder-Mead routine, with R's distribution functions and the same
order of operations, so that the estimates are the same numbers and not merely
close to them. Against the R search: 3,200 fits and nine complete 5,000-trial
parts byte-identical on the laptop (R 4.5.2); 120,000 fits of random count
tables on Linux (R 4.6.1), 12,000 on a second Linux machine (R 4.6.2), and a
further 64,000 with probit toxicity, with no difference. Results from different
machines still differ in rare trials (a few in 100,000 by more than 0.001),
as before. The data-independent part of the screening of the lattice starts is
computed once per design, and replicates go to the workers in blocks; neither
changes a number. The nine parts take about 20 minutes on one laptop instead
of about four hours on three machines.

A smaller set of starts (nominal, two flat, regression) was tried and not
adopted: on 100,000 datasets per link the estimate changed by more than 0.001
in 3 to 104 of them (M1-M4), and by up to 1.4% of datasets with the nominal
start alone.

## 4. Other changes

- Seeds are tied to named random-number generators, and a run leaves the
  caller's random state alone.
- One seed gives the same trials on every machine tried (a Windows laptop and
  two Linux servers). Estimates repeat to the last bit on one machine. Between
  machines the optimiser can stop at slightly different points: among accepted
  M2 trials the target doses differed by at most 0.01.
- New: random allocation, a target window, a cap on the design range, a probit
  toxicity link, the smoothed M3 link, D-efficiency and safety of designs under
  other parameter values.
- New scripts `paper_sim.R` and `paper_figs.R` for Figures 3-8 and Tables 2-4.
- The app was rebuilt around them: one set of inputs and four steps (design,
  accuracy, misspecified parameters, misspecified model). Only the paper's
  figures and tables are shown. The PDF report, saved scenarios and undo/redo
  are out for now. Labels say "misspecified" where the draft says "wrong".

Inputs away from the paper's defaults (none of these changes a result at the
defaults, where the highest dose lies above the nominal MTD and the acceptance window
lies inside the search range):

- With a highest dose below the MTD, the uniform comparison design now spreads
  its five doses over [x_L, min(MTD, x_U)], like the D-LORD, instead of up to
  the MTD, which put doses outside the range the other designs use.
- The sensitivity figure is drawn over the same restricted range. It used to go
  to the MTD and then reported that a D-optimal design was not optimal.
- The seed must be a whole number from 0 to 2147483647. A larger or fractional
  seed used to crash the run or to be run as a different seed than its folder
  says.
- Target doses are searched from -15 to 20. A dose range whose acceptance
  window leaves that range is refused with a message, because estimates
  outside it would have been counted as missing. A true MTD outside it no
  longer blanks the count of patients above the MTD: a dose is above it when
  its toxicity probability exceeds Gamma.
- A cell with no accepted trial gives empty efficiencies (not NaN) and a note
  on screen.

## 4b. M3 is the Cauchy link

The authors agreed to replace M3. The Cauchy distribution function
G(z) = 1/2 + arctan(z)/pi is the default (`m3_link = "cauchy"`, engine key
`M3C`, called M3 on every plot and table). Reasons:

- The exponential link has a kink at z = 0 and a support that depends on the
  parameters, so the regularity conditions for the asymptotics of the MLE and
  FMLE and for the information-based D-optimal designs do not hold. The Cauchy
  link is infinitely differentiable with a positive density and finite
  information.
- With the Cauchy link all 51 true sets of Section 6.1 have a D-optimal design
  (the exponential link had 8 without), and no FMLE lacks a finite maximum.
- It is not log-concave (log G is convex in the left tail), so uniqueness of the
  maximum is not guaranteed. The FMLE search was compared with a much wider one
  over 1,680 fits (nominal, uniform and oracle designs, truths 1, 4, 8, 10, 14,
  n = 30 and 60): no fit was short.
- M1, M2, M4 and Section 6.2 are unchanged: their output files are byte-identical
  to those of the exact-M3 run.

The exponential link (`"exact"`) and its smoothed version (`"smooth"`) remain
available for reproducing the earlier runs; the notes about missing designs and
missing maxima appear only for a run that used the exponential link.

## 5. Where the code differs from the draft text of Sections 5-7

The authors need to change the text or ask for the code to change.

- The text says Nelder-Mead from theta = 0, at most 1000 iterations. That
  misses the maximum in 5.6% of M4 trials at n = 30 (0.5% at n = 60), and in
  almost none for M1-M3. In the independent check it also missed it in 7% of
  probit-toxicity datasets. The code searches as described in section 3.
- The text does not mention that the penalised likelihood can have several
  local maxima.
- M3 is now the Cauchy link (section 4b). The rest of this item concerns the
  exact link 1 - exp(-z), z > 0, which the draft text describes; the draft's
  numbers came from the smooth version 1 - (1 + e^{30z})^{-1/30}.
  With the exact link:
  - some true parameter sets have no D-optimal design (ids 4, 8, 12 and 16 at
    delta = 0.2 and 0.3), so their M3 efficiency and oracle entries are empty;
  - in trials with no success at the lowest dose (about a quarter at n = 30,
    1% at n = 90) the penalised likelihood has no finite maximum. The FMLE
    reported is where the search from the nominal values stopped, and such
    trials are counted like any other. "The FMLE always exists" does not hold
    for M3, and whether to count them as no estimate is still open.
- The text finds target doses on a grid with step 0.1 on [-20, 60]; the code
  solves for the root on [-15, 20]. A target outside [-15, 20] is outside the
  acceptance window anyway.
- "The FMLE always exists": the code counts a fit that does not converge as no
  estimate. The results report how often that happens.

## 6. Known and not changed

- The MLE is accepted whether or not `glm` converged, as on `main`. In all
  Section 5 data it did converge.
- With the exact M3 link an FMLE can depend on where the search started
  (section 5).
- The information weights lose precision for toxicity probabilities within
  1e-16 of one, where the fit is heavily penalised anyway.
