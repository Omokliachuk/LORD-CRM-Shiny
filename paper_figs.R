# paper_figs.R — Figures 3-8 and Tables 2-4 of Sections 5-7
# =============================================================================
# Reads the unit folders written by paper_sim.R and nothing else, so figures and
# tables can be redrawn without simulating again. No engine code is needed.
#
#   Rscript paper_figs.R --in results/paper --out results/paper/output
#
# All measures are over accepted trials (fail == 0). "_se" columns are Monte
# Carlo standard errors.
# =============================================================================

PF_MODELS <- c("M1", "M2", "M3", "M4")
PF_MODEL_LABEL <- c(M1 = "M1: Logistic", M2 = "M2: Probit",
                    M3 = "M3: Cauchy", M4 = "M4: Negative Extreme")
# the panel labels of a run: M3 is named after the link that run used
pf_model_labels <- function(d) {
  lab <- PF_MODEL_LABEL
  lab[["M3"]] <- switch(if (is.null(d$m3_link)) "cauchy" else d$m3_link,
    exact = "M3: Exponential", smooth = "M3: Exponential (smoothed)",
    "M3: Cauchy")
  # the four names are those of the efficacy link; another toxicity link is added
  if (!is.null(d$tox_link) && !d$tox_link %in% c("logit", "unknown"))
    lab <- setNames(paste0(lab, ", ", PF_TOX_LABEL[[d$tox_link]], " toxicity"),
                    names(lab))
  lab
}
# figures spell the name out; menus and tables use the short "NegExtr"
PF_TOX_LABEL <- c(probit = "Probit", cauchit = "Cauchy",
                  cloglog = "Negative Extreme")

# The units write a link pair in lower case ("logit/cloglog"); shown, each link
# goes by the same name as its model
pf_link_names <- function(x) {
  map <- c(logit = "Logistic", probit = "Probit", cauchy = "Cauchy",
           cloglog = "NegExtr")
  for (k in names(map))
    x <- gsub(paste0("(?<![A-Za-z])", k, "(?![A-Za-z])"), map[[k]], x,
              perl = TRUE)
  x
}
PF_SCHEME <- c(Oracle = "Oracle", DesignMisspec = "Misspecified design only",
               AnalysisMisspec = "Misspecified analysis only",
               FullMisspec = "Misspecified design and analysis")
PF_DOSE <- c(MinED = "MED", OBD = "OBD", MTD = "MTD")

# -----------------------------------------------------------------------------
# Statistics
# -----------------------------------------------------------------------------
.rmse_se <- function(e2) {
  n <- length(e2)
  if (n < 2 || mean(e2) == 0) return(NA_real_)
  stats::sd(e2) / (2 * sqrt(mean(e2)) * sqrt(n))       # delta method
}

# Measures of one scenario. `trials` has fail, a1 b1 a2 b2, MinED OBD MTD.
summarise_trials <- function(trials, theta, targets) {
  S   <- nrow(trials)
  ok  <- trials$fail == 0
  acc <- trials[ok, , drop = FALSE]
  n   <- nrow(acc)
  pr  <- n / S
  out <- list(S = S, S_acc = n, pr_acc = pr,
              pr_acc_se = sqrt(pr * (1 - pr) / S),
              no_estimate = mean(trials$fail == 1),
              slope_fail  = mean(trials$fail == 2),
              window_fail = mean(trials$fail == 3))

  rmse1 <- rmse1_se <- rmse2 <- rmse2_se <- NA_real_
  if (n > 0) {
    E  <- sweep(as.matrix(acc[c("a1", "b1", "a2", "b2")]), 2, theta)
    M  <- crossprod(E) / n
    e2 <- rowSums(E^2)
    rmse1    <- sqrt(mean(e2))
    rmse1_se <- .rmse_se(e2)
    # det(MSE) of fewer than 4 error vectors is 0 by construction
    if (n >= 4) {
      d <- determinant(M, logarithm = TRUE)
      if (d$sign > 0) {
        rmse2 <- exp(as.numeric(d$modulus) / 8)
        # influence of one trial on log det(M)/8 is (e' M^-1 e - 4) / 8
        inf <- tryCatch((rowSums((E %*% solve(M)) * E) - 4) / 8,
                        error = function(err) NULL)
        if (!is.null(inf)) rmse2_se <- rmse2 * stats::sd(inf) / sqrt(n)
      }
    }
  }
  out <- c(out, list(rmse1 = rmse1, rmse1_se = rmse1_se,
                     rmse2 = rmse2, rmse2_se = rmse2_se))

  for (z in names(PF_DOSE)) {
    est <- acc[[z]]
    err <- est - targets[[z]]
    out[[paste0(z, "_bias")]]    <- if (n) mean(err) else NA_real_
    out[[paste0(z, "_bias_se")]] <- if (n > 1) stats::sd(err) / sqrt(n) else NA_real_
    out[[paste0(z, "_rmse")]]    <- if (n) sqrt(mean(err^2)) else NA_real_
    out[[paste0(z, "_rmse_se")]] <- .rmse_se(err^2)
    out[[paste0(z, "_median")]]  <- if (n) stats::median(est) else NA_real_
    out[[paste0(z, "_mean")]]    <- if (n) mean(est) else NA_real_
  }
  as.data.frame(out)
}

# {RMSE_oracle / RMSE}^2 of one target. The two sets of trials share their
# random numbers trial by trial, which the standard error uses.
relative_efficiency <- function(oracle, other, target, truth) {
  part <- function(t) {
    ok  <- t$fail == 0
    e2  <- (t[[target]] - truth)^2
    # no accepted trial: no error to speak of, and no efficiency (not NaN)
    mse <- if (any(ok)) mean(e2[ok]) else NA_real_
    p   <- mean(ok)
    list(mse = mse, inf = ifelse(ok, (e2 - mse) / (p * mse), 0))
  }
  o <- part(oracle)
  w <- part(other)
  re <- o$mse / w$mse
  if (is.na(re)) return(list(re = NA_real_, se = NA_real_))
  se <- if (length(o$inf) == length(w$inf) && length(o$inf) > 1)
    re * stats::sd(o$inf - w$inf) / sqrt(length(o$inf)) else NA_real_
  list(re = re, se = se)
}

# -----------------------------------------------------------------------------
# Reading
# -----------------------------------------------------------------------------
.pf_read <- function(dir, unit, name) {
  f <- file.path(dir, unit, name)
  if (!file.exists(f)) f <- paste0(f, ".gz")
  utils::read.csv(f, stringsAsFactors = FALSE)
}

# A unit holds its trial rows, or, in the view-only app, the summary of them
.pf_trials <- function(dir, unit) {
  if (file.exists(file.path(dir, unit, "summary.csv"))) return(NULL)
  .pf_read(dir, unit, "trials.csv")
}
.pf_summary <- function(dir, unit) {
  if (!file.exists(file.path(dir, unit, "summary.csv"))) return(NULL)
  .pf_read(dir, unit, "summary.csv")
}

.pf_models <- function(dir) {
  m <- .pf_read(dir, "s62", "models.csv")
  m$model <- pf_link_names(m$model)
  m
}

# `parts` picks the studies to read, so that a finished one can be shown while
# the others are still running
load_paper <- function(dir, parts = c("s5", "s61", "s62"), models = PF_MODELS) {
  units <- c(if ("s5" %in% parts) paste0("s5_", models),
             if ("s61" %in% parts) paste0("s61_", models),
             if ("s62" %in% parts) "s62")
  done  <- file.exists(file.path(dir, units, "manifest.dcf"))
  if (!all(done))
    stop("units not finished in ", dir, ": ",
         paste(units[!done], collapse = ", "))
  info <- lapply(units, function(u)
    as.list(read.dcf(file.path(dir, u, "manifest.dcf"))[1, ]))
  names(info) <- units
  settings <- function(k)
    vapply(info, function(i) if (is.null(i[[k]])) "unknown" else i[[k]],
           character(1))
  # "unknown" means the field was not recorded when that unit finished, not
  # that it differs: a set can mix units written before the field existed with
  # units rerun after. Only recorded values are compared.
  for (k in c("N_sim", "seed", "theta0", "window", "m3_link", "tox_link")) {
    v <- unique(settings(k))
    if (length(setdiff(v, "unknown")) > 1)
      stop("the units disagree on ", k, ": ",
           paste(v, collapse = " / "))
  }
  # code_id and source may legitimately differ: one unit can be rerun after a
  # code change while the rest of the set keeps the old build. The settings
  # above pin what the studies share; provenance.txt lists each unit's build.
  for (k in c("code_id", "source")) {
    v <- setdiff(unique(settings(k)), "unknown")
    if (length(v) > 1)
      message("note: ", k, " differs across units of ", dir, ": ",
              paste(v, collapse = " / "))
  }
  known <- setdiff(unique(settings("tox_link")), "unknown")
  if (length(known) == 0) known <- "logit"
  list(dir = dir, info = info, m3_link = info[[1]]$m3_link,
       tox_link = known[1],
       theta0 = as.numeric(strsplit(info[[1]]$theta0, " ")[[1]]),
       s5 = if ("s5" %in% parts) lapply(setNames(models, models), function(m) {
         u <- paste0("s5_", m)
         list(trials = .pf_trials(dir, u), summary = .pf_summary(dir, u),
              targets = .pf_read(dir, u, "targets.csv"),
              design = .pf_read(dir, u, "design.csv"))
       }),
       s61 = if ("s61" %in% parts) lapply(setNames(models, models), function(m) {
         u <- paste0("s61_", m)
         list(trials = .pf_trials(dir, u), summary = .pf_summary(dir, u),
              targets = .pf_read(dir, u, "targets.csv"),
              designs = .pf_read(dir, u, "designs.csv"),
              efficiency = .pf_read(dir, u, "efficiency.csv"))
       }),
       s62 = if ("s62" %in% parts) list(trials = .pf_trials(dir, "s62"),
                  summary = .pf_summary(dir, "s62"),
                  models = .pf_models(dir),
                  designs = .pf_read(dir, "s62", "designs.csv"),
                  efficiency = .pf_read(dir, "s62", "efficiency.csv")))
}

# -----------------------------------------------------------------------------
# Several links at once
# -----------------------------------------------------------------------------
# The rows of one study, as the app plans them (part, tox, eff, unit, dir).
# One cell is read as ever. Several are kept side by side in `cells`, one per
# toxicity link, or one per pair for the misspecified model.
load_cells <- function(rows) {
  part <- rows$part[1]
  key <- if (part == "s62") paste(rows$tox, rows$eff) else rows$tox
  cells <- lapply(split(rows, factor(key, unique(key))), function(g) {
    d <- load_paper(g$dir[1], parts = part,
                    models = if (part == "s62") PF_MODELS else g$eff)
    d$work_eff <- g$eff[1]
    d
  })
  if (length(cells) == 1) return(cells[[1]])
  d <- cells[[1]]
  d$cells <- unname(cells)
  # the panels say the toxicity link themselves
  d$tox_link <- "logit"
  d
}

# f() of every cell, with columns that say which it was
.pf_cells <- function(d, f, pair = FALSE) {
  if (is.null(d$cells)) return(f(d))
  r <- do.call(rbind, lapply(d$cells, function(x) {
    who <- data.frame(tox = x$tox_link)
    if (pair) who$working <- x$work_eff
    cbind(who, f(x), row.names = NULL)
  }))
  rownames(r) <- NULL
  r
}

PF_TOX_NAME  <- c(logit = "Logistic", probit = "Probit", cauchit = "Cauchy",
                  cloglog = "NegExtr")
PF_TOX_STRIP <- setNames(
  paste("Toxicity:", sub("NegExtr", "Negative Extreme", PF_TOX_NAME)),
  names(PF_TOX_NAME))

# the toxicity panels of a summary, or NULL when there is one link only
.pf_tox_panel <- function(tox)
  if (length(unique(tox)) > 1) factor(PF_TOX_STRIP[tox], levels = PF_TOX_STRIP)

# rows ~ model, the rows split by toxicity link when there are several
.pf_grid_formula <- function(rows, tox)
  stats::reformulate("model", response = paste(c(rows, if (tox) "toxlab"),
                                               collapse = " + "))

# -----------------------------------------------------------------------------
# Summaries
# -----------------------------------------------------------------------------
sec5_summary <- function(d) .pf_cells(d, .sec5_summary)

.sec5_summary <- function(d) {
  one <- function(m) {
    u <- d$s5[[m]]
    if (!is.null(u$summary)) return(u$summary)
    g <- split(u$trials, list(u$trials$method, u$trials$n), drop = TRUE)
    do.call(rbind, lapply(g, function(t) {
      cbind(model = m, method = t$method[1], n = t$n[1],
            summarise_trials(t, d$theta0, unlist(u$targets[1, ])),
            separated = mean(t$sep_tox | t$sep_eff),
            sep_tox = mean(t$sep_tox), sep_eff = mean(t$sep_eff),
            tox_rate = mean(t$n_tox / t$n))
    }))
  }
  r <- do.call(rbind, lapply(names(d$s5), one))
  r <- r[order(r$model, r$n, r$method), ]
  rownames(r) <- NULL
  r
}

# sign pattern of each corner, e.g. "--+-"
.pf_grid <- function(delta, theta0) {
  s <- rbind(0, as.matrix(expand.grid(c(-1, 1), c(-1, 1), c(-1, 1), c(-1, 1))))
  list(theta = sweep(1 + delta * s, 2, theta0, "*"),
       signs = apply(s, 1, function(r)
         paste(c("-", "0", "+")[r + 2], collapse = "")))
}

sec61_simulation <- function(d) .pf_cells(d, .sec61_simulation)

.sec61_simulation <- function(d) {
  one <- function(m) {
    u <- d$s61[[m]]
    if (!is.null(u$summary)) return(u$summary)
    g <- split(u$trials, list(u$trials$delta, u$trials$true_id, u$trials$config),
               drop = TRUE)
    r <- do.call(rbind, lapply(g, function(t) {
      delta <- t$delta[1]; j <- t$true_id[1]
      tg <- u$targets[u$targets$delta == delta & u$targets$id == j, ]
      cbind(model = m, delta = delta, true_id = j, config = t$config[1],
            summarise_trials(t, .pf_grid(delta, d$theta0)$theta[j, ],
                             unlist(tg[c("MinED", "OBD", "MTD")])),
            tox_rate = mean(t$n_tox / t$n))
    }))
    # at the centre point the oracle is the nominal design
    centre <- r[r$true_id == 1 & r$config == "Nominal", ]
    if (nrow(centre)) { centre$config <- "Oracle"; r <- rbind(r, centre) }
    r
  }
  r <- do.call(rbind, lapply(names(d$s61), one))
  r <- r[order(r$model, r$true_id, r$config), ]
  rownames(r) <- NULL
  r
}

sec61_efficiency <- function(d) .pf_cells(d, .sec61_efficiency)

.sec61_efficiency <- function(d) {
  r <- do.call(rbind, lapply(names(d$s61), function(m)
    cbind(model = m, d$s61[[m]]$efficiency)))
  rownames(r) <- NULL
  r
}

sec62_simulation <- function(d) .pf_cells(d, .sec62_simulation, pair = TRUE)

.sec62_simulation <- function(d) {
  if (!is.null(d$s62$summary)) return(d$s62$summary)
  t  <- d$s62$trials
  tr <- d$s62$models[1, ]                                       # the truth
  theta <- unlist(tr[paste0("theta", 1:4)])
  targets <- unlist(tr[c("MinED", "OBD", "MTD")])
  rows <- list()
  for (n in sort(unique(t$n))) {
    oracle <- t[t$n == n & t$config == "Oracle", ]
    for (s in names(PF_SCHEME)) {
      u  <- t[t$n == n & t$config == s, ]
      ok <- u$fail == 0
      re <- lapply(setNames(names(PF_DOSE), names(PF_DOSE)), function(z)
        relative_efficiency(oracle, u, z, targets[[z]]))
      m <- summarise_trials(u, theta, targets)
      # a working logit model estimates its own parameters, not the truth's
      if (s %in% c("AnalysisMisspec", "FullMisspec"))
        m[grep("^rmse[12]", names(m))] <- NA_real_
      rows[[length(rows) + 1]] <- cbind(
        n = n, config = s, scheme = PF_SCHEME[[s]], m,
        MinED_RE = re$MinED$re, MinED_RE_se = re$MinED$se,
        OBD_RE = re$OBD$re, OBD_RE_se = re$OBD$se,
        MTD_RE = re$MTD$re, MTD_RE_se = re$MTD$se,
        pi2_rel_median = stats::median(u$pi2_at_OBD[ok] / u$pi2_max[ok]),
        pi3_at_MTD_median = stats::median(u$pi3_at_MTD[ok]),
        tox_rate = mean(u$n_tox / u$n))
    }
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# Tables
# -----------------------------------------------------------------------------
# `delta` is the size of the difference the trials were simulated at
table2 <- function(d, delta = c(d$s61[[1]]$trials$delta,
                                 d$s61[[1]]$summary$delta)[1]) {
  if (!is.null(d$cells)) {
    parts <- lapply(d$cells, function(x)
      cbind(tox = PF_TOX_NAME[[x$tox_link]], table2(x, delta)))
    r <- do.call(rbind, parts)
    attr(r, "first_model") <- names(d$s61)[1]
    return(r)
  }
  models <- names(d$s61)
  first  <- models[1]
  eff <- sec61_efficiency(d)
  eff <- eff[eff$delta == delta & eff$design == "LORD" & eff$design_id == 1, ]
  ids <- sort(unique(eff$true_id))
  g   <- .pf_grid(delta, d$theta0)
  m1  <- eff[eff$model == first, ]
  m1  <- m1[match(ids, m1$true_id), ]
  tg  <- d$s61[[first]]$targets
  tg  <- tg[tg$delta == delta, ]
  r <- data.frame(id = as.integer(ids), signs = g$signs[ids],
                  MTD = tg$MTD[match(ids, tg$id)])
  for (m in models) {
    e <- eff[eff$model == m, ]
    r[[paste0("eff_", m)]] <- e$efficiency[match(ids, e$true_id)]
  }
  r$pi3_top <- m1$max_tox
  r$tox_rate <- m1$exp_tox
  r$above_MTD <- m1$w_above_mtd
  for (m in models[-1]) {
    e <- eff[eff$model == m, ]
    r[[paste0("above_MTD_", m)]] <- e$w_above_mtd[match(ids, e$true_id)]
  }
  attr(r, "first_model") <- first
  r
}

table3 <- function(d) {
  if (!is.null(d$cells)) return(.table3_pairs(d$cells))
  des <- d$s62$designs
  support <- vapply(d$s62$efficiency$design, function(k) {
    s <- des[des$design == k, ]
    if (startsWith(k, "Uniform"))
      sprintf("%d equally spaced doses (%s each)", nrow(s),
              format(round(s$w[1], 3)))
    else paste(sprintf("%.2f (%.3f)", s$x, s$w), collapse = "; ")
  }, character(1))
  designs <- cbind(d$s62$efficiency[1], support = unname(support),
                   d$s62$efficiency[-1])
  # the link pairs of the truth and of the working model, for the LaTeX labels
  attr(designs, "pairs") <- sub("^\\S+: (\\S+).*", "\\1", d$s62$models$model[1:2])
  list(models = d$s62$models, designs = designs)
}

table4 <- function(d) {
  if (!is.null(d$cells)) {
    r <- do.call(rbind, lapply(d$cells, function(x)
      cbind(working = .pf_pair(x), table4(x))))
    rownames(r) <- NULL
    return(r)
  }
  s <- sec62_simulation(d)
  s[c("n", "scheme", "pr_acc", "OBD_bias", "OBD_rmse", "OBD_RE",
      "MinED_rmse", "MinED_RE", "MTD_median", "MTD_RE", "pi2_rel_median",
      "pi3_at_MTD_median", "tox_rate")]
}

# the working pair of a cell, as the models table names it: "logit/probit"
.pf_pair <- function(d) sub("^\\S+: (\\S+).*", "\\1", d$s62$models$model[2])

# Table 3 of several working pairs: the truth and its design once, then each
# pair's rows, named after the pair
.table3_pairs <- function(cells) {
  each <- lapply(cells, table3)
  models <- do.call(rbind, c(list(each[[1]]$models[1, ]),
    lapply(seq_along(cells), function(i) {
      m <- each[[i]]$models[-1, ]
      m$model <- sub("^Working: limit", paste0("Working: ", .pf_pair(cells[[i]]),
                                               " limit"), m$model)
      m
    })))
  designs <- do.call(rbind, c(list(each[[1]]$designs[1, ]),
    lapply(seq_along(cells), function(i) {
      des <- each[[i]]$designs[-1, ]
      des$design <- paste0(des$design, " [", .pf_pair(cells[[i]]), "]")
      des
    })))
  rownames(models) <- rownames(designs) <- NULL
  attr(designs, "pairs") <- attr(each[[1]]$designs, "pairs")
  list(models = models, designs = designs)
}

# Headings for the tables on screen. The CSV files keep the names of the
# columns; the LaTeX files have their own two-level headings.
PF_TABLE_HEADINGS <- list(
  table2 = c(tox = "Toxicity F", id = "Set", signs = "Signs", MTD = "MTD",
             eff_M1 = "D-eff. M1", eff_M2 = "D-eff. M2", eff_M3 = "D-eff. M3",
             eff_M4 = "D-eff. M4", pi3_top = "\u03c0\u2083(top)",
             tox_rate = "Tox. rate", above_MTD = "Above MTD, M1",
             above_MTD_M2 = "Above MTD, M2", above_MTD_M3 = "Above MTD, M3",
             above_MTD_M4 = "Above MTD, M4"),
  table3a = c(model = "Model", theta1 = "\u03b81", theta2 = "\u03b82",
              theta3 = "\u03b83", theta4 = "\u03b84", MinED = "MED",
              OBD = "OBD", MTD = "MTD",
              pi2_true_at_OBD_rel = "\u03c0\u2082 at OBD, relative",
              pi3_true_at_MTD = "\u03c0\u2083 at MTD"),
  table3b = c(design = "Design", support = "Support points (weights)",
              efficiency = "D-efficiency", top_dose = "Highest dose",
              max_tox = "\u03c0\u2083(top)", exp_tox = "Tox. rate",
              w_above_mtd = "Above MTD"),
  table4 = c(working = "Working model", n = "n", scheme = "Scheme", pr_acc = "Pr(accepted)",
             OBD_bias = "OBD bias", OBD_rmse = "OBD RMSE", OBD_RE = "OBD RE",
             MinED_rmse = "MED RMSE", MinED_RE = "MED RE",
             MTD_median = "MTD median", MTD_RE = "MTD RE",
             pi2_rel_median = "\u03c0\u2082 at est. OBD / max",
             pi3_at_MTD_median = "\u03c0\u2083 at est. MTD",
             tox_rate = "Tox. rate"))

table_display <- function(key, x) {
  h <- PF_TABLE_HEADINGS[[key]]
  if (is.null(h)) stop("No table called ", key, ".", call. = FALSE)
  if (key == "table2" && !is.null(attr(x, "first_model")))
    h[["above_MTD"]] <- paste("Above MTD,", attr(x, "first_model"))
  miss <- setdiff(names(x), names(h))
  if (length(miss))
    stop("No heading for ", paste(miss, collapse = ", "), " in ", key,
         call. = FALSE)
  names(x) <- unname(h[names(x)])
  # the labels of the designs and models spell their symbols in code
  for (j in which(vapply(x, is.character, logical(1))))
    x[[j]] <- .pf_symbols(x[[j]])
  x
}

.pf_symbols <- function(x) {
  x <- gsub("theta0", "\u03b80", x, fixed = TRUE)
  x <- gsub("theta*", "\u03b8*", x, fixed = TRUE)
  gsub("working X_R", "working range", x, fixed = TRUE)
}

# -----------------------------------------------------------------------------
# LaTeX
# -----------------------------------------------------------------------------
.f <- function(x, k = 2) {
  r <- formatC(round(x, k) + 0, format = "f", digits = k)   # + 0: no "-0.00"
  r <- sub("^-(0\\.0+)$", "\\1", r)
  ifelse(is.na(x), "--", sub("^-", "$-$", r))
}

.tex_table <- function(align, head, body, rules = integer(0)) {
  lines <- paste0(apply(body, 1, paste, collapse = " & "), " \\\\")
  for (i in rev(rules)) lines <- append(lines, "\\midrule", after = i)
  c(paste0("\\begin{tabular}{", align, "}"), "\\toprule", head, "\\midrule",
    lines, "\\bottomrule", "\\end{tabular}")
}

.tex_each <- function(x, column, what, f) {
  unlist(lapply(split(x, factor(x[[column]], unique(x[[column]]))), function(g) {
    g[[column]] <- NULL
    c(paste0("% ", what, ": ", x[[column]][match(rownames(g)[1], rownames(x))]),
      f(g), "")
  }), use.names = FALSE)
}

tex_table2 <- function(t2) {
  if ("tox" %in% names(t2))
    return(.tex_each(t2, "tox", "toxicity link", tex_table2))
  models <- sub("^eff_", "", grep("^eff_", names(t2), value = TRUE))
  k <- length(models)
  body <- cbind(t2$id, paste0("$", t2$signs, "$"), .f(t2$MTD),
                do.call(cbind, lapply(t2[paste0("eff_", models)], .f)),
                .f(t2$pi3_top), .f(t2$tox_rate), .f(t2$above_MTD))
  .tex_table(paste0("rcr", strrep("r", k + 3)), c(
    paste0("& & & \\multicolumn{", k, "}{c}{$\\effD$ of nominal D-LORD} & ",
           "\\multicolumn{3}{c}{Safety (", models[1], ")} \\\\"),
    paste0("\\cmidrule(lr){4-", 3 + k, "}\\cmidrule(lr){", 4 + k, "-", 6 + k, "}"),
    paste("id & signs & $\\MTD$ &", paste(models, collapse = " & "),
          "& $\\pi_3$(top) &", "tox.\\ rate & above $\\MTD$ \\\\")),
    body, rules = which(t2$id %in% c(2, 6, 10, 14)) - 1)
}

tex_table3a <- function(m) {
  label <- sub("theta0", "$\\btheta_0$", m$model, fixed = TRUE)
  label <- sub("theta*", "$\\btheta^*$", label, fixed = TRUE)
  body <- cbind(label, .f(m$theta1, 3), .f(m$theta2, 3), .f(m$theta3, 3),
                .f(m$theta4, 3), .f(m$MinED), .f(m$OBD), .f(m$MTD),
                .f(m$pi2_true_at_OBD_rel, 3), .f(m$pi3_true_at_MTD, 3))
  .tex_table("lrrrrrrrcc", paste(
    "& $\\theta_1$ & $\\theta_2$ & $\\theta_3$ & $\\theta_4$ & $\\MED$ &",
    "$\\OBD$ & $\\MTD$ & $\\pi_2(\\OBD)/\\pi_2^{\\max}$ & $\\pi_3(\\MTD)$ \\\\"),
    body)
}

tex_table3b <- function(des) {
  pairs <- attr(des, "pairs")
  if (is.null(pairs)) pairs <- c("Probit/Probit", "Logistic/Logistic")
  label <- if (nrow(des) == 4)
    c(paste0("Oracle D-LORD (", pairs[1], ")"),
      paste0("Working D-LORD (", pairs[2], ")"),
      "D-optimal for the truth on the working $\\XR$",
      "Uniform on the working $\\XR$")
  else {                             # several working pairs: named in the rows
    l <- sub("working X_R", "working $\\XR$", des$design, fixed = TRUE)
    c(paste0(l[1], " (", pairs[1], ")"), l[-1])
  }
  body <- cbind(label, gsub("-([0-9])", "$-$\\1", des$support),
                .f(des$efficiency, 3), .f(des$max_tox, 3), .f(des$exp_tox, 3),
                .f(des$w_above_mtd, 2))
  .tex_table(paste0(">{\\raggedright\\arraybackslash}p{3.6cm}",
                    ">{\\raggedright\\arraybackslash}p{5.4cm}cccc"),
             paste("Design & Support points (weights) & $\\effD$ &",
                   "$\\pi_3$(top) & tox.\\ rate & above $\\MTD$\\\\"), body)
}

tex_table4 <- function(t4) {
  if ("working" %in% names(t4))
    return(.tex_each(t4, "working", "working model", tex_table4))
  body <- cbind(t4$n, t4$scheme, .f(t4$pr_acc), .f(t4$OBD_bias),
                .f(t4$OBD_rmse), .f(t4$OBD_RE), .f(t4$MinED_rmse),
                .f(t4$MinED_RE), .f(t4$MTD_median), .f(t4$MTD_RE),
                .f(t4$pi2_rel_median, 3), .f(t4$pi3_at_MTD_median),
                .f(t4$tox_rate, 3))
  .tex_table("llcrrrrrrrccc", c(
    paste("& & & \\multicolumn{3}{c}{$\\OBD$} & \\multicolumn{2}{c}{$\\MED$} &",
          "\\multicolumn{2}{c}{$\\MTD$} &",
          "\\multicolumn{3}{c}{Under the true model} \\\\"),
    paste("\\cmidrule(lr){4-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}",
          "\\cmidrule(lr){11-13}", sep = ""),
    paste("$n$ & Scheme & Pr(acc) & Bias & RMSE & RE & RMSE & RE & Median &",
          "RE & $\\pi_2(\\widehat{\\OBD})/\\pi_2^{\\max}$ &",
          "$\\pi_3(\\widehat{\\MTD})$ & Tox.\\ rate \\\\")),
    body, rules = if (nrow(t4) > 4) seq(4, nrow(t4) - 4, by = 4) else integer(0))
}

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
PF_METHOD_COL <- c(MLE = "#00BFC4", FMLE = "#F8766D")
PF_DESIGN_LABEL <- c(Oracle = "Oracle D-LORD (true \u03b8)",
                     Nominal = "Nominal D-LORD (\u03b80)",
                     Uniform = "Uniform (5 doses)")

# One text style for every figure: regular weight for axes and legends, bold
# only for the panel titles, one family for labels and numbers alike.
.pf_theme <- function() {
  ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(legend.position = "top",
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", size = 13),
                   axis.title = ggplot2::element_text(face = "plain", size = 13),
                   axis.text = ggplot2::element_text(face = "plain", size = 11),
                   legend.title = ggplot2::element_text(face = "plain"),
                   legend.text = ggplot2::element_text(face = "plain"))
}

.pf_model_factor <- function(m, lab = PF_MODEL_LABEL) factor(lab[m], levels = lab)

fig3 <- function(d, s5 = sec5_summary(d)) {
  toxlab <- if (!is.null(s5[["tox"]])) .pf_tox_panel(s5[["tox"]])
  s5$toxlab <- toxlab
  s5$model <- .pf_model_factor(s5$model, pf_model_labels(d))
  s5$method <- factor(s5$method, levels = names(PF_METHOD_COL))
  s5$n_lab <- factor(paste0("n=", s5$n), levels = paste0("n=", sort(unique(s5$n))))
  dodge <- ggplot2::position_dodge(width = 0.95)
  ggplot2::ggplot(s5, ggplot2::aes(n_lab, pr_acc, fill = method)) +
    ggplot2::geom_col(position = dodge, width = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = sub("^0", "", .f(pr_acc))),
                       position = dodge, vjust = -0.5, size = 3.6) +
    (if (is.null(toxlab)) ggplot2::facet_wrap(~model, nrow = 1)
     else ggplot2::facet_grid(toxlab ~ model)) +
    ggplot2::scale_fill_manual("Method", values = PF_METHOD_COL) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.1), limits = c(0, 1.06)) +
    ggplot2::labs(x = "Sample size", y = "Pr(acceptable estimate)") +
    .pf_theme()
}

.pf_method_lines <- function(long, ylab, scales, lab = PF_MODEL_LABEL) {
  long$model <- .pf_model_factor(long$model, lab)
  long$method <- factor(long$method, levels = names(PF_METHOD_COL))
  ggplot2::ggplot(long, ggplot2::aes(n, value, colour = method,
                                     shape = method)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 3) +
    ggplot2::facet_grid(.pf_grid_formula("measure", !is.null(long$toxlab)),
                        scales = scales) +
    ggplot2::scale_colour_manual("Method", values = PF_METHOD_COL) +
    ggplot2::scale_shape_manual("Method", values = c(MLE = 16, FMLE = 17)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(long$n))) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Sample size", y = ylab) +
    .pf_theme()
}

.pf_long <- function(s, cols, labels) {
  toxlab <- if (!is.null(s[["tox"]])) .pf_tox_panel(s[["tox"]])
  do.call(rbind, Map(function(col, lab) {
    r <- data.frame(model = s$model, method = s$method, n = s$n,
                    measure = factor(lab, levels = labels), value = s[[col]])
    r$toxlab <- toxlab
    r
  }, cols, labels))
}

fig4 <- function(d, s5 = sec5_summary(d))
  .pf_method_lines(.pf_long(s5, c("rmse1", "rmse2"), c("RMSE1", "RMSE2")),
                   "RMSE(\u03b8)", "free_y", pf_model_labels(d))

fig5 <- function(d, s5 = sec5_summary(d))
  .pf_method_lines(.pf_long(s5, paste0(names(PF_DOSE), "_rmse"), unname(PF_DOSE)),
                   "RMSE (log-dose)", "free_y", pf_model_labels(d))

.pf_id_axis <- function(delta, theta0) {
  g <- .pf_grid(delta, theta0)
  setNames(sprintf("%d (%s)", seq_along(g$signs), g$signs), seq_along(g$signs))
}

fig6 <- function(d) {
  e <- sec61_efficiency(d)
  e <- e[(e$design == "LORD" & e$design_id == 1) | e$design == "Uniform", ]
  e$curve <- factor(ifelse(e$design == "Uniform", "Uniform", "Nominal"),
                    levels = c("Nominal", "Uniform"))
  e$unsafe <- factor(e$w_above_mtd > 1e-9, levels = c(FALSE, TRUE),
                     labels = c("all doses \u2264 true MTD",
                                "doses above true MTD"))
  e$model <- .pf_model_factor(e$model, pf_model_labels(d))
  e$dlab <- factor(paste0("\u03b4 = ", e$delta))
  toxlab <- if (!is.null(e[["tox"]])) .pf_tox_panel(e[["tox"]])
  e$toxlab <- toxlab
  e$id <- factor(e$true_id)
  col <- c(Nominal = "steelblue", Uniform = "darkorange")
  ggplot2::ggplot(e, ggplot2::aes(id, efficiency, colour = curve,
                                  group = curve)) +
    ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(ggplot2::aes(shape = unsafe), size = 2.6) +
    ggplot2::facet_grid(.pf_grid_formula("dlab", !is.null(toxlab))) +
    ggplot2::scale_colour_manual(NULL, values = col,
      labels = c("Nominal D-LORD", "Uniform (5 doses)")) +
    ggplot2::scale_shape_manual(NULL, values = c(16, 4), drop = FALSE) +
    ggplot2::scale_x_discrete(labels = .pf_id_axis(0.2, d$theta0)) +
    ggplot2::labs(x = paste("True parameter set (signs of the perturbations of",
                            "\u03b81, \u03b82, \u03b83, \u03b84)"),
                  y = "D-efficiency relative to the D-LORD at the true \u03b8") +
    .pf_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5,
                                                       hjust = 1, size = 9))
}

fig7 <- function(d, s61 = sec61_simulation(d)) {
  toxlab <- if (!is.null(s61[["tox"]])) .pf_tox_panel(s61[["tox"]])
  long <- do.call(rbind, lapply(names(PF_DOSE), function(z) {
    r <- data.frame(
      model = .pf_model_factor(s61$model, pf_model_labels(d)),
      id = factor(s61$true_id),
      config = factor(s61$config, levels = names(PF_DESIGN_LABEL)),
      dose = factor(PF_DOSE[[z]], levels = PF_DOSE),
      value = s61[[paste0(z, "_rmse")]])
    r$toxlab <- toxlab
    r
  }))
  # a set with no oracle design keeps an empty row, so that the line breaks
  # there instead of bridging the gap
  keys <- c("model", "id", "config", "dose", if (!is.null(toxlab)) "toxlab")
  full <- expand.grid(lapply(long[keys], unique))
  long <- merge(full, long, all.x = TRUE)
  long <- long[do.call(order, unname(long[c("model", "dose", "config", "id")])), ]
  col <- c(Oracle = "black", Nominal = "steelblue", Uniform = "darkorange")
  ggplot2::ggplot(long, ggplot2::aes(id, value, colour = config,
                                     shape = config, group = config)) +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::facet_grid(.pf_grid_formula("dose", !is.null(toxlab)),
                        scales = "free_y") +
    ggplot2::scale_colour_manual(NULL, values = col, labels = PF_DESIGN_LABEL) +
    ggplot2::scale_shape_manual(NULL, values = c(Oracle = 16, Nominal = 17,
                                                 Uniform = 15),
                                labels = PF_DESIGN_LABEL) +
    ggplot2::scale_x_discrete(labels = .pf_id_axis(0.2, d$theta0)) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = paste("True parameter set (signs of the perturbations of",
                            "\u03b81, \u03b82, \u03b83, \u03b84)"),
                  y = "RMSE (log-dose)") +
    .pf_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5,
                                                       hjust = 1, size = 9))
}

fig8 <- function(d, s62 = sec62_simulation(d)) {
  s <- s62[s62$config %in% c("DesignMisspec", "FullMisspec"), ]
  s$scheme <- factor(s$config, levels = c("DesignMisspec", "FullMisspec"),
                     labels = c("Misspecified design only",
                                "Misspecified design and analysis"))
  s$n_lab <- factor(paste("n =", s$n), levels = paste("n =", sort(unique(s$n))))
  dodge <- ggplot2::position_dodge(width = 0.8)
  # several working pairs: efficacy link across, toxicity link down
  if (!is.null(s$working)) {
    s$model  <- .pf_model_factor(s$working, pf_model_labels(d))
    s$toxlab <- factor(PF_TOX_STRIP[s[["tox"]]], levels = PF_TOX_STRIP)
  }
  p <- ggplot2::ggplot(s, ggplot2::aes(n_lab, OBD_RE, fill = scheme)) +
    ggplot2::geom_col(position = dodge, width = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = .f(OBD_RE)), position = dodge,
                       vjust = -0.4, size = 4.2) +
    ggplot2::geom_hline(yintercept = 1, linetype = 2) +
    ggplot2::scale_fill_manual(NULL, values = c("steelblue", "darkorange")) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25),
                                expand = ggplot2::expansion(c(0, 0.12))) +
    ggplot2::labs(x = "Sample size", y = paste0(
      "Relative efficiency for the OBD\n(RMSE oracle / RMSE)\u00b2")) +
    .pf_theme()
  if (is.null(s$working)) p else p + ggplot2::facet_grid(toxlab ~ model)
}

# -----------------------------------------------------------------------------
# Everything
# -----------------------------------------------------------------------------
.pf_save <- function(plot, out, name, w, h) {
  ggplot2::ggsave(file.path(out, paste0(name, ".png")), plot, width = w,
                  height = h, dpi = 300)
  # cairo_pdf writes the Greek letters; the default pdf device does not
  ggplot2::ggsave(file.path(out, paste0(name, ".pdf")), plot, width = w,
                  height = h, device = grDevices::cairo_pdf)
}

make_paper <- function(dir, out = file.path(dir, "output")) {
  d <- load_paper(dir)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  s5  <- sec5_summary(d)
  s61 <- sec61_simulation(d)
  s62 <- sec62_simulation(d)
  .pf_save(fig3(d, s5), out, "fig03-probs-mle-fmle", 16, 7)
  .pf_save(fig4(d, s5), out, "fig04-rmse-theta", 16, 9)
  .pf_save(fig5(d, s5), out, "fig05-rmse-doses", 16, 11)
  .pf_save(fig6(d), out, "fig06-robust-param-efficiency", 16, 11)
  .pf_save(fig7(d, s61), out, "fig07-robust-param-rmse-doses", 16, 11)
  .pf_save(fig8(d, s62), out, "fig08-robust-form-obd", 10, 7)

  csv <- function(x, name)
    utils::write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  tex <- function(x, name) writeLines(x, file.path(out, paste0(name, ".tex")))
  t2 <- table2(d); t3 <- table3(d); t4 <- table4(d)
  csv(t2, "table2");          tex(tex_table2(t2), "table2")
  csv(t3$models, "table3a");  tex(tex_table3a(t3$models), "table3a")
  csv(t3$designs, "table3b"); tex(tex_table3b(t3$designs), "table3b")
  csv(t4, "table4");          tex(tex_table4(t4), "table4")
  csv(s5, "sec5_summary")
  csv(s61, "sec61_simulation")
  csv(sec61_efficiency(d), "sec61_efficiency")
  csv(s62, "sec62_simulation")
  writeLines(c(paste("made from", normalizePath(dir), "at",
                     format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
               vapply(d$info, function(i) paste(sprintf(
                 "%s: N_sim=%s seed=%s code=%s %s host=%s finished=%s",
                 i$unit, i$N_sim, i$seed, i$code_id, i$r_version, i$host,
                 i$finished), collapse = ""), character(1))),
             file.path(out, "provenance.txt"))
  message("written to ", out)
  invisible(out)
}

if (sys.nframe() == 0) {
  suppressPackageStartupMessages(library(ggplot2))
  args <- commandArgs(TRUE)
  opt <- function(name, default) {
    i <- match(paste0("--", name), args)
    if (is.na(i)) default else args[i + 1]
  }
  dir <- opt("in", "results/paper")
  make_paper(dir, opt("out", file.path(dir, "output")))
}
