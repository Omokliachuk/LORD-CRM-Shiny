# fmle_fast.R -- the FMLE of dose_sim_v2.R with its search in C (native/fmle_fast.c)
# =============================================================================
# estimate_fmle_fast() gives what estimate_fmle() gives, for the four links of
# the paper with logistic toxicity; anything else, and a machine that cannot
# build the C file, goes to estimate_fmle().
# =============================================================================
.FAST <- new.env()

# Builds native/fmle_fast.<so|dll> if it is not there (R CMD SHLIB), loads it.
# Returns TRUE if the C search is available.
fast_load <- function(dir = "native", quiet = TRUE) {
  if (!is.null(.FAST$info)) return(TRUE)
  src <- file.path(dir, "fmle_fast.c")
  if (!file.exists(src)) return(FALSE)
  lib <- file.path(dir, paste0("fmle_fast", .Platform$dynlib.ext))
  if (!file.exists(lib) || file.mtime(lib) < file.mtime(src)) {
    old <- setwd(dir); on.exit(setwd(old), add = TRUE)
    status <- suppressWarnings(system2(file.path(R.home("bin"), "R"),
      c("CMD", "SHLIB", "fmle_fast.c"), stdout = FALSE, stderr = FALSE))
    setwd(old)
    if (!identical(status, 0L) || !file.exists(lib)) return(FALSE)
  }
  ok <- tryCatch({ .FAST$dll <- dyn.load(normalizePath(lib));
                   .FAST$info <- getNativeSymbolInfo("fmle_fit", .FAST$dll); TRUE },
                 error = function(e) FALSE)
  ok
}

.FAST_LINKS <- c("logit", "probit", "cauchit", "cloglog")

estimate_fmle_fast <- function(sim_data, x_k, n_k, theta_init, model = "M1") {
  m    <- resolve_model(model)
  link <- match(if (is.na(m$glm_link)) NA_character_ else m$glm_link, .FAST_LINKS)
  if (is.na(link) || !is.null(m$tox) || is.null(m$logG) ||
      is.null(.FAST$info) || isTRUE(is.finite(m$z_lower)))
    return(estimate_fmle(sim_data, x_k, n_k, theta_init, model))
  starts <- do.call(cbind, .search_starts(sim_data, x_k, n_k, theta_init, m))
  r <- .Call(.FAST$info$address, as.integer(link), as.numeric(sim_data$x),
             as.numeric(sim_data$n1), as.numeric(sim_data$n2),
             as.numeric(sim_data$n3), as.numeric(x_k), as.numeric(n_k),
             as.numeric(theta_init), starts, 2000L, 1e-8)
  list(theta_est = r[1:4],
       valid = all(is.finite(r[1:4])) && r[6] == 0 && r[5] < 1e10)
}
