#!/usr/bin/env Rscript

###############################################################################
# run_hmd_realdata_trials_STABLE_v4_tol.R
#
# Complete real-data screening script for the Skellam fused-lasso paper.
#
# Input data expected:
#   hmd_d with columns:
#     country, year, age, female, male, total
#
# The script estimates Skellam fused-lasso models for death-count differentials:
#   Y_{country,year,age} = round(male_deaths) - round(female_deaths)
#
# Important:
# - HMD death counts may be decimal because of redistribution/smoothing.
#   The script aggregates first, then rounds male/female counts to integers.
# - Without HMD exposures/population, this is a death-count differential model.
#   For true mortality-rate analysis, merge exposures and use component-specific
#   offsets log(exposure_male), log(exposure_female).
#
# Two ways to use it:
#
# A) From an interactive R session where hmd_d already exists:
#      source("run_hmd_realdata_trials_COMPLETE.R")
#      out <- run_hmd_realdata_trials(
#        hmd_d,
#        project_dir = "PATH/TO/UNZIPPED/SKELLAM_PROJECT",
#        out_dir = "hmd_realdata_results",
#        countries = c("ITA", "SWE", "FRA", "AUS", "USA"),
#        periods = list(pre_covid = 1990:2019, recent = 2000:2019),
#        age_widths = c(5, 10),
#        grid_level = "quick"
#      )
#
# B) From terminal/RStudio Terminal:
#      saveRDS(hmd_d, "hmd_d.rds")
#      Rscript run_hmd_realdata_trials_COMPLETE.R \
#        --data=hmd_d.rds \
#        --project=PATH/TO/UNZIPPED/SKELLAM_PROJECT \
#        --out=hmd_realdata_results \
#        --countries=ITA,SWE,FRA,AUS,USA \
#        --periods=pre_covid:1990-2019,recent:2000-2019,full:1990-2023 \
#        --age_widths=5,10 \
#        --grid=quick
#
# Main outputs in out_dir:
#   00_data_quality.csv
#   01_screening_summary.csv
#   02_model_comparison_best_case.csv
#   best_age_profile.csv
#   best_fitted_values.csv
#   best_grid_report_full.csv
#   best_fit_full.rds
#   best_age_profile.pdf
#   best_observed_vs_predicted.pdf
#   best_residuals_by_age.pdf
###############################################################################

options(stringsAsFactors = FALSE)

# ----------------------------- small utilities ----------------------------- #

`%||%` <- function(x, y) if (is.null(x)) y else x

msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
}

stopf <- function(...) stop(sprintf(...), call. = FALSE)

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

need_pkg <- function(pkg) {
  if (!has_pkg(pkg)) {
    stopf("Package '%s' is required. Install it with: install.packages('%s')", pkg, pkg)
  }
}

parse_args_simple_local <- function(args) {
  out <- list()
  for (a in args) {
    if (grepl("^--", a)) {
      kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
      key <- kv[1]
      val <- if (length(kv) > 1) paste(kv[-1], collapse = "=") else TRUE
      out[[key]] <- val
    }
  }
  out
}

split_csv <- function(x, default = NULL) {
  if (is.null(x) || !nzchar(x)) return(default)
  trimws(unlist(strsplit(x, ",", fixed = TRUE)))
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

safe_write_csv <- function(x, file) {
  ensure_dir(dirname(file))
  utils::write.csv(as.data.frame(x), file, row.names = FALSE)
  invisible(file)
}


# ------------------------ stable Skellam patch for real data ---------------- #
# The original project works well in the Monte Carlo ranges, but HMD death
# differentials can involve large Bessel orders. R's besselI may underflow for
# large order/argument combinations; then the log-likelihood can become positive,
# which is impossible for a discrete pmf. These replacements use asymptotic
# ratio approximations in the E-step and a saddlepoint log-pmf approximation
# for large-count likelihood evaluation.

skellam_logpmf_saddlepoint <- function(y, lambda, mu, eps = 1e-12) {
  y <- as.numeric(y)
  lambda <- pmax(as.numeric(lambda), eps)
  mu <- pmax(as.numeric(mu), eps)
  disc <- sqrt(y * y + 4 * lambda * mu)
  z <- (y + disc) / (2 * lambda)
  z <- pmax(z, eps)
  t <- log(z)
  Kt <- lambda * (z - 1) + mu * (1 / z - 1)
  K2 <- lambda * z + mu / z
  Kt - t * y - 0.5 * log(2 * pi * pmax(K2, eps))
}

patch_stable_skellam_realdata <- function(threshold_order = 50, threshold_s = 50) {
  assign("bessel_ratio_I", function(x, nu, eps = 1e-12) {
    x <- pmax(as.numeric(x), 0)
    nu <- as.numeric(nu)
    out <- numeric(length(x))
    small <- x < 1e-8
    large <- (!small) & (nu > threshold_order | x > threshold_s)

    if (any(small)) {
      out[small] <- x[small] / (2 * (nu[small] + 1) + eps)
    }
    if (any(large)) {
      xx <- x[large]
      nn <- nu[large]
      out[large] <- pmin(1, xx / (nn + sqrt(nn * nn + xx * xx) + eps))
    }
    mid <- !(small | large)
    if (any(mid)) {
      xx <- x[mid]
      nn <- nu[mid]
      num <- besselI(xx, nn + 1, expon.scaled = TRUE)
      den <- besselI(xx, nn, expon.scaled = TRUE)
      tmp <- num / pmax(den, eps)
      bad <- !is.finite(tmp) | tmp < 0 | tmp > 1
      if (any(bad)) {
        tmp[bad] <- pmin(1, xx[bad] / (nn[bad] + sqrt(nn[bad]^2 + xx[bad]^2) + eps))
      }
      out[mid] <- tmp
    }
    out
  }, envir = .GlobalEnv)

  assign("bessel_ratio_I2", function(x, nu, eps = 1e-12) {
    r1 <- bessel_ratio_I(x, nu, eps = eps)
    r2 <- bessel_ratio_I(x, nu + 1, eps = eps)
    pmax(0, r1 * r2)
  }, envir = .GlobalEnv)

  assign("skellam_logpmf", function(y, lambda, mu, eps = 1e-12) {
    y_num <- as.numeric(y)
    lambda <- pmax(as.numeric(lambda), eps)
    mu <- pmax(as.numeric(mu), eps)
    nu <- abs(y_num)
    s <- 2 * sqrt(lambda * mu)

    use_sad <- (nu > threshold_order) | (s > threshold_s)
    out <- numeric(length(y_num))

    if (any(!use_sad)) {
      yy <- as.integer(round(y_num[!use_sad]))
      ll <- -(lambda[!use_sad] + mu[!use_sad]) +
        0.5 * yy * (log(lambda[!use_sad]) - log(mu[!use_sad]))
      Is <- besselI(s[!use_sad], abs(yy), expon.scaled = TRUE)
      logI <- log(pmax(Is, eps)) + s[!use_sad]
      ll <- ll + logI
      bad <- !is.finite(ll) | ll > 1e-8
      if (any(bad)) {
        ll[bad] <- skellam_logpmf_saddlepoint(
          y_num[!use_sad][bad], lambda[!use_sad][bad], mu[!use_sad][bad], eps = eps
        )
      }
      out[!use_sad] <- ll
    }

    if (any(use_sad)) {
      out[use_sad] <- skellam_logpmf_saddlepoint(y_num[use_sad], lambda[use_sad], mu[use_sad], eps = eps)
    }

    # A discrete probability cannot exceed one; this cap prevents numerical
    # artifacts from dominating BIC/AIC selection.
    pmin(out, 0)
  }, envir = .GlobalEnv)

  assign("skellam_loglik", function(y, lambda, mu) {
    sum(skellam_logpmf(y, lambda, mu))
  }, envir = .GlobalEnv)

  assign("skellam_pmf", function(y, lambda, mu) {
    exp(skellam_logpmf(y, lambda, mu))
  }, envir = .GlobalEnv)

  assign("skellam_zero_prob", function(lambda, mu, eps = 1e-12) {
    exp(skellam_logpmf(rep(0, length(lambda)), lambda, mu, eps = eps))
  }, envir = .GlobalEnv)

  msg("Applied stable Skellam patch for large-count real data.")
  invisible(TRUE)
}

# ------------------------- source the Skellam project ----------------------- #

source_skellam_project_complete <- function(project_dir = ".") {
  # Robust project locator.
  # Accepts:
  #   1) a folder containing R/*.R
  #   2) the uploaded .zip file
  #   3) a folder name without .zip when only foldername.zip exists
  #   4) a parent folder that contains the project folder somewhere inside it

  find_project_root <- function(base_dir) {
    base_dir <- normalizePath(base_dir, winslash = "/", mustWork = FALSE)
    if (dir.exists(file.path(base_dir, "R")) &&
        file.exists(file.path(base_dir, "R", "em_skellam_double_fused.R"))) {
      return(base_dir)
    }

    if (!dir.exists(base_dir)) return(NA_character_)

    candidates <- list.files(base_dir, recursive = TRUE, full.names = TRUE, pattern = "em_skellam_double_fused[.]R$")
    if (!length(candidates)) return(NA_character_)

    # Candidate is .../R/em_skellam_double_fused.R, so project root is dirname(dirname(candidate)).
    roots <- unique(dirname(dirname(candidates)))
    roots <- roots[dir.exists(file.path(roots, "R"))]
    if (!length(roots)) return(NA_character_)

    # Prefer the shallowest match.
    roots[order(nchar(roots))][1]
  }

  original_project_dir <- project_dir

  # Common mistake: user passes folder name but has only foldername.zip in the working directory.
  if (!file.exists(project_dir) && file.exists(paste0(project_dir, ".zip"))) {
    project_dir <- paste0(project_dir, ".zip")
  }

  # Also search current working directory for the zip basename.
  if (!file.exists(project_dir)) {
    zip_guess <- list.files(getwd(), recursive = TRUE, full.names = TRUE,
                            pattern = paste0("^", basename(original_project_dir), "[.]zip$"))
    if (length(zip_guess)) project_dir <- zip_guess[1]
  }

  if (file.exists(project_dir) && grepl("\\.zip$", project_dir, ignore.case = TRUE)) {
    td <- file.path(tempdir(), paste0("skellam_project_", as.integer(Sys.time())))
    ensure_dir(td)
    utils::unzip(project_dir, exdir = td)
    msg("Unzipped project zip to temporary directory: %s", td)
    root <- find_project_root(td)
    if (is.na(root)) {
      stopf("I unzipped '%s' but could not find R/em_skellam_double_fused.R inside it. Check the zip contents.", project_dir)
    }
    project_dir <- root
    msg("Detected Skellam project root: %s", project_dir)
  } else {
    root <- find_project_root(project_dir)
    if (is.na(root)) {
      cwd <- getwd()
      nearby_zips <- list.files(cwd, recursive = FALSE, full.names = FALSE, pattern = "[.]zip$")
      nearby_dirs <- list.dirs(cwd, recursive = FALSE, full.names = FALSE)
      msg("Current working directory is: %s", cwd)
      if (length(nearby_zips)) msg("Zip files found here: %s", paste(basename(nearby_zips), collapse = ", "))
      if (length(nearby_dirs)) msg("Folders found here: %s", paste(basename(nearby_dirs), collapse = ", "))
      stopf(
        paste0(
          "Cannot find the Skellam R/ folder from project_dir='%s'.\n",
          "Use one of these options:\n",
          "  project_dir = 'skellam_fused_topjournal_R_v20_complete_wald_bootstrap.zip'\n",
          "or pass the exact unzipped folder that contains R/em_skellam_double_fused.R."
        ),
        original_project_dir
      )
    }
    project_dir <- root
    msg("Detected Skellam project root: %s", project_dir)
  }

  rdir <- file.path(project_dir, "R")

  # Source in a stable order. Some files depend on utils/core/penalty.
  rfiles <- c(
    "utils.R",
    "skellam_core.R",
    "penalty_utils.R",
    "admm_fused_poisson.R",
    "em_skellam_double_fused.R",
    "model_diagnostics.R",
    "refit_ci.R"
  )

  for (ff in rfiles) {
    path <- file.path(rdir, ff)
    if (file.exists(path)) {
      sys.source(path, envir = .GlobalEnv)
    } else {
      msg("Warning: file not found and skipped: %s", path)
    }
  }

  required_funs <- c(
    "fit_skellam_double_fused_em",
    "skellam_loglik",
    "skellam_zero_prob",
    "count_fused_blocks",
    "detect_fused_groups"
  )
  missing_funs <- required_funs[!vapply(required_funs, exists, logical(1), mode = "function", envir = .GlobalEnv)]
  if (length(missing_funs)) {
    stopf("After sourcing the project, these required functions are missing: %s", paste(missing_funs, collapse = ", "))
  }

  patch_stable_skellam_realdata()
  invisible(project_dir)
}

# ----------------------------- load input data ----------------------------- #

load_hmd_input <- function(data_path = NULL, object_name = "hmd_d") {
  if (is.null(data_path) || !nzchar(data_path)) {
    if (exists(object_name, envir = .GlobalEnv)) {
      return(get(object_name, envir = .GlobalEnv))
    }
    stopf("No --data path supplied and object '%s' not found in the R session.", object_name)
  }

  if (!file.exists(data_path)) stopf("Data file not found: %s", data_path)

  ext <- tolower(tools::file_ext(data_path))
  if (ext == "rds") {
    return(readRDS(data_path))
  }
  if (ext %in% c("rdata", "rda")) {
    e <- new.env(parent = emptyenv())
    objs <- load(data_path, envir = e)
    if (object_name %in% objs) return(get(object_name, envir = e))
    df_objs <- objs[vapply(objs, function(nm) is.data.frame(get(nm, envir = e)), logical(1))]
    if (length(df_objs) >= 1L) return(get(df_objs[1], envir = e))
    stopf("No data.frame found in %s", data_path)
  }
  if (ext %in% c("csv", "txt")) {
    need_pkg("data.table")
    return(data.table::fread(data_path))
  }

  stopf("Unsupported data format: %s. Use .rds, .RData/.rda, or .csv", ext)
}

# ---------------------------- data preparation ----------------------------- #

check_hmd_data <- function(hmd_d) {
  need_pkg("data.table")
  d <- data.table::as.data.table(hmd_d)
  required <- c("country", "year", "age", "female", "male", "total")
  miss <- setdiff(required, names(d))
  if (length(miss)) stopf("Missing required columns: %s", paste(miss, collapse = ", "))

  d[, year := as.integer(year)]
  d[, age := as.integer(age)]

  by_country <- d[, .(
    n = .N,
    year_min = min(year, na.rm = TRUE),
    year_max = max(year, na.rm = TRUE),
    age_min = min(age, na.rm = TRUE),
    age_max = max(age, na.rm = TRUE),
    total_deaths = sum(total, na.rm = TRUE),
    male_deaths = sum(male, na.rm = TRUE),
    female_deaths = sum(female, na.rm = TRUE),
    frac_decimal_male = mean(abs(male - round(male)) > 1e-8, na.rm = TRUE),
    frac_decimal_female = mean(abs(female - round(female)) > 1e-8, na.rm = TRUE),
    missing_male = sum(!is.finite(male)),
    missing_female = sum(!is.finite(female)),
    negative_male = sum(male < 0, na.rm = TRUE),
    negative_female = sum(female < 0, na.rm = TRUE)
  ), by = country]
  data.table::setorder(by_country, country)

  overall <- data.frame(
    n = nrow(d),
    countries = length(unique(d$country)),
    year_min = min(d$year, na.rm = TRUE),
    year_max = max(d$year, na.rm = TRUE),
    age_min = min(d$age, na.rm = TRUE),
    age_max = max(d$age, na.rm = TRUE),
    frac_decimal_male = mean(abs(d$male - round(d$male)) > 1e-8, na.rm = TRUE),
    frac_decimal_female = mean(abs(d$female - round(d$female)) > 1e-8, na.rm = TRUE)
  )

  list(overall = overall, by_country = by_country)
}

make_age_band <- function(age, age_width = 5L, open_age = 100L) {
  age_order <- ifelse(age >= open_age, open_age, floor(age / age_width) * age_width)
  age_band <- ifelse(
    age >= open_age,
    paste0(open_age, "+"),
    sprintf("%03d-%03d", age_order, pmin(age_order + age_width - 1L, open_age - 1L))
  )
  list(age_order = as.integer(age_order), age_band = age_band)
}

prepare_hmd_case_data <- function(hmd_d,
                                  country,
                                  years,
                                  age_width = 5L,
                                  open_age = 100L,
                                  age_min = 0L,
                                  age_max = 110L,
                                  aggregate_years = FALSE) {
  need_pkg("data.table")
  d <- data.table::as.data.table(data.table::copy(hmd_d))
  d[, year := as.integer(year)]
  d[, age := as.integer(age)]
  country_value <- as.character(country)[1L]
  d <- d[d[["country"]] == country_value & d[["year"]] %in% years & d[["age"]] >= age_min & d[["age"]] <= age_max]
  d <- d[is.finite(male) & is.finite(female)]
  if (!nrow(d)) stopf("No rows for country=%s and selected years.", country)

  ab <- make_age_band(d$age, age_width = age_width, open_age = open_age)
  d[, age_order := ab$age_order]
  d[, age_band := ab$age_band]

  d <- d[, .(
    male = sum(male, na.rm = TRUE),
    female = sum(female, na.rm = TRUE),
    total = sum(total, na.rm = TRUE)
  ), by = .(country, year, age_order, age_band)]

  if (isTRUE(aggregate_years)) {
    d <- d[, .(
      male = sum(male, na.rm = TRUE),
      female = sum(female, na.rm = TRUE),
      total = sum(total, na.rm = TRUE)
    ), by = .(country, age_order, age_band)]
    d[, year := min(years)]
  }

  data.table::setorder(d, country, year, age_order)

  # Aggregate first, then round to integer counts for the Skellam support.
  d[, male_int := as.integer(round(male))]
  d[, female_int := as.integer(round(female))]
  d[, y := male_int - female_int]
  d[, rounding_error_male := male - male_int]
  d[, rounding_error_female := female - female_int]

  age_levels <- d[, unique(age_band[order(age_order)])]
  d[, age_band := factor(age_band, levels = age_levels)]
  d[]
}

make_ordered_D_for_age_terms <- function(p, age_idx) {
  age_idx <- as.integer(age_idx)
  if (length(age_idx) < 2L) return(matrix(0, nrow = 0L, ncol = p))
  D <- matrix(0, nrow = length(age_idx) - 1L, ncol = p)
  for (k in 2:length(age_idx)) {
    D[k - 1L, age_idx[k]] <- 1
    D[k - 1L, age_idx[k - 1L]] <- -1
  }
  D
}

make_hmd_design <- function(d, add_year = TRUE, add_country = FALSE) {
  d <- as.data.frame(d)
  d$age_band <- factor(d$age_band, levels = unique(d$age_band[order(d$age_order)]))

  # Age dummies: all age bands, no intercept. These are the ordered coefficients.
  X_age <- stats::model.matrix(~ 0 + age_band, data = d)
  colnames(X_age) <- sub("^age_band", "age_", colnames(X_age))

  X_list <- list(X_age)

  if (isTRUE(add_year) && length(unique(d$year)) > 1L) {
    year_fac <- factor(d$year, levels = sort(unique(d$year)))
    X_year_full <- stats::model.matrix(~ year_fac)
    if (ncol(X_year_full) > 1L) {
      X_year <- X_year_full[, -1L, drop = FALSE]
      colnames(X_year) <- sub("^year_fac", "year_", colnames(X_year))
      X_list[[length(X_list) + 1L]] <- X_year
    }
  }

  if (isTRUE(add_country) && length(unique(d$country)) > 1L) {
    country_fac <- factor(d$country, levels = sort(unique(d$country)))
    X_country_full <- stats::model.matrix(~ country_fac)
    if (ncol(X_country_full) > 1L) {
      X_country <- X_country_full[, -1L, drop = FALSE]
      colnames(X_country) <- sub("^country_fac", "country_", colnames(X_country))
      X_list[[length(X_list) + 1L]] <- X_country
    }
  }

  W <- do.call(cbind, X_list)
  storage.mode(W) <- "double"

  age_idx <- seq_len(ncol(X_age))
  nonage_idx <- setdiff(seq_len(ncol(W)), age_idx)
  D <- make_ordered_D_for_age_terms(ncol(W), age_idx)

  # Penalize only ordered age profile; year/country controls are unpenalized.
  l1_weights <- rep(0, ncol(W))
  l1_weights[age_idx] <- 1

  list(
    W = W,
    age_idx = age_idx,
    nonage_idx = nonage_idx,
    D = D,
    l1_weights = l1_weights,
    age_names = colnames(W)[age_idx],
    nonage_names = colnames(W)[nonage_idx]
  )
}

# ------------------------------ tuning grids ------------------------------- #

make_grid_hmd <- function(level = c("quick", "medium", "large", "realdata"), fusion_only = FALSE) {
  level <- match.arg(level)

  if (level == "quick") {
    tau1 <- c(0, 0.001, 0.003, 0.01)
    tau2 <- c(0, 0.01, 0.03, 0.10, 0.30)
  } else if (level == "medium") {
    tau1 <- c(0, 0.0005, 0.001, 0.003, 0.01, 0.03)
    tau2 <- c(0, 0.005, 0.01, 0.03, 0.10, 0.30, 1.00)
  } else if (level == "large") {
    tau1 <- c(0, 0.0003, 0.001, 0.003, 0.01, 0.03, 0.10)
    tau2 <- c(0, 0.003, 0.01, 0.03, 0.10, 0.30, 1.00, 3.00)
  } else {
    # Real HMD counts can be much larger than the simulation counts.
    # Use a much wider penalty grid so the fused-lasso can actually fuse.
    tau1 <- c(0, 0.01, 0.03, 0.10, 0.30, 1, 3, 10, 30)
    tau2 <- c(0, 0.10, 0.30, 1, 3, 10, 30, 100, 300, 1000)
  }

  if (isTRUE(fusion_only)) tau1 <- 0
  expand.grid(tau1 = tau1, tau2 = tau2, KEEP.OUT.ATTRS = FALSE)
}

count_age_blocks <- function(beta, age_idx, tol = 1e-5) {
  count_fused_blocks(beta[age_idx], tol = tol)
}

compute_df_eff <- function(fit, age_idx, nonage_idx, unpenalized = FALSE) {
  if (isTRUE(unpenalized)) {
    return(2L * length(c(age_idx, nonage_idx)))
  }
  count_age_blocks(fit$beta1, age_idx) +
    count_age_blocks(fit$beta2, age_idx) +
    2L * length(nonage_idx)
}

score_fit <- function(fit, n, df_eff, criterion = c("bic", "aic", "bic_hybrid"), criterion_weight = 0.15) {
  criterion <- match.arg(criterion)
  bic_eff <- -2 * fit$loglik + log(n) * df_eff
  aic_eff <- -2 * fit$loglik + 2 * df_eff
  score <- switch(
    criterion,
    bic = bic_eff,
    aic = aic_eff,
    bic_hybrid = bic_eff + criterion_weight * df_eff
  )
  list(score = score, bic_eff = bic_eff, aic_eff = aic_eff)
}

fit_hmd_grid <- function(y, W, D, l1_weights, age_idx, nonage_idx,
                         grid,
                         criterion = c("bic", "aic", "bic_hybrid"),
                         criterion_weight = 0.15,
                         o1 = NULL,
                         o2 = NULL,
                         em_maxit = 150L,
                         em_tol = 1e-5,
                         admm_maxit = 220L,
                         verbose = FALSE) {
  criterion <- match.arg(criterion)
  n <- length(y)
  p <- ncol(W)
  if (is.null(o1)) o1 <- rep(0, n)
  if (is.null(o2)) o2 <- rep(0, n)

  grid <- grid[order(grid$tau1 + grid$tau2, grid$tau1, grid$tau2), , drop = FALSE]
  report <- vector("list", nrow(grid))

  beta1_ws <- rep(0, p)
  beta2_ws <- rep(0, p)
  admm_state1 <- NULL
  admm_state2 <- NULL

  best_score <- Inf
  best_fit <- NULL
  best_row <- NULL
  best_df <- Inf
  best_i <- NA_integer_

  t0 <- proc.time()[3]

  for (i in seq_len(nrow(grid))) {
    gr <- grid[i, ]

    fit <- fit_skellam_double_fused_em(
      y = y,
      W = W,
      o1 = o1,
      o2 = o2,
      tau1 = gr$tau1,
      tau2 = gr$tau2,
      D = D,
      l1_weights = l1_weights,
      beta1_init = beta1_ws,
      beta2_init = beta2_ws,
      admm_state1_init = admm_state1,
      admm_state2_init = admm_state2,
      em_maxit = em_maxit,
      em_tol = em_tol,
      admm_control = list(
        max_admm = admm_maxit,
        tol_abs = 1e-4,
        tol_rel = 1e-4,
        newton_steps = 3L,
        adaptive_rho = TRUE
      ),
      verbose = FALSE
    )

    beta1_ws <- fit$beta1
    beta2_ws <- fit$beta2
    admm_state1 <- fit$admm_state1
    admm_state2 <- fit$admm_state2

    df_eff <- compute_df_eff(fit, age_idx, nonage_idx, unpenalized = (gr$tau1 == 0 && gr$tau2 == 0))
    sc <- score_fit(fit, n, df_eff, criterion = criterion, criterion_weight = criterion_weight)
    groups1 <- count_age_blocks(fit$beta1, age_idx)
    groups2 <- count_age_blocks(fit$beta2, age_idx)

    report[[i]] <- data.frame(
      grid_index = i,
      tau1 = gr$tau1,
      tau2 = gr$tau2,
      score = sc$score,
      bic_eff = sc$bic_eff,
      aic_eff = sc$aic_eff,
      loglik = fit$loglik,
      objective = fit$objective,
      df_eff = df_eff,
      groups_male_component = groups1,
      groups_female_component = groups2,
      em_iter = fit$em_iter,
      em_converged = fit$em_converged,
      mono_viol = fit$em_monotonicity_violations,
      elapsed_sec = fit$elapsed_sec
    )

    if (isTRUE(verbose)) {
      msg("  grid %d/%d tau=(%.4g, %.4g), score=%.2f, df=%d, groups=(%d,%d)",
          i, nrow(grid), gr$tau1, gr$tau2, sc$score, df_eff, groups1, groups2)
    }

    if (is.finite(sc$score) && (
      sc$score < best_score - 1e-8 ||
        (abs(sc$score - best_score) <= 1e-8 && df_eff < best_df)
    )) {
      best_score <- sc$score
      best_fit <- fit
      best_row <- gr
      best_df <- df_eff
      best_i <- i
    }
  }

  list(
    best_fit = best_fit,
    best_score = best_score,
    best_grid_row = best_row,
    best_grid_index = best_i,
    best_df_eff = best_df,
    grid_report = do.call(rbind, report),
    total_elapsed_sec = proc.time()[3] - t0
  )
}

# --------------------------- diagnostics / outputs -------------------------- #

make_fit_outputs <- function(case_data, design, fit, model_name = "shared_full") {
  d <- data.table::copy(case_data)
  d[, lambda_hat := fit$lambda_hat]
  d[, mu_hat := fit$mu_hat]
  d[, mean_hat := lambda_hat - mu_hat]
  d[, var_hat := lambda_hat + mu_hat]
  d[, zero_prob_hat := skellam_zero_prob(lambda_hat, mu_hat)]
  d[, residual := y - mean_hat]
  d[, pearson := residual / sqrt(pmax(var_hat, 1e-8))]
  d[, model := model_name]

  age_map <- unique(d[order(age_order), .(age_order, age_band)])
  beta1_age <- fit$beta1[design$age_idx]
  beta2_age <- fit$beta2[design$age_idx]
  grp1 <- detect_fused_groups(beta1_age)$labels
  grp2 <- detect_fused_groups(beta2_age)$labels

  age_profile <- data.table::data.table(
    age_order = age_map$age_order,
    age_band = as.character(age_map$age_band),
    beta_male_component = beta1_age,
    beta_female_component = beta2_age,
    beta_difference_male_minus_female = beta1_age - beta2_age,
    group_male_component = grp1,
    group_female_component = grp2,
    model = model_name
  )

  list(fitted = d, age_profile = age_profile)
}

case_summary <- function(case_id, country, period_name, years, age_width, open_age,
                         aggregate_years, add_year, fit_grid, design, y, model_name = "shared_full") {
  fit <- fit_grid$best_fit
  df_eff <- fit_grid$best_df_eff
  sc_bic <- -2 * fit$loglik + log(length(y)) * df_eff
  sc_aic <- -2 * fit$loglik + 2 * df_eff
  data.frame(
    case_id = case_id,
    model = model_name,
    country = country,
    period = period_name,
    year_min = min(years),
    year_max = max(years),
    age_width = age_width,
    open_age = open_age,
    aggregate_years = aggregate_years,
    add_year = add_year,
    n = length(y),
    p = ncol(design$W),
    n_age_terms = length(design$age_idx),
    n_unpenalized_terms = length(design$nonage_idx),
    tau1 = fit$tau1,
    tau2 = fit$tau2,
    loglik = fit$loglik,
    df_eff = df_eff,
    bic_eff = sc_bic,
    aic_eff = sc_aic,
    groups_male_component = count_age_blocks(fit$beta1, design$age_idx),
    groups_female_component = count_age_blocks(fit$beta2, design$age_idx),
    em_iter = fit$em_iter,
    em_converged = fit$em_converged,
    mono_viol = fit$em_monotonicity_violations,
    grid_elapsed_sec = fit_grid$total_elapsed_sec,
    stringsAsFactors = FALSE
  )
}

add_residual_summaries <- function(summary_row, fitted) {
  summary_row$pearson_sd <- stats::sd(fitted$pearson, na.rm = TRUE)
  summary_row$mean_abs_pearson <- mean(abs(fitted$pearson), na.rm = TRUE)
  summary_row$rmse_y <- sqrt(mean((fitted$y - fitted$mean_hat)^2, na.rm = TRUE))
  summary_row$mae_y <- mean(abs(fitted$y - fitted$mean_hat), na.rm = TRUE)
  summary_row$obs_zero_rate <- mean(fitted$y == 0, na.rm = TRUE)
  summary_row$pred_zero_rate <- mean(fitted$zero_prob_hat, na.rm = TRUE)
  summary_row$rounding_abs_error_male <- sum(abs(fitted$rounding_error_male), na.rm = TRUE)
  summary_row$rounding_abs_error_female <- sum(abs(fitted$rounding_error_female), na.rm = TRUE)
  summary_row
}

plot_age_profile <- function(age_profile, file) {
  grDevices::pdf(file, width = 8.5, height = 5)
  on.exit(grDevices::dev.off(), add = TRUE)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)

  ylim <- range(c(age_profile$beta_male_component, age_profile$beta_female_component), finite = TRUE)
  graphics::plot(
    age_profile$age_order,
    age_profile$beta_male_component,
    type = "b", pch = 19, lty = 1,
    ylim = ylim,
    xlab = "Age-band lower bound",
    ylab = "Estimated age coefficient",
    main = "Estimated ordered age profiles"
  )
  graphics::lines(age_profile$age_order, age_profile$beta_female_component, type = "b", pch = 17, lty = 2)
  graphics::abline(h = 0, lty = 3)
  graphics::legend(
    "topright",
    legend = c("Male latent death component", "Female latent death component"),
    pch = c(19, 17), lty = c(1, 2), bty = "n"
  )
}

plot_observed_vs_predicted <- function(fitted, file) {
  grDevices::pdf(file, width = 7, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::plot(
    fitted$mean_hat,
    fitted$y,
    pch = 19, cex = 0.65,
    xlab = "Predicted mean: E[male deaths - female deaths]",
    ylab = "Observed male deaths - female deaths",
    main = "Observed vs predicted count differential"
  )
  graphics::abline(0, 1, lty = 2)
}

plot_residuals_by_age <- function(fitted, file) {
  grDevices::pdf(file, width = 8.5, height = 5)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::boxplot(
    pearson ~ age_band,
    data = as.data.frame(fitted),
    las = 2,
    cex.axis = 0.7,
    xlab = "Age band",
    ylab = "Pearson residual",
    main = "Pearson residuals by age band"
  )
  graphics::abline(h = c(-2, 0, 2), lty = c(3, 2, 3))
}

plot_screening_bic <- function(screening, file) {
  if (!nrow(screening) || !"bic_eff" %in% names(screening)) return(invisible(NULL))
  dd <- screening[is.finite(screening$bic_eff), , drop = FALSE]
  if (!nrow(dd)) return(invisible(NULL))
  dd <- dd[order(dd$bic_eff), ]
  dd <- head(dd, 25)
  grDevices::pdf(file, width = 10, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(9, 5, 3, 1))
  graphics::barplot(
    dd$bic_eff,
    names.arg = dd$case_id,
    las = 2,
    cex.names = 0.65,
    ylab = "BICeff",
    main = "Top screening cases by BICeff"
  )
}

# ------------------------------ case fitting -------------------------------- #

fit_single_hmd_case <- function(hmd_d,
                                country,
                                period_name,
                                years,
                                age_width = 5L,
                                open_age = 100L,
                                aggregate_years = FALSE,
                                add_year = TRUE,
                                grid_level = "quick",
                                criterion = "bic",
                                criterion_weight = 0.15,
                                em_maxit = 150L,
                                em_tol = 2e-5,
                                admm_maxit = 220L,
                                verbose = FALSE) {
  case_id <- paste(country, period_name, paste0("age", age_width), sep = "_")

  d <- prepare_hmd_case_data(
    hmd_d = hmd_d,
    country = country,
    years = years,
    age_width = age_width,
    open_age = open_age,
    aggregate_years = aggregate_years
  )

  # Basic guard: a case with too few observations is not useful.
  if (nrow(d) < 10L) stopf("Too few rows in case %s", case_id)

  des <- make_hmd_design(d, add_year = add_year, add_country = FALSE)
  y <- d$y

  grid <- make_grid_hmd(grid_level, fusion_only = FALSE)
  fit_grid <- fit_hmd_grid(
    y = y,
    W = des$W,
    D = des$D,
    l1_weights = des$l1_weights,
    age_idx = des$age_idx,
    nonage_idx = des$nonage_idx,
    grid = grid,
    criterion = criterion,
    criterion_weight = criterion_weight,
    em_maxit = em_maxit,
    em_tol = em_tol,
    admm_maxit = admm_maxit,
    verbose = verbose
  )

  outs <- make_fit_outputs(d, des, fit_grid$best_fit, model_name = "shared_full")
  summ <- case_summary(case_id, country, period_name, years, age_width, open_age,
                       aggregate_years, add_year, fit_grid, des, y, model_name = "shared_full")
  summ <- add_residual_summaries(summ, outs$fitted)

  list(
    case_id = case_id,
    case_data = d,
    design = des,
    fit_grid = fit_grid,
    summary = summ,
    fitted = outs$fitted,
    age_profile = outs$age_profile
  )
}

compare_models_for_case <- function(case_obj,
                                    grid_level = "medium",
                                    criterion = "bic",
                                    criterion_weight = 0.15,
                                    em_maxit = 180L,
                                    em_tol = 2e-5,
                                    admm_maxit = 280L,
                                    verbose = TRUE) {
  d <- case_obj$case_data
  des <- case_obj$design
  y <- d$y
  n <- length(y)

  grids <- list(
    shared_full = make_grid_hmd(grid_level, fusion_only = FALSE),
    fusion_only = make_grid_hmd(grid_level, fusion_only = TRUE),
    unpenalized = data.frame(tau1 = 0, tau2 = 0)
  )

  results <- list()
  rows <- list()
  profiles <- list()
  fitteds <- list()

  for (nm in names(grids)) {
    msg("Best-case model comparison: fitting %s", nm)
    fg <- fit_hmd_grid(
      y = y,
      W = des$W,
      D = des$D,
      l1_weights = des$l1_weights,
      age_idx = des$age_idx,
      nonage_idx = des$nonage_idx,
      grid = grids[[nm]],
      criterion = criterion,
      criterion_weight = criterion_weight,
      em_maxit = em_maxit,
      em_tol = em_tol,
      admm_maxit = admm_maxit,
      verbose = verbose
    )

    # Override df for unpenalized so information criteria are fair.
    if (nm == "unpenalized") {
      fg$best_df_eff <- 2L * ncol(des$W)
    }

    outs <- make_fit_outputs(d, des, fg$best_fit, model_name = nm)
    s <- data.frame(
      case_id = case_obj$case_id,
      model = nm,
      n = n,
      p = ncol(des$W),
      tau1 = fg$best_fit$tau1,
      tau2 = fg$best_fit$tau2,
      loglik = fg$best_fit$loglik,
      df_eff = fg$best_df_eff,
      bic_eff = -2 * fg$best_fit$loglik + log(n) * fg$best_df_eff,
      aic_eff = -2 * fg$best_fit$loglik + 2 * fg$best_df_eff,
      groups_male_component = count_age_blocks(fg$best_fit$beta1, des$age_idx),
      groups_female_component = count_age_blocks(fg$best_fit$beta2, des$age_idx),
      em_iter = fg$best_fit$em_iter,
      em_converged = fg$best_fit$em_converged,
      mono_viol = fg$best_fit$em_monotonicity_violations,
      grid_elapsed_sec = fg$total_elapsed_sec,
      stringsAsFactors = FALSE
    )
    s <- add_residual_summaries(s, outs$fitted)

    results[[nm]] <- fg
    rows[[nm]] <- s
    profiles[[nm]] <- outs$age_profile
    fitteds[[nm]] <- outs$fitted
  }

  list(
    model_fits = results,
    comparison = do.call(rbind, rows),
    profiles = data.table::rbindlist(profiles, fill = TRUE),
    fitted = data.table::rbindlist(fitteds, fill = TRUE)
  )
}

# ------------------------------ main runner -------------------------------- #

make_default_periods <- function(hmd_d) {
  yrs <- sort(unique(as.integer(hmd_d$year)))
  out <- list()
  if (min(yrs) <= 1990 && max(yrs) >= 2019) out$pre_covid_1990_2019 <- 1990:2019
  if (min(yrs) <= 2000 && max(yrs) >= 2019) out$recent_2000_2019 <- 2000:2019
  if (min(yrs) <= 1990 && max(yrs) >= 2023) out$full_1990_2023 <- 1990:2023
  if (!length(out)) {
    yy0 <- max(min(yrs), max(yrs) - 29L)
    yy1 <- max(yrs)
    out[[paste0("last_available_", yy0, "_", yy1)]] <- yy0:yy1
  }
  out
}

pick_default_countries <- function(hmd_d, preferred = c("ITA", "SWE", "FRA", "AUS", "USA", "GBR", "ESP", "DEU"), max_countries = 5L) {
  cc <- sort(unique(as.character(hmd_d$country)))
  ans <- preferred[preferred %in% cc]
  if (length(ans) < max_countries) {
    ans <- unique(c(ans, head(setdiff(cc, ans), max_countries - length(ans))))
  }
  head(ans, max_countries)
}

run_hmd_realdata_trials <- function(hmd_d,
                                    project_dir = ".",
                                    out_dir = "hmd_realdata_results",
                                    countries = NULL,
                                    periods = NULL,
                                    age_widths = c(5L, 10L),
                                    open_age = 100L,
                                    aggregate_years = FALSE,
                                    add_year = TRUE,
                                    grid_level = c("quick", "medium", "large", "realdata"),
                                    criterion = c("bic", "aic", "bic_hybrid"),
                                    criterion_weight = 0.15,
                                    max_countries = 5L,
                                    fit_best_comparison = TRUE,
                                    best_grid_level = "medium",
                                    screening_em_tol = 2e-5,
                                    best_em_tol = 2e-5,
                                    verbose = FALSE) {
  need_pkg("data.table")
  grid_level <- match.arg(grid_level)
  criterion <- match.arg(criterion)
  ensure_dir(out_dir)

  msg("Sourcing Skellam project...")
  project_used <- source_skellam_project_complete(project_dir)

  hmd_d <- data.table::as.data.table(hmd_d)
  required <- c("country", "year", "age", "female", "male", "total")
  missing_cols <- setdiff(required, names(hmd_d))
  if (length(missing_cols)) stopf("Missing columns in hmd_d: %s", paste(missing_cols, collapse = ", "))

  hmd_d[, country := as.character(country)]
  hmd_d[, year := as.integer(year)]
  hmd_d[, age := as.integer(age)]

  msg("Writing data-quality diagnostics...")
  dq <- check_hmd_data(hmd_d)
  safe_write_csv(dq$overall, file.path(out_dir, "00_data_quality_overall.csv"))
  safe_write_csv(dq$by_country, file.path(out_dir, "00_data_quality_by_country.csv"))

  if (is.null(countries)) {
    countries <- pick_default_countries(hmd_d, max_countries = max_countries)
  } else {
    countries <- countries[countries %in% unique(hmd_d$country)]
  }
  if (!length(countries)) stopf("No selected countries are present in hmd_d.")

  if (is.null(periods)) periods <- make_default_periods(hmd_d)
  if (!length(periods)) stopf("No periods to fit.")

  msg("Countries: %s", paste(countries, collapse = ", "))
  msg("Periods: %s", paste(names(periods), collapse = ", "))
  msg("Age widths: %s", paste(age_widths, collapse = ", "))

  summaries <- list()
  cases <- list()
  k <- 0L

  for (cc in countries) {
    available_years <- sort(unique(hmd_d[country == cc, year]))
    for (pn in names(periods)) {
      yrs <- periods[[pn]]
      yrs <- yrs[yrs %in% available_years]
      if (length(yrs) < 5L) {
        msg("Skipping %s/%s: fewer than 5 available years", cc, pn)
        next
      }
      for (aw in age_widths) {
        k <- k + 1L
        case_label <- paste(cc, pn, paste0("age", aw), sep = "_")
        msg("Fitting screening case %d: %s", k, case_label)
        obj <- tryCatch({
          fit_single_hmd_case(
            hmd_d = hmd_d,
            country = cc,
            period_name = pn,
            years = yrs,
            age_width = as.integer(aw),
            open_age = as.integer(open_age),
            aggregate_years = aggregate_years,
            add_year = add_year,
            grid_level = grid_level,
            criterion = criterion,
            criterion_weight = criterion_weight,
            em_maxit = if (grid_level == "quick") 120L else 160L,
            em_tol = screening_em_tol,
            admm_maxit = if (grid_level == "quick") 180L else 240L,
            verbose = verbose
          )
        }, error = function(e) {
          msg("  ERROR in %s: %s", case_label, conditionMessage(e))
          list(
            error = conditionMessage(e),
            summary = data.frame(case_id = case_label, country = cc, period = pn,
                                 age_width = aw, error = conditionMessage(e), stringsAsFactors = FALSE)
          )
        })
        summaries[[length(summaries) + 1L]] <- obj$summary
        if (is.null(obj$error)) cases[[case_label]] <- obj
      }
    }
  }

  screening <- data.table::rbindlist(summaries, fill = TRUE)
  if ("bic_eff" %in% names(screening)) {
    data.table::setorder(screening, bic_eff)
  }
  safe_write_csv(screening, file.path(out_dir, "01_screening_summary.csv"))
  plot_screening_bic(as.data.frame(screening), file.path(out_dir, "01_screening_top_bic.pdf"))

  if (!length(cases)) {
    msg("No successful cases. See 01_screening_summary.csv for errors.")
    return(invisible(list(data_quality = dq, screening = screening, cases = cases)))
  }

  if (!("error" %in% names(screening))) screening[, error := NA_character_]
  ok_screen <- screening[is.na(error) | error == ""]
  ok_screen <- ok_screen[is.finite(bic_eff)]
  if (!nrow(ok_screen)) stopf("No successful finite-BIC cases.")

  # Prefer age_width=5 if it is close to best; otherwise take absolute best BIC.
  best_row <- ok_screen[1]
  age5 <- ok_screen[age_width == 5]
  if (nrow(age5)) {
    # If best age-5 case is within 2% of the best BIC, use it for interpretability.
    rel_gap <- (age5$bic_eff[1] - best_row$bic_eff[1]) / max(abs(best_row$bic_eff[1]), 1)
    if (is.finite(rel_gap) && rel_gap < 0.02) best_row <- age5[1]
  }

  best_case_id <- best_row$case_id[1]
  msg("Selected best/most interpretable case: %s", best_case_id)
  best_case <- cases[[best_case_id]]

  # Save best screening fit.
  safe_write_csv(best_case$summary, file.path(out_dir, "02_best_screening_summary.csv"))
  safe_write_csv(best_case$age_profile, file.path(out_dir, "best_age_profile_screening.csv"))
  safe_write_csv(best_case$fitted, file.path(out_dir, "best_fitted_values_screening.csv"))
  safe_write_csv(best_case$fit_grid$grid_report, file.path(out_dir, "best_grid_report_screening.csv"))
  saveRDS(best_case, file.path(out_dir, "best_case_screening.rds"))

  plot_age_profile(best_case$age_profile, file.path(out_dir, "best_age_profile_screening.pdf"))
  plot_observed_vs_predicted(best_case$fitted, file.path(out_dir, "best_observed_vs_predicted_screening.pdf"))
  plot_residuals_by_age(best_case$fitted, file.path(out_dir, "best_residuals_by_age_screening.pdf"))

  comparison <- NULL
  if (isTRUE(fit_best_comparison)) {
    msg("Running fuller comparison on selected best case...")
    cmp <- compare_models_for_case(
      best_case,
      grid_level = best_grid_level,
      criterion = criterion,
      criterion_weight = criterion_weight,
      em_maxit = 180L,
      em_tol = best_em_tol,
      admm_maxit = 280L,
      verbose = verbose
    )
    comparison <- cmp
    safe_write_csv(cmp$comparison, file.path(out_dir, "02_model_comparison_best_case.csv"))
    safe_write_csv(cmp$profiles, file.path(out_dir, "best_age_profiles_all_models.csv"))
    safe_write_csv(cmp$fitted, file.path(out_dir, "best_fitted_values_all_models.csv"))
    saveRDS(cmp, file.path(out_dir, "best_case_model_comparison.rds"))

    # Use shared_full comparison fit as final best full output.
    full_fit <- cmp$model_fits$shared_full
    full_outs <- make_fit_outputs(best_case$case_data, best_case$design, full_fit$best_fit, model_name = "shared_full")
    safe_write_csv(full_outs$age_profile, file.path(out_dir, "best_age_profile.csv"))
    safe_write_csv(full_outs$fitted, file.path(out_dir, "best_fitted_values.csv"))
    safe_write_csv(full_fit$grid_report, file.path(out_dir, "best_grid_report_full.csv"))
    saveRDS(full_fit$best_fit, file.path(out_dir, "best_fit_full.rds"))

    plot_age_profile(full_outs$age_profile, file.path(out_dir, "best_age_profile.pdf"))
    plot_observed_vs_predicted(full_outs$fitted, file.path(out_dir, "best_observed_vs_predicted.pdf"))
    plot_residuals_by_age(full_outs$fitted, file.path(out_dir, "best_residuals_by_age.pdf"))
  }

  msg("Done. Results written to: %s", normalizePath(out_dir))
  invisible(list(
    project_used = project_used,
    data_quality = dq,
    screening = screening,
    cases = cases,
    best_case_id = best_case_id,
    best_case = best_case,
    comparison = comparison
  ))
}

# ----------------------------- CLI parsing --------------------------------- #

parse_periods_cli <- function(x) {
  # Format: pre_covid:1990-2019,recent:2000-2019,full:1990-2023
  if (is.null(x) || !nzchar(x)) return(NULL)
  parts <- split_csv(x)
  out <- list()
  for (p in parts) {
    z <- strsplit(p, ":", fixed = TRUE)[[1]]
    if (length(z) != 2L) stopf("Bad period specification: %s", p)
    nm <- z[1]
    rr <- strsplit(z[2], "-", fixed = TRUE)[[1]]
    if (length(rr) != 2L) stopf("Bad year range in: %s", p)
    out[[nm]] <- seq.int(as.integer(rr[1]), as.integer(rr[2]))
  }
  out
}

main_cli <- function() {
  args <- parse_args_simple_local(commandArgs(trailingOnly = TRUE))
  if (!length(args)) return(invisible(NULL))

  data_path <- args$data %||% args$d %||% NULL
  project <- args$project %||% args$p %||% "."
  out <- args$out %||% "hmd_realdata_results"
  countries <- split_csv(args$countries %||% NULL, default = NULL)
  periods <- parse_periods_cli(args$periods %||% NULL)
  age_widths <- as.integer(split_csv(args$age_widths %||% "5,10"))
  grid <- args$grid %||% "quick"
  criterion <- args$criterion %||% "bic"
  open_age <- as.integer(args$open_age %||% 100L)
  add_year <- as_bool(args$add_year, TRUE)
  aggregate_years <- as_bool(args$aggregate_years, FALSE)
  fit_best_comparison <- as_bool(args$fit_best_comparison, TRUE)
  best_grid <- args$best_grid %||% "medium"
  verbose <- as_bool(args$verbose, FALSE)

  hmd_d <- load_hmd_input(data_path, object_name = args$object %||% "hmd_d")

  run_hmd_realdata_trials(
    hmd_d = hmd_d,
    project_dir = project,
    out_dir = out,
    countries = countries,
    periods = periods,
    age_widths = age_widths,
    open_age = open_age,
    aggregate_years = aggregate_years,
    add_year = add_year,
    grid_level = grid,
    criterion = criterion,
    fit_best_comparison = fit_best_comparison,
    best_grid_level = best_grid,
    verbose = verbose
  )
}

# Run CLI only when executed by Rscript with arguments, not when sourced interactively.
if (identical(environment(), globalenv())) {
  cli_args <- commandArgs(trailingOnly = TRUE)
  if (length(cli_args) && any(grepl("^--", cli_args))) {
    main_cli()
  }
}

