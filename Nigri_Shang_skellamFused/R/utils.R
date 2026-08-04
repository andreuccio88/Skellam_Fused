# General utilities

timestamp_string <- function() format(Sys.time(), "%Y%m%d_%H%M%S")

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

safe_solve <- function(A, b = NULL, ridge = 1e-8) {
  p <- ncol(A)
  A2 <- A + diag(ridge, p)
  if (is.null(b)) solve(A2) else solve(A2, b)
}

soft_threshold <- function(x, kappa) sign(x) * pmax(abs(x) - kappa, 0)
vec_norm2 <- function(x) sqrt(sum(x * x))

parse_args_simple <- function(args) {
  out <- list()
  for (a in args) {
    if (grepl("^--", a)) {
      kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- if (length(kv) > 1) kv[2] else TRUE
    }
  }
  out
}

as_logical_str <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("1","true","t","yes","y")
}

as_int_str <- function(x, default) if (is.null(x)) default else as.integer(x)
as_num_str <- function(x, default) if (is.null(x)) default else as.numeric(x)
as_char_str <- function(x, default) if (is.null(x)) default else as.character(x)

save_rds_safe <- function(obj, file) {
  ensure_dir(dirname(file)); saveRDS(obj, file)
}
write_csv_safe <- function(df, file, row.names = FALSE) {
  ensure_dir(dirname(file)); utils::write.csv(df, file, row.names = row.names)
}
progress_message <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

pretty_num <- function(x, digits = 4) format(round(x, digits), nsmall = digits)

make_math_labels <- function(prefix = c("beta", "gamma"), idx) {
  prefix <- match.arg(prefix)
  as.expression(lapply(idx, function(k) bquote(.(as.name(prefix))[.(k)])))
}

make_grid_tau2 <- function(tau1, tau2) {
  expand.grid(tau1 = tau1, tau2 = tau2, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

summary_stats_table <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(mean = NA_real_, sd = NA_real_, median = NA_real_, q10 = NA_real_, q90 = NA_real_))
  c(mean = mean(x), sd = stats::sd(x), median = stats::median(x),
    q10 = as.numeric(stats::quantile(x, 0.10)), q90 = as.numeric(stats::quantile(x, 0.90)))
}

change_point_frequency_from_beta_mat <- function(beta_mat, tol = 1e-4) {
  p <- ncol(beta_mat)
  if (p <= 1L) return(numeric(0))
  out <- rep(0, p - 1L)
  for (i in seq_len(nrow(beta_mat))) out <- out + as.numeric(abs(diff(beta_mat[i, ])) > tol)
  out / nrow(beta_mat)
}

default_scenario_tuning_plan <- function(scenarios = c("easy", "hard_mod"),
                                         global_strength = "moderate",
                                         global_criterion = "bic_hybrid",
                                         global_weight = 0.15) {
  scenarios <- unique(as.character(scenarios))
  out <- data.frame(
    scenario = scenarios,
    tuning_strength = global_strength,
    tuning_criterion = global_criterion,
    criterion_weight = global_weight,
    stringsAsFactors = FALSE
  )
  if ("easy" %in% out$scenario) {
    out[out$scenario == "easy", c("tuning_strength","tuning_criterion","criterion_weight")] <-
      # Slightly stronger default for easy: helps avoid undersmoothing in the fused component.
      list("strong", "bic_hybrid", 0.30)
  }
  if ("hard_mod" %in% out$scenario) {
    out[out$scenario == "hard_mod", c("tuning_strength","tuning_criterion","criterion_weight")] <-
      list("dense", "bic", 0.00)
  }
  if ("hard" %in% out$scenario) {
    out[out$scenario == "hard", c("tuning_strength","tuning_criterion","criterion_weight")] <-
      list("strong", "bic", 0.00)
  }
  out
}

override_scenario_tuning_plan <- function(plan_df, args_list = list()) {
  if (is.null(plan_df) || !nrow(plan_df)) return(plan_df)
  for (sc in plan_df$scenario) {
    for (nm in c("tuning_strength", "tuning_criterion", "criterion_weight")) {
      key <- paste0(nm, "_", sc)
      if (!is.null(args_list[[key]])) {
        if (nm == "criterion_weight") plan_df[plan_df$scenario == sc, nm] <- as_num_str(args_list[[key]], 0)
        else plan_df[plan_df$scenario == sc, nm] <- as.character(args_list[[key]])
      }
    }
  }
  plan_df
}

as_scenario_tuning_plan_list <- function(plan_df) {
  out <- vector("list", nrow(plan_df)); names(out) <- plan_df$scenario
  for (i in seq_len(nrow(plan_df))) {
    out[[plan_df$scenario[i]]] <- list(
      tuning_strength = as.character(plan_df$tuning_strength[i]),
      tuning_criterion = as.character(plan_df$tuning_criterion[i]),
      criterion_weight = as.numeric(plan_df$criterion_weight[i])
    )
  }
  out
}
