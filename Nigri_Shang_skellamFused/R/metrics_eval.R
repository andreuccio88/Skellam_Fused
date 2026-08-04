# Metrics, summaries, and publication-oriented Monte Carlo tables

spearman_safe <- function(x, y) suppressWarnings(stats::cor(x, y, method = "spearman"))
pearson_safe <- function(x, y) suppressWarnings(stats::cor(x, y, method = "pearson"))

segmentation_recovery_metrics <- function(est_beta, true_beta, true_labels = NULL) {
  if (is.null(true_labels)) true_labels <- detect_fused_groups(true_beta)$labels
  est_labels <- detect_fused_groups(est_beta)$labels
  list(rand_index = rand_index_labels(est_labels, true_labels),
       n_groups_est = max(est_labels), n_groups_true = max(true_labels))
}
comb2 <- function(x) x * (x - 1) / 2

adjusted_rand_index_labels <- function(a, b) {
  stopifnot(length(a) == length(b))
  n <- length(a)
  if (n <= 1L) return(1)
  tab <- table(a, b)
  sum_nij2 <- sum(comb2(tab))
  ai <- rowSums(tab)
  bj <- colSums(tab)
  sum_ai2 <- sum(comb2(ai))
  sum_bj2 <- sum(comb2(bj))
  n2 <- comb2(n)
  expected <- (sum_ai2 * sum_bj2) / max(n2, 1e-12)
  max_index <- 0.5 * (sum_ai2 + sum_bj2)
  if (abs(max_index - expected) < 1e-12) return(0)
  (sum_nij2 - expected) / (max_index - expected)
}

changepoints_from_labels <- function(lbl) {
  if (length(lbl) <= 1L) return(integer(0))
  which(diff(as.integer(lbl)) != 0L)
}

match_changepoints_tol <- function(est_cp, true_cp, lag = 0L) {
  est_cp <- as.integer(est_cp); true_cp <- as.integer(true_cp)
  if (!length(est_cp) && !length(true_cp)) return(list(tp = 0L, fp = 0L, fn = 0L))
  if (!length(true_cp)) return(list(tp = 0L, fp = length(est_cp), fn = 0L))
  if (!length(est_cp)) return(list(tp = 0L, fp = 0L, fn = length(true_cp)))
  lag <- as.integer(lag)
  used_true <- rep(FALSE, length(true_cp))
  tp <- 0L
  for (e in est_cp) {
    hits <- which(!used_true & abs(true_cp - e) <= lag)
    if (length(hits)) {
      used_true[hits[1L]] <- TRUE
      tp <- tp + 1L
    }
  }
  fp <- length(est_cp) - tp
  fn <- sum(!used_true)
  list(tp = tp, fp = fp, fn = fn)
}

changepoint_recovery_metrics <- function(est_labels, true_labels, lag = 0L) {
  est_cp <- changepoints_from_labels(est_labels)
  true_cp <- changepoints_from_labels(true_labels)
  m <- match_changepoints_tol(est_cp, true_cp, lag = lag)
  prec <- if ((m$tp + m$fp) > 0) m$tp / (m$tp + m$fp) else 1
  rec <- if ((m$tp + m$fn) > 0) m$tp / (m$tp + m$fn) else 1
  f1 <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0
  list(precision = prec, recall = rec, f1 = f1, n_cp_true = length(true_cp), n_cp_est = length(est_cp))
}


coverage_rate <- function(true_val, ci_mat) mean(true_val >= ci_mat[,1] & true_val <= ci_mat[,2])

effective_df_skellam_double <- function(fit_obj, p_beta = NULL, model_name = NULL) {
  model_name <- model_name %||% fit_obj$model_name %||% "penalized"
  if (identical(model_name, "unpenalized")) {
    if (is.null(p_beta)) p_beta <- length(fit_obj$beta1)
    return(2L * p_beta)
  }
  count_fused_blocks(fit_obj$beta1) + count_fused_blocks(fit_obj$beta2)
}

bic_eff_skellam_double <- function(loglik, n_obs, df_eff) -2 * loglik + log(n_obs) * df_eff
aic_eff_skellam_double <- function(loglik, df_eff) -2 * loglik + 2 * df_eff

assemble_replication_row <- function(rep_id, scenario_name, seed, data_obj, fit_obj, ci_obj,
                                     tune_info = list(), diag_obj = list(),
                                     changepoint_lag = 0L, ...) {
  beta1_seg <- segmentation_recovery_metrics(fit_obj$beta1, data_obj$beta1_true, data_obj$meta$true_group_labels_beta1)
  beta2_seg <- segmentation_recovery_metrics(fit_obj$beta2, data_obj$beta2_true, data_obj$meta$true_group_labels_beta2)
  true_lbl1 <- data_obj$meta$true_group_labels_beta1
  true_lbl2 <- data_obj$meta$true_group_labels_beta2
  est_lbl1 <- detect_fused_groups(fit_obj$beta1)$labels
  est_lbl2 <- detect_fused_groups(fit_obj$beta2)$labels
  seg_ari_1 <- adjusted_rand_index_labels(est_lbl1, true_lbl1)
  seg_ari_2 <- adjusted_rand_index_labels(est_lbl2, true_lbl2)
  cp1 <- changepoint_recovery_metrics(est_lbl1, true_lbl1, lag = changepoint_lag)
  cp2 <- changepoint_recovery_metrics(est_lbl2, true_lbl2, lag = changepoint_lag)

  cal <- diag_obj$calibration_summary %||% data.frame(mean_calib_mae = NA_real_, zero_calib_mae = NA_real_)
  data.frame(
    replicate = rep_id,
    scenario = scenario_name,
    seed = seed,
    n_obs = data_obj$meta$n_obs,
    p_beta = data_obj$meta$p_beta,
    total_coefficients = 2L * data_obj$meta$p_beta,
    tau1 = fit_obj$tau1, tau2 = fit_obj$tau2,
    selection_score = tune_info$best_score %||% NA_real_,
    grid_total_elapsed_sec = tune_info$grid_total_elapsed_sec %||% NA_real_,
    grid_size = tune_info$grid_size %||% NA_real_,
    criterion_weight_used = tune_info$criterion_weight %||% NA_real_,
    ci_method = as.character(ci_obj$ci_method %||% NA_character_),
    bootstrap_B_requested = ci_obj$bootstrap_B_requested %||% 0L,
    bootstrap_B_kept_beta1 = ci_obj$bootstrap_B_kept_beta1 %||% 0L,
    bootstrap_B_kept_beta2 = ci_obj$bootstrap_B_kept_beta2 %||% 0L,
    beta1_mse = mean((fit_obj$beta1 - data_obj$beta1_true)^2),
    beta2_mse = mean((fit_obj$beta2 - data_obj$beta2_true)^2),
    beta1_mae = mean(abs(fit_obj$beta1 - data_obj$beta1_true)),
    beta2_mae = mean(abs(fit_obj$beta2 - data_obj$beta2_true)),
    beta1_corr = pearson_safe(fit_obj$beta1, data_obj$beta1_true),
    beta2_corr = pearson_safe(fit_obj$beta2, data_obj$beta2_true),
    beta1_spearman = spearman_safe(fit_obj$beta1, data_obj$beta1_true),
    beta2_spearman = spearman_safe(fit_obj$beta2, data_obj$beta2_true),
    beta1_sign_agreement = mean(sign(fit_obj$beta1) == sign(data_obj$beta1_true)),
    beta2_sign_agreement = mean(sign(fit_obj$beta2) == sign(data_obj$beta2_true)),
    lambda_rmse = sqrt(mean((fit_obj$lambda_hat - data_obj$lambda_true)^2)),
    mu_rmse = sqrt(mean((fit_obj$mu_hat - data_obj$mu_true)^2)),
    seg_rand_index_1 = beta1_seg$rand_index,
    seg_rand_index_2 = beta2_seg$rand_index,
    seg_ari_1 = seg_ari_1,
    seg_ari_2 = seg_ari_2,
    cp_precision_1 = cp1$precision,
    cp_recall_1 = cp1$recall,
    cp_f1_1 = cp1$f1,
    cp_precision_2 = cp2$precision,
    cp_recall_2 = cp2$recall,
    cp_f1_2 = cp2$f1,
    n_cp_true_1 = cp1$n_cp_true,
    n_cp_true_2 = cp2$n_cp_true,
    n_cp_est_1 = cp1$n_cp_est,
    n_cp_est_2 = cp2$n_cp_est,

    n_groups_true_1 = beta1_seg$n_groups_true,
    n_groups_true_2 = beta2_seg$n_groups_true,
    beta1_cov_rate = coverage_rate(data_obj$beta1_true, ci_obj$ci_beta1),
    beta2_cov_rate = coverage_rate(data_obj$beta2_true, ci_obj$ci_beta2),
    beta1_ci_mean_length = mean(ci_obj$ci_beta1[,2] - ci_obj$ci_beta1[,1]),
    beta2_ci_mean_length = mean(ci_obj$ci_beta2[,2] - ci_obj$ci_beta2[,1]),
    beta1_ci_ok_frac = mean(ci_obj$ci_ok_beta1),
    beta2_ci_ok_frac = mean(ci_obj$ci_ok_beta2),
    n_groups_pen_1 = count_fused_blocks(fit_obj$beta1),
    n_groups_pen_2 = count_fused_blocks(fit_obj$beta2),
    n_groups_refit_1 = ci_obj$n_groups1,
    n_groups_refit_2 = ci_obj$n_groups2,
    group_ratio_pen_1 = count_fused_blocks(fit_obj$beta1) / beta1_seg$n_groups_true,
    group_ratio_pen_2 = count_fused_blocks(fit_obj$beta2) / beta2_seg$n_groups_true,
    oversmooth_flag_pen_1 = as.integer(count_fused_blocks(fit_obj$beta1) < 0.7 * beta1_seg$n_groups_true),
    oversmooth_flag_pen_2 = as.integer(count_fused_blocks(fit_obj$beta2) < 0.7 * beta2_seg$n_groups_true),
    undersmooth_flag_pen_1 = as.integer(count_fused_blocks(fit_obj$beta1) > 1.3 * beta1_seg$n_groups_true),
    undersmooth_flag_pen_2 = as.integer(count_fused_blocks(fit_obj$beta2) > 1.3 * beta2_seg$n_groups_true),
    em_iter = fit_obj$em_iter,
    fit_elapsed_sec = fit_obj$elapsed_sec,
    em_monotonicity_violations = fit_obj$em_monotonicity_violations,
    em_monotonicity_max_drop = fit_obj$em_monotonicity_max_drop,
    em_monotonicity_total_drop = fit_obj$em_monotonicity_total_drop,
    avg_admm_iter_1 = mean(fit_obj$trace$admm_iter1),
    avg_admm_iter_2 = mean(fit_obj$trace$admm_iter2),
    admm_conv_frac_1 = mean(fit_obj$trace$admm_conv1),
    admm_conv_frac_2 = mean(fit_obj$trace$admm_conv2),
    pearson_mean = diag_obj$residual_summary$value[diag_obj$residual_summary$metric == "pearson_mean"],
    pearson_sd = diag_obj$residual_summary$value[diag_obj$residual_summary$metric == "pearson_sd"],
    pearson_abs_gt3 = diag_obj$residual_summary$value[diag_obj$residual_summary$metric == "pearson_abs_gt3"],
    zero_rate_obs = diag_obj$zero_check$observed_zero_rate,
    zero_rate_pred = diag_obj$zero_check$mean_pred_zero_rate,
    calib_mean_mae = cal$mean_calib_mae,
    calib_zero_mae = cal$zero_calib_mae,
    grad_beta1_sur_maxabs = fit_obj$surrogate_gradients$grad_beta1_sur_maxabs,
    grad_beta2_sur_maxabs = fit_obj$surrogate_gradients$grad_beta2_sur_maxabs,
    loglik = fit_obj$loglik,
    objective = fit_obj$objective,
    stringsAsFactors = FALSE
  )
}

model_comparison_row <- function(rep_id, scenario_name, seed, model_name, data_obj, fit_obj,
                                 tuning_criterion = NA_character_,
                                 selection_score = NA_real_, grid_total_elapsed_sec = NA_real_,
                                 grid_size = NA_real_, criterion_weight = NA_real_,
                                 changepoint_lag = 0L) {
  beta1_seg <- segmentation_recovery_metrics(fit_obj$beta1, data_obj$beta1_true, data_obj$meta$true_group_labels_beta1)
  beta2_seg <- segmentation_recovery_metrics(fit_obj$beta2, data_obj$beta2_true, data_obj$meta$true_group_labels_beta2)
  true_lbl1 <- data_obj$meta$true_group_labels_beta1
  true_lbl2 <- data_obj$meta$true_group_labels_beta2
  est_lbl1 <- detect_fused_groups(fit_obj$beta1)$labels
  est_lbl2 <- detect_fused_groups(fit_obj$beta2)$labels
  seg_ari_1 <- adjusted_rand_index_labels(est_lbl1, true_lbl1)
  seg_ari_2 <- adjusted_rand_index_labels(est_lbl2, true_lbl2)
  cp1 <- changepoint_recovery_metrics(est_lbl1, true_lbl1, lag = changepoint_lag)
  cp2 <- changepoint_recovery_metrics(est_lbl2, true_lbl2, lag = changepoint_lag)

  df_eff <- effective_df_skellam_double(fit_obj, p_beta = data_obj$meta$p_beta, model_name = model_name)
  data.frame(
    replicate = rep_id, scenario = scenario_name, seed = seed, model = model_name,
    n_obs = data_obj$meta$n_obs, p_beta = data_obj$meta$p_beta, total_coefficients = 2L * data_obj$meta$p_beta,
    tuning_criterion = tuning_criterion, criterion_weight_used = criterion_weight,
    tau1 = fit_obj$tau1 %||% 0, tau2 = fit_obj$tau2 %||% 0,
    selection_score = selection_score, grid_total_elapsed_sec = grid_total_elapsed_sec, grid_size = grid_size,
    df_eff = df_eff,
    loglik = fit_obj$loglik,
    objective = fit_obj$objective %||% fit_obj$loglik,
    bic_eff = bic_eff_skellam_double(fit_obj$loglik, data_obj$meta$n_obs, df_eff),
    aic_eff = aic_eff_skellam_double(fit_obj$loglik, df_eff),
    beta1_mse = mean((fit_obj$beta1 - data_obj$beta1_true)^2),
    beta2_mse = mean((fit_obj$beta2 - data_obj$beta2_true)^2),
    beta1_mae = mean(abs(fit_obj$beta1 - data_obj$beta1_true)),
    beta2_mae = mean(abs(fit_obj$beta2 - data_obj$beta2_true)),
    beta1_corr = pearson_safe(fit_obj$beta1, data_obj$beta1_true),
    beta2_corr = pearson_safe(fit_obj$beta2, data_obj$beta2_true),
    lambda_rmse = sqrt(mean((fit_obj$lambda_hat - data_obj$lambda_true)^2)),
    mu_rmse = sqrt(mean((fit_obj$mu_hat - data_obj$mu_true)^2)),
    seg_rand_index_1 = beta1_seg$rand_index, seg_rand_index_2 = beta2_seg$rand_index,
    seg_ari_1 = seg_ari_1, seg_ari_2 = seg_ari_2,
    cp_f1_1 = cp1$f1, cp_f1_2 = cp2$f1,
    n_cp_true_1 = cp1$n_cp_true, n_cp_true_2 = cp2$n_cp_true,
    n_cp_est_1 = cp1$n_cp_est, n_cp_est_2 = cp2$n_cp_est,

    n_groups_est_1 = count_fused_blocks(fit_obj$beta1), n_groups_est_2 = count_fused_blocks(fit_obj$beta2),
    n_groups_true_1 = beta1_seg$n_groups_true, n_groups_true_2 = beta2_seg$n_groups_true,
    group_ratio_1 = count_fused_blocks(fit_obj$beta1) / beta1_seg$n_groups_true,
    group_ratio_2 = count_fused_blocks(fit_obj$beta2) / beta2_seg$n_groups_true,
    fit_elapsed_sec = fit_obj$elapsed_sec %||% NA_real_,
    em_iter = fit_obj$em_iter %||% NA_real_,
    stringsAsFactors = FALSE
  )
}

add_model_comparison_deltas <- function(comp_df) {
  if (!nrow(comp_df)) return(comp_df)
  key <- paste(comp_df$scenario, comp_df$replicate, sep = "::")
  out <- comp_df
  out$loglik_unpen <- NA_real_
  out$bic_eff_unpen <- NA_real_
  out$aic_eff_unpen <- NA_real_
  unpen_map_ll <- tapply(comp_df$loglik[comp_df$model == "unpenalized"], key[comp_df$model == "unpenalized"], identity)
  unpen_map_bic <- tapply(comp_df$bic_eff[comp_df$model == "unpenalized"], key[comp_df$model == "unpenalized"], identity)
  unpen_map_aic <- tapply(comp_df$aic_eff[comp_df$model == "unpenalized"], key[comp_df$model == "unpenalized"], identity)
  for (i in seq_len(nrow(out))) {
    k <- key[i]
    out$loglik_unpen[i] <- unpen_map_ll[[k]] %||% NA_real_
    out$bic_eff_unpen[i] <- unpen_map_bic[[k]] %||% NA_real_
    out$aic_eff_unpen[i] <- unpen_map_aic[[k]] %||% NA_real_
  }
  out$delta_loglik_vs_unpen <- out$loglik - out$loglik_unpen
  out$delta_bic_vs_unpen <- out$bic_eff - out$bic_eff_unpen
  out$delta_aic_vs_unpen <- out$aic_eff - out$aic_eff_unpen
  out
}

summarize_metrics_by_scenario <- function(rep_df) {
  sp <- split(rep_df, rep_df$scenario)
  out <- lapply(sp, function(df) {
    keep <- setdiff(names(df), c("replicate","scenario","seed","ci_method","wald_type"))
    do.call(rbind, lapply(keep, function(k) {
      st <- summary_stats_table(df[[k]])
      data.frame(metric = k, t(st), row.names = NULL, stringsAsFactors = FALSE)
    }))
  })
  out
}

summarize_model_comparison <- function(comp_df) {
  if (!nrow(comp_df)) return(data.frame())
  keep_drop <- c("replicate","scenario","seed","model","tuning_criterion")
  split_idx <- interaction(comp_df$scenario, comp_df$model, drop = TRUE)
  parts <- split(comp_df, split_idx)
  out <- lapply(parts, function(df) {
    keep <- setdiff(names(df), keep_drop)
    do.call(rbind, lapply(keep, function(k) {
      st <- summary_stats_table(df[[k]])
      data.frame(scenario = df$scenario[1], model = df$model[1], metric = k, t(st), row.names = NULL, stringsAsFactors = FALSE)
    }))
  })
  do.call(rbind, out)
}

paper_metric_subset <- function(summary_df) {
  keep <- c("n_obs","p_beta","total_coefficients","tau1","tau2",
            "beta1_mse","beta2_mse","beta1_mae","beta2_mae","lambda_rmse","mu_rmse",
            "beta1_corr","beta2_corr","seg_rand_index_1","seg_rand_index_2","seg_ari_1","seg_ari_2","cp_f1_1","cp_f1_2","n_cp_true_1","n_cp_true_2","n_cp_est_1","n_cp_est_2","seg_ari_1","seg_ari_2","cp_precision_1","cp_recall_1","cp_f1_1","cp_precision_2","cp_recall_2","cp_f1_2","n_cp_true_1","n_cp_true_2","n_cp_est_1","n_cp_est_2",
            "n_groups_pen_1","n_groups_pen_2","n_groups_true_1","n_groups_true_2",
            "beta1_cov_rate","beta2_cov_rate","beta1_ci_mean_length","beta2_ci_mean_length",
            "zero_rate_obs","zero_rate_pred","calib_mean_mae","calib_zero_mae",
            "em_iter","admm_conv_frac_1","admm_conv_frac_2","fit_elapsed_sec","grid_total_elapsed_sec",
            "bootstrap_B_requested","bootstrap_B_kept_beta1","bootstrap_B_kept_beta2")
  summary_df[summary_df$metric %in% keep, , drop = FALSE]
}

paper_model_comparison_subset <- function(summary_df) {
  keep <- c("df_eff","tau1","tau2","loglik","bic_eff","aic_eff",
            "delta_loglik_vs_unpen","delta_bic_vs_unpen","delta_aic_vs_unpen",
            "beta1_mse","beta2_mse","lambda_rmse","mu_rmse",
            "beta1_corr","beta2_corr","seg_rand_index_1","seg_rand_index_2","seg_ari_1","seg_ari_2","cp_f1_1","cp_f1_2","n_cp_true_1","n_cp_true_2","n_cp_est_1","n_cp_est_2","seg_ari_1","seg_ari_2","cp_precision_1","cp_recall_1","cp_f1_1","cp_precision_2","cp_recall_2","cp_f1_2","n_cp_true_1","n_cp_true_2","n_cp_est_1","n_cp_est_2",
            "n_groups_est_1","n_groups_est_2","group_ratio_1","group_ratio_2",
            "fit_elapsed_sec","grid_total_elapsed_sec","selection_score")
  summary_df[summary_df$metric %in% keep, , drop = FALSE]
}



# ---- Publication-ready LaTeX tables for model comparison and performance ----

format_mean_sd <- function(mean_val, sd_val, digits = 3) {
  if (!is.finite(mean_val) || !is.finite(sd_val)) return("")
  paste0(formatC(mean_val, format = "f", digits = digits), " (", formatC(sd_val, format = "f", digits = digits), ")")
}

format_median_band <- function(x, digits = 3, probs = c(0.10, 0.90)) {
  x <- x[is.finite(x)]
  if (!length(x)) return("")
  q <- stats::quantile(x, probs = probs, names = FALSE)
  med <- stats::median(x)
  paste0(formatC(med, format = "f", digits = digits),
         " [", formatC(q[1], format = "f", digits = digits),
         ", ", formatC(q[2], format = "f", digits = digits), "]")
}

write_latex_table <- function(df, file, caption = NULL, label = NULL, align = NULL, digits = 3) {
  ensure_dir(dirname(file))
  if (is.null(align)) align <- paste0("l", paste(rep("c", ncol(df)-1), collapse = ""))
  con <- file(file, open = "wt"); on.exit(close(con), add = TRUE)
  cat("% Auto-generated by the simulation code\n", file = con)
  cat("\\begin{table}[!ht]\n\\centering\n", file = con)
  if (!is.null(caption)) cat(paste0("\\caption{", caption, "}\n"), file = con)
  if (!is.null(label)) cat(paste0("\\label{", label, "}\n"), file = con)
  cat(paste0("\\begin{tabular}{", align, "}\n"), file = con)
  cat("\\toprule\n", file = con)
  cat(paste(names(df), collapse = " & "), " \\\\ \n", sep = "", file = con)
  cat("\\midrule\n", file = con)
  for (i in seq_len(nrow(df))) {
    row <- df[i, , drop = FALSE]
    vals <- vapply(seq_len(ncol(df)), function(j) as.character(row[[j]]), character(1))
    vals[is.na(vals)] <- ""
    cat(paste(vals, collapse = " & "), " \\\\ \n", sep = "", file = con)
  }
  cat("\\bottomrule\n", file = con)
  cat("\\end{tabular}\n\\end{table}\n", file = con)
  invisible(file)
}

model_win_rates <- function(comp_df, scenario_name, score_col = "bic_eff") {
  d <- comp_df[comp_df$scenario == scenario_name, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  by_rep <- split(d, d$replicate)
  wins <- lapply(by_rep, function(dd) {
    dd <- dd[order(dd[[score_col]]), , drop = FALSE]
    dd$model[1]
  })
  wins <- unlist(wins)
  tab <- as.data.frame(table(wins), stringsAsFactors = FALSE)
  names(tab) <- c("model","wins")
  tab$win_rate <- tab$wins / length(by_rep)
  tab
}

make_publication_model_table <- function(comp_df, scenario_name, digits = 3) {
  d <- comp_df[comp_df$scenario == scenario_name, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  models <- unique(d$model)
  # win rates
  w_bic <- model_win_rates(comp_df, scenario_name, "bic_eff")
  w_aic <- model_win_rates(comp_df, scenario_name, "aic_eff")
  get_wr <- function(wtab, m) {
    hit <- which(wtab$model == m)
    if (!length(hit)) return(0)
    wtab$win_rate[hit[1]]
  }
  rows <- lapply(models, function(m) {
    dm <- d[d$model == m, , drop = FALSE]
    data.frame(
      Model = m,
      df_eff = format_mean_sd(mean(dm$df_eff), stats::sd(dm$df_eff), digits),
      BIC = format_mean_sd(mean(dm$bic_eff), stats::sd(dm$bic_eff), digits),
      DeltaBIC = format_mean_sd(mean(dm$delta_bic_vs_unpen), stats::sd(dm$delta_bic_vs_unpen), digits),
      LogLik = format_mean_sd(mean(dm$loglik), stats::sd(dm$loglik), digits),
      `BIC win` = formatC(get_wr(w_bic, m), format = "f", digits = 2),
      `AIC win` = formatC(get_wr(w_aic, m), format = "f", digits = 2),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_publication_model_table_median <- function(comp_df, scenario_name, digits = 3, probs = c(0.10,0.90)) {
  d <- comp_df[comp_df$scenario == scenario_name, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  models <- unique(d$model)
  # win rates
  w_bic <- model_win_rates(comp_df, scenario_name, "bic_eff")
  w_aic <- model_win_rates(comp_df, scenario_name, "aic_eff")
  get_wr <- function(wtab, m) {
    hit <- which(wtab$model == m)
    if (!length(hit)) return(0)
    wtab$win_rate[hit[1]]
  }
  rows <- lapply(models, function(m) {
    dm <- d[d$model == m, , drop = FALSE]
    data.frame(
      Model = m,
      df_eff = format_median_band(dm$df_eff, digits, probs),
      BIC = format_median_band(dm$bic_eff, digits, probs),
      DeltaBIC = format_median_band(dm$delta_bic_vs_unpen, digits, probs),
      LogLik = format_median_band(dm$loglik, digits, probs),
      `BIC win` = formatC(get_wr(w_bic, m), format = "f", digits = 2),
      `AIC win` = formatC(get_wr(w_aic, m), format = "f", digits = 2),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_publication_performance_table <- function(comp_df, scenario_name, digits = 3) {
  d <- comp_df[comp_df$scenario == scenario_name, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  models <- unique(d$model)
  rows <- lapply(models, function(m) {
    dm <- d[d$model == m, , drop = FALSE]
    data.frame(
      Model = m,
      `MSE beta1` = format_mean_sd(mean(dm$beta1_mse), stats::sd(dm$beta1_mse), digits),
      `MSE beta2` = format_mean_sd(mean(dm$beta2_mse), stats::sd(dm$beta2_mse), digits),
      `Corr beta1` = format_mean_sd(mean(dm$beta1_corr), stats::sd(dm$beta1_corr), digits),
      `Corr beta2` = format_mean_sd(mean(dm$beta2_corr), stats::sd(dm$beta2_corr), digits),
      `RMSE lambda` = format_mean_sd(mean(dm$lambda_rmse), stats::sd(dm$lambda_rmse), digits),
      `RMSE mu` = format_mean_sd(mean(dm$mu_rmse), stats::sd(dm$mu_rmse), digits),
      `Groups1` = format_mean_sd(mean(dm$n_groups_est_1), stats::sd(dm$n_groups_est_1), digits),
      `Groups2` = format_mean_sd(mean(dm$n_groups_est_2), stats::sd(dm$n_groups_est_2), digits),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_publication_performance_table_median <- function(comp_df, scenario_name, digits = 3, probs = c(0.10,0.90)) {
  d <- comp_df[comp_df$scenario == scenario_name, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  models <- unique(d$model)
  rows <- lapply(models, function(m) {
    dm <- d[d$model == m, , drop = FALSE]
    data.frame(
      Model = m,
      `MSE beta1` = format_median_band(dm$beta1_mse, digits, probs),
      `MSE beta2` = format_median_band(dm$beta2_mse, digits, probs),
      `Corr beta1` = format_median_band(dm$beta1_corr, digits, probs),
      `Corr beta2` = format_median_band(dm$beta2_corr, digits, probs),
      `RMSE lambda` = format_median_band(dm$lambda_rmse, digits, probs),
      `RMSE mu` = format_median_band(dm$mu_rmse, digits, probs),
      `Groups1` = format_median_band(dm$n_groups_est_1, digits, probs),
      `Groups2` = format_median_band(dm$n_groups_est_2, digits, probs),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

write_publication_tables_all <- function(comp_df, outdir, scenarios = NULL) {
  if (is.null(scenarios)) scenarios <- unique(as.character(comp_df$scenario))
  for (sc in scenarios) {
    # Main tables: median [10%, 90%]
    tab1_med <- make_publication_model_table_median(comp_df, sc)
    tab2_med <- make_publication_performance_table_median(comp_df, sc)
    if (nrow(tab1_med)) write_latex_table(tab1_med, file.path(outdir, paste0("table_model_comparison_", sc, ".tex")),
                                          caption = paste0("Model comparison (", sc, "). Entries are median [10\\%, 90\\%] across Monte Carlo replications."),
                                          label = paste0("tab:modelcomp_", sc))
    if (nrow(tab2_med)) write_latex_table(tab2_med, file.path(outdir, paste0("table_performance_", sc, ".tex")),
                                          caption = paste0("Estimation performance by model (", sc, "). Entries are median [10\\%, 90\\%] across Monte Carlo replications."),
                                          label = paste0("tab:perf_", sc))

    # Supplementary tables: mean (sd)
    tab1 <- make_publication_model_table(comp_df, sc)
    tab2 <- make_publication_performance_table(comp_df, sc)
    if (nrow(tab1)) write_latex_table(tab1, file.path(outdir, paste0("table_model_comparison_", sc, "_meansd.tex")),
                                      caption = paste0("Model comparison (", sc, "). Entries are mean (sd) across Monte Carlo replications."),
                                      label = paste0("tab:modelcomp_meansd_", sc))
    if (nrow(tab2)) write_latex_table(tab2, file.path(outdir, paste0("table_performance_", sc, "_meansd.tex")),
                                      caption = paste0("Estimation performance by model (", sc, "). Entries are mean (sd) across Monte Carlo replications."),
                                      label = paste0("tab:perf_meansd_", sc))
  }
  invisible(TRUE)
}
