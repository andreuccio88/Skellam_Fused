# Parallel Monte Carlo runner

resolve_scenario_tuning <- function(scenario_name, scenario_tuning_plan = NULL,
                                    tuning_strength = "moderate", tuning_criterion = "bic_hybrid",
                                    criterion_weight = 0.15) {
  out <- list(tuning_strength = tuning_strength, tuning_criterion = tuning_criterion, criterion_weight = criterion_weight)
  if (is.null(scenario_tuning_plan)) return(out)
  if (is.data.frame(scenario_tuning_plan)) {
    hit <- which(as.character(scenario_tuning_plan$scenario) == scenario_name)
    if (length(hit)) {
      h <- hit[1L]
      out$tuning_strength <- as.character(scenario_tuning_plan$tuning_strength[h])
      out$tuning_criterion <- as.character(scenario_tuning_plan$tuning_criterion[h])
      out$criterion_weight <- as.numeric(scenario_tuning_plan$criterion_weight[h])
    }
  }
  out
}

coerce_unpenalized_double_fit <- function(raw_fit, y, W, o1 = NULL, o2 = NULL, elapsed_sec = NA_real_) {
  p <- ncol(W)
  lambda_hat <- raw_fit$lambda_hat
  mu_hat <- raw_fit$mu_hat
  ll <- skellam_loglik(y, lambda_hat, mu_hat)
  trace <- data.frame(iter = seq_len(nrow(raw_fit$trace)),
                      admm_iter1 = 0L, admm_iter2 = 0L, admm_conv1 = 1L, admm_conv2 = 1L)
  list(
    beta1 = raw_fit$beta1, beta2 = raw_fit$beta2,
    lambda_hat = lambda_hat, mu_hat = mu_hat,
    loglik = ll, objective = ll, penalty1 = 0, penalty2 = 0, penalty_total = 0,
    tau1 = 0, tau2 = 0, D = make_diff_matrix(p)$D, l1_weights = rep(1, p),
    em_converged = raw_fit$em_converged, em_iter = raw_fit$em_iter, trace = trace,
    elapsed_sec = elapsed_sec,
    em_monotonicity_violations = NA_integer_, em_monotonicity_max_drop = NA_real_, em_monotonicity_total_drop = NA_real_,
    surrogate_gradients = list(grad_beta1_sur_maxabs = NA_real_, grad_beta2_sur_maxabs = NA_real_),
    model_name = "unpenalized"
  )
}

fit_unpenalized_full_double <- function(y, W, o1 = NULL, o2 = NULL, em_control = list()) {
  t0 <- proc.time()[3]
  raw_fit <- fit_skellam_double_unpenalized_em(y, W, W, o1 = o1, o2 = o2,
                                               em_maxit = em_control$em_maxit %||% 180L,
                                               em_tol = em_control$em_tol %||% 1e-5)
  coerce_unpenalized_double_fit(raw_fit, y = y, W = W, o1 = o1, o2 = o2, elapsed_sec = proc.time()[3] - t0)
}

# Intercept-safe penalty components (kept generic for future real-data use)
make_penalty_components <- function(W, penalize_intercept = FALSE, intercept_col = 1L) {
  p <- ncol(W)
  l1_weights <- rep(1, p)
  D <- make_diff_matrix(p)$D
  # If the intercept column is constant 1s, exclude from penalties unless requested
  if (!isTRUE(penalize_intercept) && p >= intercept_col) {
    colv <- W[, intercept_col]
    if (max(abs(colv - 1)) < 1e-12) {
      l1_weights[intercept_col] <- 0
      # Remove intercept from fused differences by zeroing its column in D
      if (nrow(D) > 0) D[, intercept_col] <- 0
    }
  }
  list(D = D, l1_weights = l1_weights)
}

fit_model_suite_single <- function(data_obj, scenario_name, local_tuning, fit_control, admm_control,
                                  penalize_intercept = FALSE, intercept_col = 1L) {
  pen <- make_penalty_components(data_obj$W, penalize_intercept = penalize_intercept, intercept_col = intercept_col)
  D <- pen$D
  l1_weights <- pen$l1_weights

  grid_full <- default_tuning_grid(data_obj, strength = local_tuning$tuning_strength, scenario_name = scenario_name, model_variant = "full")
  fit_full_grid <- fit_skellam_double_grid(y = data_obj$y, W = data_obj$W, o1 = data_obj$o1, o2 = data_obj$o2,
                                           grid = grid_full, D = D, l1_weights = l1_weights,
                                           criterion = local_tuning$tuning_criterion,
                                           criterion_weight = local_tuning$criterion_weight,
                                           em_control = fit_control, admm_control = admm_control, verbose = FALSE)
  fit_full_grid$best_fit$model_name <- "shared_full"

  grid_fusion <- default_tuning_grid(data_obj, strength = local_tuning$tuning_strength, scenario_name = scenario_name, model_variant = "fusion_only")
  fit_fusion_grid <- fit_skellam_double_grid(y = data_obj$y, W = data_obj$W, o1 = data_obj$o1, o2 = data_obj$o2,
                                             grid = grid_fusion, D = D, l1_weights = l1_weights,
                                             criterion = local_tuning$tuning_criterion,
                                             criterion_weight = local_tuning$criterion_weight,
                                             em_control = fit_control, admm_control = admm_control, verbose = FALSE)
  fit_fusion_grid$best_fit$model_name <- "fusion_only"

  fit_unpen <- fit_unpenalized_full_double(data_obj$y, data_obj$W, data_obj$o1, data_obj$o2, em_control = fit_control)
  fit_unpen$model_name <- "unpenalized"

  list(full = fit_full_grid, fusion_only = fit_fusion_grid, unpenalized = fit_unpen)
}

single_replication_run <- function(rep_id, scenario_name, seed,
                                   scenario_tuning_plan = NULL,
                                   tuning_strength = "moderate",
                                   tuning_criterion = "bic_hybrid",
                                   criterion_weight = 0.15,
                                   fit_control = list(), admm_control = list(),
                                   ci_conf_level = 0.95,
                                   ci_pipeline = c("wald_then_bootstrap", "wald", "bootstrap"),
                                   wald_type = c("louis", "naive"),
                                   bootstrap_B = 200L,
                                   bootstrap_progress = FALSE,
                                   changepoint_lag = 0L,
                                   simulate_args = list(),
                                   penalize_intercept = FALSE,
                                   intercept_col = 1L,
                                   verbose = FALSE) {
  t_all0 <- proc.time()[3]
  set.seed(seed)

  ci_pipeline <- match.arg(ci_pipeline)
  wald_type <- match.arg(wald_type)

  p_beta_override <- simulate_args[[scenario_name]] %||% NULL
  data_obj <- simulate_skellam_dataset(scenario = scenario_name, seed = seed, p_beta_override = p_beta_override)
  local_tuning <- resolve_scenario_tuning(scenario_name, scenario_tuning_plan, tuning_strength, tuning_criterion, criterion_weight)

  fit_suite <- fit_model_suite_single(data_obj, scenario_name, local_tuning, fit_control, admm_control,
                                      penalize_intercept = penalize_intercept, intercept_col = intercept_col)
  fit <- fit_suite$full$best_fit

  # Inference: grouped refit once, Wald always computed; bootstrap optionally.
  do_boot <- (ci_pipeline %in% c("wald_then_bootstrap", "bootstrap"))
  ci_pipe <- refit_grouped_double_ci_pipeline(y = data_obj$y, W = data_obj$W,
                                              beta1_hat_pen = fit$beta1, beta2_hat_pen = fit$beta2,
                                              o1 = data_obj$o1, o2 = data_obj$o2,
                                              conf_level = ci_conf_level,
                                              wald_type = wald_type,
                                              bootstrap_B = bootstrap_B,
                                              bootstrap_seed = seed + 100000L,
                                              bootstrap_progress = bootstrap_progress,
                                              run_bootstrap = do_boot)

  ci_primary <- if (ci_pipeline == "bootstrap") ci_pipe$bootstrap else ci_pipe$wald

  fusion_refit <- refit_grouped_double_core(y = data_obj$y, W = data_obj$W,
                                            beta1_hat_pen = fit_suite$fusion_only$best_fit$beta1,
                                            beta2_hat_pen = fit_suite$fusion_only$best_fit$beta2,
                                            o1 = data_obj$o1, o2 = data_obj$o2)

  diag_obj <- fit_diagnostics_skellam_double(y = data_obj$y, fit = fit, data_obj = data_obj)

  rep_row_wald <- NULL
  rep_row_boot <- NULL

  if (ci_pipeline %in% c("wald_then_bootstrap", "wald")) {
    rep_row_wald <- assemble_replication_row(rep_id, scenario_name, seed, data_obj, fit, ci_pipe$wald,
                                            tune_info = list(best_score = fit_suite$full$best_score,
                                                             grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec,
                                                             grid_size = nrow(fit_suite$full$grid_ordered),
                                                             criterion_weight = local_tuning$criterion_weight),
                                            diag_obj = diag_obj,
                                            changepoint_lag = changepoint_lag)
  }
  if (do_boot && !is.null(ci_pipe$bootstrap)) {
    rep_row_boot <- assemble_replication_row(rep_id, scenario_name, seed, data_obj, fit, ci_pipe$bootstrap,
                                            tune_info = list(best_score = fit_suite$full$best_score,
                                                             grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec,
                                                             grid_size = nrow(fit_suite$full$grid_ordered),
                                                             criterion_weight = local_tuning$criterion_weight),
                                            diag_obj = diag_obj,
                                            changepoint_lag = changepoint_lag)
  }

  rows_df <- do.call(rbind, Filter(Negate(is.null), list(rep_row_wald, rep_row_boot)))
  rows_df$total_rep_elapsed_sec <- proc.time()[3] - t_all0

  model_comp <- do.call(rbind, list(
    model_comparison_row(rep_id, scenario_name, seed, "shared_full", data_obj, fit_suite$full$best_fit,
                         tuning_criterion = local_tuning$tuning_criterion,
                         selection_score = fit_suite$full$best_score,
                         grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec,
                         grid_size = nrow(fit_suite$full$grid_ordered),
                         criterion_weight = local_tuning$criterion_weight,
                         changepoint_lag = changepoint_lag),
    model_comparison_row(rep_id, scenario_name, seed, "fusion_only", data_obj, fit_suite$fusion_only$best_fit,
                         tuning_criterion = local_tuning$tuning_criterion,
                         selection_score = fit_suite$fusion_only$best_score,
                         grid_total_elapsed_sec = fit_suite$fusion_only$total_elapsed_sec,
                         grid_size = nrow(fit_suite$fusion_only$grid_ordered),
                         criterion_weight = local_tuning$criterion_weight,
                         changepoint_lag = changepoint_lag),
    model_comparison_row(rep_id, scenario_name, seed, "unpenalized", data_obj, fit_suite$unpenalized,
                         tuning_criterion = "none", selection_score = NA_real_,
                         grid_total_elapsed_sec = fit_suite$unpenalized$elapsed_sec,
                         grid_size = 1, criterion_weight = 0,
                         changepoint_lag = changepoint_lag)
  ))

  tuning_rows <- rbind(
    cbind(data.frame(model = "shared_full", scenario = scenario_name, tuning_strength = local_tuning$tuning_strength,
                     tuning_criterion = local_tuning$tuning_criterion, criterion_weight = local_tuning$criterion_weight, stringsAsFactors = FALSE),
          fit_suite$full$best_grid_row),
    cbind(data.frame(model = "fusion_only", scenario = scenario_name, tuning_strength = local_tuning$tuning_strength,
                     tuning_criterion = local_tuning$tuning_criterion, criterion_weight = local_tuning$criterion_weight, stringsAsFactors = FALSE),
          fit_suite$fusion_only$best_grid_row),
    data.frame(model = "unpenalized", scenario = scenario_name, tuning_strength = "none", tuning_criterion = "none",
               criterion_weight = 0, tau1 = 0, tau2 = 0, stringsAsFactors = FALSE)
  )

  tuning_reports <- rbind(
    transform(fit_suite$full$grid_report, model = "shared_full", scenario = scenario_name),
    transform(fit_suite$fusion_only$grid_report, model = "fusion_only", scenario = scenario_name)
  )

  list(rows = rows_df,
       model_comparison = model_comp,
       data = data_obj,
       fit = fit,
       ci = ci_primary,
       ci_wald = ci_pipe$wald,
       ci_bootstrap = ci_pipe$bootstrap,
       diagnostics = diag_obj,
       tuning = tuning_rows,
       tuning_report = tuning_reports,
       fusion_refit = fusion_refit,
       scenario_name = scenario_name,
       comparison_fits = list(shared_full = fit_suite$full$best_fit,
                              fusion_only = fit_suite$fusion_only$best_fit,
                              unpenalized = fit_suite$unpenalized))
}

runtime_diagnostics_by_scenario <- function(rep_df, n_jobs, n_scenarios, R_per_scenario, n_cores, total_wall_sec) {
  grp <- split(rep_df, interaction(rep_df$scenario, rep_df$ci_method, drop = TRUE))
  rows <- lapply(names(grp), function(key) {
    d <- grp[[key]]
    data.frame(scenario = d$scenario[1], ci_method = d$ci_method[1],
               n_jobs = nrow(d), n_scenarios = n_scenarios, R_per_scenario = R_per_scenario,
               n_cores = n_cores, total_wall_sec = total_wall_sec,
               mean_total_rep_elapsed_sec = mean(d$total_rep_elapsed_sec),
               median_total_rep_elapsed_sec = stats::median(d$total_rep_elapsed_sec),
               mean_grid_size = mean(d$grid_size),
               mean_fit_elapsed_sec = mean(d$fit_elapsed_sec),
               mean_grid_total_elapsed_sec = mean(d$grid_total_elapsed_sec),
               mean_em_iter = mean(d$em_iter),
               mean_avg_admm_iter_1 = mean(d$avg_admm_iter_1),
               mean_avg_admm_iter_2 = mean(d$avg_admm_iter_2),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

plot_publication_suite <- function(rep_list, scenario_name, outdir) {
  # Build coefficient matrices for each model
  models <- c("shared_full","fusion_only")
  beta1_true <- rep_list[[1]]$data$beta1_true
  beta2_true <- rep_list[[1]]$data$beta2_true

  # For plotting, we use the grouped refit coefficients (post-selection de-shrinking)
  # for the two penalized approaches.
  beta1_mats <- list(
    shared_full = do.call(rbind, lapply(rep_list, function(x) x$ci$beta1_refit)),
    fusion_only = do.call(rbind, lapply(rep_list, function(x) x$fusion_refit$beta1_refit))
  )
  beta2_mats <- list(
    shared_full = do.call(rbind, lapply(rep_list, function(x) x$ci$beta2_refit)),
    fusion_only = do.call(rbind, lapply(rep_list, function(x) x$fusion_refit$beta2_refit))
  )

  # Single-model plots
  for (m in models) {
    plot_ordered_profile(beta1_true, beta1_mats[[m]],
                         file.path(outdir, paste0("beta1_profile_", scenario_name, "_", m, ".pdf")),
                         scenario_name, block_name = expression(beta^{(1)}))
    plot_ordered_profile(beta2_true, beta2_mats[[m]],
                         file.path(outdir, paste0("beta2_profile_", scenario_name, "_", m, ".pdf")),
                         scenario_name, block_name = expression(beta^{(2)}))
  }

  for (m in models) {
    plot_changepoint_frequency(beta1_mats[[m]],
                               file.path(outdir, paste0("changepoint_frequency_beta1_", scenario_name, "_", m, ".pdf")),
                               scenario_name)
    plot_changepoint_frequency(beta2_mats[[m]],
                               file.path(outdir, paste0("changepoint_frequency_beta2_", scenario_name, "_", m, ".pdf")),
                               scenario_name)
  }

  # Overlay comparison plots
  plot_ordered_profile_compare_models(beta1_true, beta1_mats,
                                      file.path(outdir, paste0("beta1_profile_compare_", scenario_name, ".pdf")),
                                      scenario_name, component_label = expression(beta^{(1)}))
  plot_ordered_profile_compare_models(beta2_true, beta2_mats,
                                      file.path(outdir, paste0("beta2_profile_compare_", scenario_name, ".pdf")),
                                      scenario_name, component_label = expression(beta^{(2)}))
  plot_changepoint_frequency_compare_models(beta1_mats,
                                            file.path(outdir, paste0("changepoint_frequency_beta1_compare_", scenario_name, ".pdf")),
                                            scenario_name)
  plot_changepoint_frequency_compare_models(beta2_mats,
                                            file.path(outdir, paste0("changepoint_frequency_beta2_compare_", scenario_name, ".pdf")),
                                            scenario_name)

  plot_calibration_summary(rep_list[[1]]$diagnostics, file.path(outdir, paste0("diagnostics_summary_", scenario_name, ".pdf")), scenario_name)
}

summarize_ci_comparison <- function(rep_df) {
  # Summary of CI behaviour by scenario and ci_method
  keep <- c("beta1_cov_rate","beta2_cov_rate","beta1_ci_mean_length","beta2_ci_mean_length")
  keys <- interaction(rep_df$scenario, rep_df$ci_method, drop = TRUE)
  parts <- split(rep_df, keys)
  out <- lapply(parts, function(df) {
    rows <- lapply(keep, function(k) {
      st <- summary_stats_table(df[[k]])
      data.frame(metric = k, t(st), stringsAsFactors = FALSE)
    })
    d0 <- do.call(rbind, rows)
    d0$scenario <- df$scenario[1]
    d0$ci_method <- df$ci_method[1]
    d0
  })
  do.call(rbind, out)
}

run_parallel_simulation <- function(scenarios = c("easy","hard_mod","hard"), R_rep = 100L,
                                    n_cores = max(1L, parallel::detectCores() - 1L),
                                    base_seed = 123, outdir = "output",
                                    save_full_objects = TRUE,
                                    scenario_tuning_plan = NULL,
                                    tuning_strength = "moderate", tuning_criterion = "bic_hybrid",
                                    criterion_weight = 0.15,
                                    fit_control = list(em_maxit = 180L, em_tol = 1e-5),
                                    admm_control = list(max_admm = 600L, tol_abs = 1e-4, tol_rel = 1e-4, rho = 1.0, alpha_relax = 1.6, newton_steps = 3L),
                                    ci_conf_level = 0.95,
                                    ci_pipeline = c("wald_then_bootstrap", "wald", "bootstrap"),
                                    wald_type = c("louis", "naive"),
                                    bootstrap_B = 200L,
                                    bootstrap_progress = FALSE,
                                    changepoint_lag = 0L,
                                    simulate_args = list(),
                                    penalize_intercept = FALSE,
                                    intercept_col = 1L,
                                    source_dir = "R") {
  t0 <- proc.time()[3]
  ensure_dir(outdir)

  ci_pipeline <- match.arg(ci_pipeline)
  wald_type <- match.arg(wald_type)

  scenarios <- unique(as.character(scenarios))
  if (is.null(scenario_tuning_plan)) {
    scenario_tuning_plan <- default_scenario_tuning_plan(scenarios, tuning_strength, tuning_criterion, criterion_weight)
  }

  job_table <- do.call(rbind, lapply(scenarios, function(sc) data.frame(replicate = seq_len(R_rep), scenario = sc, stringsAsFactors = FALSE)))
  job_table$seed <- base_seed + seq_len(nrow(job_table))

  progress_message("Launching total_jobs =", nrow(job_table), "(R_per_scenario =", R_rep, ") across", length(scenarios), "scenarios with", n_cores, "cores")
  progress_message("Scenario-specific tuning plan:")
  print(scenario_tuning_plan)
  progress_message("CI pipeline:", ci_pipeline, "| wald_type:", wald_type, "| bootstrap_B:", bootstrap_B)

  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  master_wd <- getwd()
  # IMPORTANT: workers must source *this* file too, otherwise helper functions (e.g. make_penalty_components)
  # referenced by exported functions will be missing on the nodes.
  files_to_source <- file.path(normalizePath(source_dir), c("utils.R","skellam_core.R","penalty_utils.R","admm_fused_poisson.R",
                                                            "em_skellam_double_fused.R","refit_ci.R","simulate_data.R",
                                                            "metrics_eval.R","model_diagnostics.R","parallel_simulation.R"))
  parallel::clusterExport(cl, varlist = c("files_to_source","master_wd"), envir = environment())
  parallel::clusterEvalQ(cl, { setwd(master_wd); for (f in files_to_source) source(f); NULL })

  parallel::clusterExport(cl, varlist = c("single_replication_run","resolve_scenario_tuning","scenario_tuning_plan",
                                          "tuning_strength","tuning_criterion","criterion_weight","fit_control",
                                          "admm_control","ci_conf_level","ci_pipeline","wald_type","bootstrap_B","bootstrap_progress",
                                          "changepoint_lag","simulate_args","job_table","fit_model_suite_single",
                                          "coerce_unpenalized_double_fit","fit_unpenalized_full_double",
                                          "penalize_intercept","intercept_col",
                                          # helper used inside fit_model_suite_single
                                          "make_penalty_components"), envir = environment())

  results <- parallel::parLapplyLB(cl, seq_len(nrow(job_table)), function(i) {
    jb <- job_table[i, ]
    single_replication_run(rep_id = jb$replicate, scenario_name = as.character(jb$scenario), seed = jb$seed,
                           scenario_tuning_plan = scenario_tuning_plan,
                           tuning_strength = tuning_strength,
                           tuning_criterion = tuning_criterion,
                           criterion_weight = criterion_weight,
                           fit_control = fit_control,
                           admm_control = admm_control,
                           ci_conf_level = ci_conf_level,
                           ci_pipeline = ci_pipeline,
                           wald_type = wald_type,
                           bootstrap_B = bootstrap_B,
                           bootstrap_progress = bootstrap_progress,
                           changepoint_lag = changepoint_lag,
                           simulate_args = simulate_args,
                           penalize_intercept = penalize_intercept,
                           intercept_col = intercept_col)
  })

  rep_df <- do.call(rbind, lapply(results, function(x) x$rows))
  comp_df <- do.call(rbind, lapply(results, function(x) x$model_comparison))
  comp_df <- add_model_comparison_deltas(comp_df)
  tuning_df <- do.call(rbind, lapply(results, function(x) x$tuning))
  tuning_report_df <- do.call(rbind, lapply(results, function(x) x$tuning_report))

  # Summaries (per scenario x ci_method)

  # Plot suite uses primary CI stored in each replication object
  rep_by_scenario <- split(results, vapply(results, function(x) x$scenario_name, character(1)))
  for (sc in names(rep_by_scenario)) plot_publication_suite(rep_by_scenario[[sc]], sc, outdir)

  design_df <- do.call(rbind, lapply(scenarios, function(sc) simulation_design_summary(sc, seed = base_seed, p_beta_override = simulate_args[[sc]] %||% NULL)))
  runtime_diag <- runtime_diagnostics_by_scenario(rep_df, nrow(job_table), length(scenarios), R_rep, n_cores, proc.time()[3] - t0)
  runtime_workload <- summarize_runtime_workload(rep_df)

  # Save combined and method-specific replication metrics
  write_csv_safe(rep_df, file.path(outdir, "replication_metrics.csv"), row.names = FALSE)
  write_csv_safe(subset(rep_df, ci_method == "wald"), file.path(outdir, "replication_metrics_wald.csv"), row.names = FALSE)
  write_csv_safe(subset(rep_df, ci_method == "bootstrap"), file.path(outdir, "replication_metrics_bootstrap.csv"), row.names = FALSE)

  write_csv_safe(comp_df, file.path(outdir, "replication_model_comparison.csv"), row.names = FALSE)
  write_csv_safe(runtime_diag, file.path(outdir, "runtime_diagnostics.csv"), row.names = FALSE)
  write_csv_safe(runtime_workload, file.path(outdir, "summary_runtime_workload.csv"), row.names = FALSE)
  write_csv_safe(scenario_tuning_plan, file.path(outdir, "scenario_tuning_plan.csv"), row.names = FALSE)
  write_csv_safe(design_df, file.path(outdir, "simulation_design_summary.csv"), row.names = FALSE)
  write_csv_safe(tuning_df, file.path(outdir, "summary_tuning_by_scenario.csv"), row.names = FALSE)
  write_csv_safe(tuning_report_df, file.path(outdir, "full_grid_search_report.csv"), row.names = FALSE)

  comp_summary <- summarize_model_comparison(comp_df)
  write_csv_safe(comp_summary, file.path(outdir, "summary_model_comparison.csv"), row.names = FALSE)

  # Per-scenario model-comparison summaries
  if (nrow(comp_summary)) {
    for (sc in unique(comp_summary$scenario)) {
      sc_df <- comp_summary[comp_summary$scenario == sc, , drop = FALSE]
      write_csv_safe(sc_df, file.path(outdir, paste0("summary_model_comparison_", sc, ".csv")), row.names = FALSE)
      write_csv_safe(paper_model_comparison_subset(sc_df), file.path(outdir, paste0("summary_model_comparison_paper_", sc, ".csv")), row.names = FALSE)
    }
  }

  # Per-scenario x CI-method summaries
  summary_files <- character(0)
  for (sc in scenarios) {
    for (m in unique(rep_df$ci_method)) {
      dfm <- rep_df[rep_df$scenario == sc & rep_df$ci_method == m, , drop = FALSE]
      if (!nrow(dfm)) next
      sm <- summarize_metrics_by_scenario(dfm)[[sc]]
      # summarize_metrics_by_scenario expects split by scenario; keep same interface by setting scenario
      # (it uses split(rep_df, rep_df$scenario)
      # so we call it on dfm with just that scenario)
      write_csv_safe(sm, file.path(outdir, paste0("summary_", sc, "_", m, ".csv")), row.names = FALSE)
      write_csv_safe(paper_metric_subset(sm), file.path(outdir, paste0("summary_paper_metrics_", sc, "_", m, ".csv")), row.names = FALSE)
      summary_files <- c(summary_files,
                         file.path(outdir, paste0("summary_", sc, "_", m, ".csv")),
                         file.path(outdir, paste0("summary_paper_metrics_", sc, "_", m, ".csv")))
    }
  }

  # CI-comparison summary
  ci_comp <- summarize_ci_comparison(rep_df)
  write_csv_safe(ci_comp, file.path(outdir, "summary_ci_comparison.csv"), row.names = FALSE)

  # Publication-ready LaTeX tables for model comparison and performance (model-based)
  write_publication_tables_all(comp_df, outdir, scenarios = scenarios)

  if (save_full_objects) {
    save_rds_safe(results, file.path(outdir, "all_replications.rds"))
    save_rds_safe(rep_by_scenario, file.path(outdir, "replications_by_scenario.rds"))
    save_rds_safe(job_table, file.path(outdir, "job_table.rds"))
    save_rds_safe(comp_summary, file.path(outdir, "model_comparison_summaries.rds"))
    save_rds_safe(scenario_tuning_plan, file.path(outdir, "scenario_tuning_plan.rds"))
  }

  progress_message("Simulation completed. Results saved in", outdir)
  progress_message("Total wall-clock seconds:", round(proc.time()[3] - t0, 2), "| Mean per-row total seconds:", round(mean(rep_df$total_rep_elapsed_sec), 2))

  list(replications = rep_df,
       model_comparison = comp_df,
       model_comparison_summary = comp_summary,
       tuning = tuning_df,
       ci_comparison = ci_comp,
       summary_files = summary_files)
}
