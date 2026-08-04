#!/usr/bin/env Rscript

source("R/utils.R")
source("R/skellam_core.R")
source("R/penalty_utils.R")
source("R/admm_fused_poisson.R")
source("R/em_skellam_double_fused.R")
source("R/refit_ci.R")
source("R/simulate_data.R")
source("R/metrics_eval.R")
source("R/model_diagnostics.R")
source("R/parallel_simulation.R")

args <- commandArgs(trailingOnly = TRUE)
cli <- parse_args_simple(args)

mode <- as.character(cli$mode %||% "simulate")
scenario <- as.character(cli$scenario %||% "all")

# Replications
R_rep <- if (is.null(cli$R)) 100L else as_int_str(cli$R, 100L)
cores <- as_int_str(cli$cores, max(1L, parallel::detectCores() - 1L))
seed <- as_int_str(cli$seed, 123L)
outdir <- as.character(cli$outdir %||% file.path("output", paste0("run_", timestamp_string())))

# Tuning
tuning_strength <- as.character(cli$tuning_strength %||% "moderate")
tuning_criterion <- as.character(cli$tuning_criterion %||% "bic_hybrid")
criterion_weight <- as_num_str(cli$criterion_weight, 0.15)

# EM / ADMM
em_maxit <- as_int_str(cli$em_maxit, 180L)
em_tol <- as_num_str(cli$em_tol, 1e-5)
admm_max <- as_int_str(cli$admm_max, 600L)
admm_rho <- as_num_str(cli$admm_rho, 1.0)
admm_alpha <- as_num_str(cli$admm_alpha, 1.6)
admm_tol <- as_num_str(cli$admm_tol, 1e-4)
admm_adaptive_rho <- as_logical_str(cli$admm_adaptive_rho, TRUE)
admm_rho_update_every <- as_int_str(cli$admm_rho_update_every, 10L)
mono_tol_abs <- as_num_str(cli$mono_tol_abs, 1e-5)

# Inference pipeline
ci_pipeline <- tolower(as_char_str(cli$ci_pipeline, "wald_then_bootstrap"))
wald_type <- tolower(as_char_str(cli$wald_type, "louis"))
bootstrap_B <- as_int_str(cli$bootstrap_B, 200L)
bootstrap_progress <- as_logical_str(cli$bootstrap_progress, FALSE)

# Change-point matching tolerance for CP precision/recall
changepoint_lag <- as_int_str(cli$changepoint_lag, 0L)

# Scenario-specific p
p_beta_easy <- if (is.null(cli$p_beta_easy)) NULL else as_int_str(cli$p_beta_easy, 20L)
p_beta_hard_mod <- if (is.null(cli$p_beta_hard_mod)) NULL else as_int_str(cli$p_beta_hard_mod, 30L)
p_beta_hard <- if (is.null(cli$p_beta_hard)) NULL else as_int_str(cli$p_beta_hard, 30L)
simulate_args <- list(easy = p_beta_easy, hard_mod = p_beta_hard_mod, hard = p_beta_hard)

fit_control <- list(em_maxit = em_maxit, em_tol = em_tol)
admm_control <- list(max_admm = admm_max, tol_abs = admm_tol, tol_rel = admm_tol,
                     rho = admm_rho, alpha_relax = admm_alpha,
                     adaptive_rho = admm_adaptive_rho, rho_update_every = admm_rho_update_every,
                     newton_steps = 3L, mono_tol_abs = mono_tol_abs)

resolve_scenarios_cli <- function(s) {
  s <- tolower(as.character(s))
  switch(s,
         easy = "easy",
         hard_mod = "hard_mod",
         hard = "hard",
         main = c("easy","hard_mod"),
         paper = c("easy","hard_mod","hard"),
         both = c("easy","hard_mod"),
         all = c("easy","hard_mod","hard"),
         stop("Unknown scenario. Use easy, hard_mod, hard, main, paper or all."))
}

ensure_dir(outdir)
progress_message("Mode:", mode, "| outdir:", outdir)
progress_message("CI pipeline:", ci_pipeline, "| wald_type:", wald_type, "| bootstrap_B:", bootstrap_B)

if (mode == "simulate") {
  scenarios <- resolve_scenarios_cli(scenario)
  scenario_tuning_plan_df <- default_scenario_tuning_plan(scenarios, tuning_strength, tuning_criterion, criterion_weight)
  scenario_tuning_plan_df <- override_scenario_tuning_plan(scenario_tuning_plan_df, cli)

  progress_message("Global fallback tuning:", tuning_strength, "|", tuning_criterion, "| criterion_weight =", round(criterion_weight, 3))
  progress_message("Scenario-specific tuning plan (effective):")
  print(scenario_tuning_plan_df)

  save_rds_safe(list(cli = cli, scenario_tuning_plan = scenario_tuning_plan_df,
                     fit_control = fit_control, admm_control = admm_control,
                     ci_pipeline = ci_pipeline, wald_type = wald_type, bootstrap_B = bootstrap_B,
                     changepoint_lag = changepoint_lag,
                     simulate_args = simulate_args), file.path(outdir, "run_config.rds"))
  write_csv_safe(scenario_tuning_plan_df, file.path(outdir, "scenario_tuning_plan_cli_effective.csv"), row.names = FALSE)

  ans <- run_parallel_simulation(scenarios = scenarios, R_rep = R_rep, n_cores = cores, base_seed = seed,
                                 outdir = outdir, save_full_objects = TRUE,
                                 scenario_tuning_plan = scenario_tuning_plan_df,
                                 tuning_strength = tuning_strength, tuning_criterion = tuning_criterion,
                                 criterion_weight = criterion_weight,
                                 fit_control = fit_control, admm_control = admm_control,
                                 ci_pipeline = ci_pipeline, wald_type = wald_type,
                                 bootstrap_B = bootstrap_B,
                                 bootstrap_progress = bootstrap_progress,
                                 changepoint_lag = changepoint_lag,
                                 simulate_args = simulate_args)
  progress_message("Done.")
  print(ans$summary_files)
} else if (mode == "fit_once") {
  sc_req <- tolower(scenario)
  sc <- if (sc_req %in% c("main","both","all","paper")) "easy" else sc_req
  if (!sc %in% c("easy","hard_mod","hard")) stop("fit_once requires scenario in {easy, hard_mod, hard}.")

  sc_plan_df <- default_scenario_tuning_plan(sc, tuning_strength, tuning_criterion, criterion_weight)
  sc_plan_df <- override_scenario_tuning_plan(sc_plan_df, cli)
  sc_tuning <- as_scenario_tuning_plan_list(sc_plan_df)[[sc]]

  data_obj <- simulate_skellam_dataset(scenario = sc, seed = seed, p_beta_override = simulate_args[[sc]] %||% NULL)
  fit_suite <- fit_model_suite_single(data_obj, sc, sc_tuning, fit_control, admm_control)
  fit <- fit_suite$full$best_fit

  run_boot <- (ci_pipeline %in% c("bootstrap","wald_then_bootstrap"))
  ci_pipe <- refit_grouped_double_ci_pipeline(y = data_obj$y, W = data_obj$W,
                                              beta1_hat_pen = fit$beta1, beta2_hat_pen = fit$beta2,
                                              o1 = data_obj$o1, o2 = data_obj$o2,
                                              wald_type = wald_type,
                                              bootstrap_B = bootstrap_B,
                                              bootstrap_seed = seed + 100000L,
                                              bootstrap_progress = bootstrap_progress,
                                              run_bootstrap = run_boot)

  ci_wald <- ci_pipe$wald
  ci_boot <- ci_pipe$bootstrap

  fusion_refit <- refit_grouped_double_core(y = data_obj$y, W = data_obj$W,
                                            beta1_hat_pen = fit_suite$fusion_only$best_fit$beta1,
                                            beta2_hat_pen = fit_suite$fusion_only$best_fit$beta2,
                                            o1 = data_obj$o1, o2 = data_obj$o2)

  diag_obj <- fit_diagnostics_skellam_double(y = data_obj$y, fit = fit, data_obj = data_obj)

  rep_row_wald <- assemble_replication_row(1L, sc, seed, data_obj, fit, ci_wald,
                                          tune_info = list(best_score = fit_suite$full$best_score,
                                                           grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec,
                                                           grid_size = nrow(fit_suite$full$grid_ordered),
                                                           criterion_weight = sc_tuning$criterion_weight),
                                          diag_obj = diag_obj,
                                          changepoint_lag = changepoint_lag)

  rep_row_boot <- NULL
  if (!is.null(ci_boot)) {
    rep_row_boot <- assemble_replication_row(1L, sc, seed, data_obj, fit, ci_boot,
                                            tune_info = list(best_score = fit_suite$full$best_score,
                                                             grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec,
                                                             grid_size = nrow(fit_suite$full$grid_ordered),
                                                             criterion_weight = sc_tuning$criterion_weight),
                                            diag_obj = diag_obj,
                                            changepoint_lag = changepoint_lag)
  }

  comp_tab <- add_model_comparison_deltas(do.call(rbind, list(
    model_comparison_row(1L, sc, seed, "shared_full", data_obj, fit_suite$full$best_fit,
                         tuning_criterion = sc_tuning$tuning_criterion, selection_score = fit_suite$full$best_score,
                         grid_total_elapsed_sec = fit_suite$full$total_elapsed_sec, grid_size = nrow(fit_suite$full$grid_ordered),
                         criterion_weight = sc_tuning$criterion_weight, changepoint_lag = changepoint_lag),
    model_comparison_row(1L, sc, seed, "fusion_only", data_obj, fit_suite$fusion_only$best_fit,
                         tuning_criterion = sc_tuning$tuning_criterion, selection_score = fit_suite$fusion_only$best_score,
                         grid_total_elapsed_sec = fit_suite$fusion_only$total_elapsed_sec, grid_size = nrow(fit_suite$fusion_only$grid_ordered),
                         criterion_weight = sc_tuning$criterion_weight, changepoint_lag = changepoint_lag),
    model_comparison_row(1L, sc, seed, "unpenalized", data_obj, fit_suite$unpenalized,
                         tuning_criterion = "none", selection_score = NA_real_,
                         grid_total_elapsed_sec = fit_suite$unpenalized$elapsed_sec, grid_size = 1,
                         criterion_weight = 0, changepoint_lag = changepoint_lag)
  )))

  save_rds_safe(list(data = data_obj, fit_suite = fit_suite, fit = fit, ci_pipe = ci_pipe,
                     diagnostics = diag_obj, model_comparison = comp_tab, scenario_tuning_plan = sc_plan_df),
                file.path(outdir, "fit_once_result.rds"))

  write_csv_safe(comp_tab, file.path(outdir, "fit_once_model_comparison.csv"), row.names = FALSE)
  write_csv_safe(rep_row_wald, file.path(outdir, "fit_once_replication_metrics_wald.csv"), row.names = FALSE)
  if (!is.null(rep_row_boot)) write_csv_safe(rep_row_boot, file.path(outdir, "fit_once_replication_metrics_bootstrap.csv"), row.names = FALSE)

  # Plots: use grouped refit coefficients (post-selection de-shrinking)
  plot_ordered_profile(data_obj$beta1_true, matrix(ci_wald$beta1_refit, nrow = 1), file.path(outdir, "fit_once_beta1_profile_shared_full.pdf"), sc)
  plot_ordered_profile(data_obj$beta2_true, matrix(ci_wald$beta2_refit, nrow = 1), file.path(outdir, "fit_once_beta2_profile_shared_full.pdf"), sc)
  plot_ordered_profile(data_obj$beta1_true, matrix(fusion_refit$beta1_refit, nrow = 1), file.path(outdir, "fit_once_beta1_profile_fusion_only.pdf"), sc)
  plot_ordered_profile(data_obj$beta2_true, matrix(fusion_refit$beta2_refit, nrow = 1), file.path(outdir, "fit_once_beta2_profile_fusion_only.pdf"), sc)

  plot_ordered_profile_compare_models(data_obj$beta1_true,
                                      list(shared_full = matrix(ci_wald$beta1_refit, nrow = 1),
                                           fusion_only = matrix(fusion_refit$beta1_refit, nrow = 1)),
                                      file.path(outdir, "fit_once_beta1_profile_compare_penalized.pdf"),
                                      sc, component_label = expression(beta^{(1)}))
  plot_ordered_profile_compare_models(data_obj$beta2_true,
                                      list(shared_full = matrix(ci_wald$beta2_refit, nrow = 1),
                                           fusion_only = matrix(fusion_refit$beta2_refit, nrow = 1)),
                                      file.path(outdir, "fit_once_beta2_profile_compare_penalized.pdf"),
                                      sc, component_label = expression(beta^{(2)}))

  progress_message("Single-fit outputs saved in", outdir)
} else stop("Unknown mode. Supported: simulate, fit_once")

