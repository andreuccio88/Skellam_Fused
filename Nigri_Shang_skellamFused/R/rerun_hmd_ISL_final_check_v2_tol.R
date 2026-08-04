# rerun_hmd_ISL_final_check_v2_tol.R
# Final high-iteration check for the promising HMD real-data case:
#   ISL, 2010-2019, 5-year age bands, open age 100+
#
# Usage in R/RStudio:
#   source("rerun_hmd_ISL_final_check_v2_tol.R")
#   out_final <- rerun_hmd_ISL_final_check(
#     hmd_d = hmd_d,
#     project_zip = "skellam_fused_topjournal_R_v20_complete_wald_bootstrap.zip",
#     stable_script = "run_hmd_realdata_trials_STABLE_v4_tol.R",
#     out_dir = "hmd_ISL_final_check"
#   )

rerun_hmd_ISL_final_check <- function(hmd_d,
                                      project_zip = "skellam_fused_topjournal_R_v20_complete_wald_bootstrap.zip",
                                      stable_script = "run_hmd_realdata_trials_STABLE_v4_tol.R",
                                      out_dir = "hmd_ISL_final_check",
                                      country = "ISL",
                                      years = 2010:2019,
                                      age_width = 5L,
                                      open_age = 100L,
                                      grid_level = "realdata",
                                      criterion = "bic",
                                      em_maxit = 500L,
                                      em_tol = 2e-5,
                                      admm_maxit = 600L) {
  if (!file.exists(stable_script)) {
    stop("Cannot find stable_script = ", stable_script,
         "\nPut rerun_hmd_ISL_final_check_v2_tol.R and run_hmd_realdata_trials_STABLE_v3.R in the same folder, or pass the full path.")
  }

  source(stable_script)

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  message("Sourcing Skellam project...")
  project_used <- source_skellam_project_complete(project_zip)

  message("Fitting high-iteration single case...")
  case_obj <- fit_single_hmd_case(
    hmd_d = hmd_d,
    country = country,
    period_name = paste0(min(years), "_", max(years)),
    years = years,
    age_width = as.integer(age_width),
    open_age = as.integer(open_age),
    aggregate_years = FALSE,
    add_year = TRUE,
    grid_level = grid_level,
    criterion = criterion,
    em_maxit = as.integer(em_maxit),
    em_tol = em_tol,
    admm_maxit = as.integer(admm_maxit),
    verbose = FALSE
  )

  message("Running high-iteration model comparison...")
  cmp <- compare_models_for_case(
    case_obj,
    grid_level = grid_level,
    criterion = criterion,
    em_maxit = as.integer(em_maxit),
    em_tol = em_tol,
    admm_maxit = as.integer(admm_maxit),
    verbose = FALSE
  )

  # Save core outputs.
  data.table::fwrite(case_obj$summary, file.path(out_dir, "single_case_summary.csv"))
  data.table::fwrite(case_obj$fit_grid$grid_report, file.path(out_dir, "single_case_grid_report.csv"))
  data.table::fwrite(case_obj$age_profile, file.path(out_dir, "single_case_age_profile.csv"))
  data.table::fwrite(case_obj$fitted, file.path(out_dir, "single_case_fitted_values.csv"))

  data.table::fwrite(cmp$comparison, file.path(out_dir, "model_comparison.csv"))
  data.table::fwrite(cmp$profiles, file.path(out_dir, "age_profiles_all_models.csv"))
  data.table::fwrite(cmp$fitted, file.path(out_dir, "fitted_values_all_models.csv"))

  saveRDS(list(project_used = project_used, case = case_obj, comparison = cmp),
          file.path(out_dir, "final_check_full_result.rds"))

  # Save plots using plotting functions from v3.
  plot_age_profile(case_obj$age_profile, file.path(out_dir, "single_case_age_profile.pdf"))
  plot_observed_vs_predicted(case_obj$fitted, file.path(out_dir, "single_case_observed_vs_predicted.pdf"))
  plot_residuals_by_age(case_obj$fitted, file.path(out_dir, "single_case_residuals_by_age.pdf"))

  shared_full_fit <- cmp$model_fits$shared_full
  shared_full_outs <- make_fit_outputs(case_obj$case_data, case_obj$design, shared_full_fit$best_fit, model_name = "shared_full")
  data.table::fwrite(shared_full_outs$age_profile, file.path(out_dir, "final_shared_full_age_profile.csv"))
  data.table::fwrite(shared_full_outs$fitted, file.path(out_dir, "final_shared_full_fitted_values.csv"))
  plot_age_profile(shared_full_outs$age_profile, file.path(out_dir, "final_shared_full_age_profile.pdf"))
  plot_observed_vs_predicted(shared_full_outs$fitted, file.path(out_dir, "final_shared_full_observed_vs_predicted.pdf"))
  plot_residuals_by_age(shared_full_outs$fitted, file.path(out_dir, "final_shared_full_residuals_by_age.pdf"))

  message("Done. Results saved in: ", normalizePath(out_dir))

  invisible(list(
    project_used = project_used,
    case = case_obj,
    comparison = cmp,
    out_dir = normalizePath(out_dir)
  ))
}
