
# Residual, calibration, plotting, and runtime diagnostics

skellam_residuals <- function(y, lambda, mu) {
  mean_hat <- lambda - mu
  var_hat <- lambda + mu
  raw <- y - mean_hat
  pearson <- raw / sqrt(pmax(var_hat, 1e-8))
  list(mean_hat = mean_hat, var_hat = var_hat, raw = raw, pearson = pearson)
}

calibration_table_by_bins <- function(y, mean_hat, var_hat, p0_hat, G = 10L) {
  ord <- order(mean_hat)
  bins <- cut(seq_along(y), breaks = G, labels = FALSE)
  tmp <- data.frame(y = y[ord], mean_hat = mean_hat[ord], var_hat = var_hat[ord], p0_hat = p0_hat[ord], bin = bins)
  out <- aggregate(tmp[, c("y","mean_hat","var_hat","p0_hat")], by = list(bin = tmp$bin), FUN = mean)
  names(out) <- c("bin","mean_obs","mean_pred","var_pred","zero_pred")
  zero_obs <- tapply(as.numeric(tmp$y == 0), tmp$bin, mean)
  out$zero_obs <- as.numeric(zero_obs)
  out
}

fit_diagnostics_skellam_double <- function(y, fit, data_obj = NULL, calibration_bins = 10L) {
  lambda <- fit$lambda_hat; mu <- fit$mu_hat
  res <- skellam_residuals(y, lambda, mu)
  p0 <- skellam_zero_prob(lambda, mu)
  pear <- res$pearson
  q <- stats::quantile(pear, probs = c(0.01,0.05,0.95,0.99), na.rm = TRUE, names = FALSE)
  out <- list(
    residuals = list(raw = res$raw, pearson = pear),
    fitted = list(lambda = lambda, mu = mu, mean = res$mean_hat, var = res$var_hat, p0 = p0),
    residual_summary = data.frame(
      metric = c("raw_mean","raw_sd","pearson_mean","pearson_sd","pearson_q01","pearson_q05","pearson_q95","pearson_q99","pearson_abs_gt2","pearson_abs_gt3"),
      value = c(mean(res$raw), stats::sd(res$raw), mean(pear), stats::sd(pear), q[1], q[2], q[3], q[4], mean(abs(pear) > 2), mean(abs(pear) > 3))
    ),
    calibration = calibration_table_by_bins(y, res$mean_hat, res$var_hat, p0_hat = p0, G = calibration_bins),
    zero_check = data.frame(observed_zero_rate = mean(y == 0), mean_pred_zero_rate = mean(p0))
  )
  cal <- out$calibration
  out$calibration_summary <- data.frame(
    mean_calib_mae = mean(abs(cal$mean_obs - cal$mean_pred)),
    zero_calib_mae = mean(abs(cal$zero_obs - cal$zero_pred))
  )
  out
}

plot_ordered_profile <- function(beta_true, beta_rep, file, scenario_name,
                                 block_name = expression(beta^{(1)}),
                                 probs_band = c(0.10, 0.90),
                                 n_spaghetti = NULL, seed = 123,
                                 xlab = expression(j), ylab = "Coefficient") {
  idx <- seq_along(beta_true)
  beta_med <- apply(beta_rep, 2, median, na.rm = TRUE)
  beta_lo <- apply(beta_rep, 2, quantile, probs = probs_band[1], na.rm = TRUE)
  beta_hi <- apply(beta_rep, 2, quantile, probs = probs_band[2], na.rm = TRUE)
  ylim <- range(c(beta_true, beta_rep), na.rm = TRUE)
  R <- nrow(beta_rep)
  pdf(file, width = 9, height = 5.5)
  op0 <- par(no.readonly = TRUE)
  on.exit({par(op0); dev.off()}, add = TRUE)
  par(mar = c(5,5,4,8))
  main_txt <- paste0("Scenario: ", scenario_name, " — ")
  main_txt <- paste0(main_txt, "profile (median and ", round(100*probs_band[1]), "–", round(100*probs_band[2]), "% band; R=", R, ")")
  plot(idx, beta_true, type = "n", xaxt = "n", xlab = "", ylab = ylab,
       main = main_txt, ylim = ylim)
  # Use clean integer ticks to avoid clutter in dense scenarios
  at <- idx
  if (length(idx) > 25) at <- unique(c(1, seq(5, max(idx)-5, by = 5), max(idx)))
  axis(1, at = at, labels = at)
  mtext(xlab, side = 1, line = 2.5)
  polygon(c(idx, rev(idx)), c(beta_lo, rev(beta_hi)), col = gray(0.85), border = NA)
  if (!is.null(n_spaghetti) && n_spaghetti > 0) {
    set.seed(seed)
    R <- nrow(beta_rep); take <- seq_len(min(R, n_spaghetti)); if (R > n_spaghetti) take <- sample(seq_len(R), n_spaghetti)
    for (r in take) lines(idx, beta_rep[r, ], col = gray(0.75), lwd = 1)
  }
  lines(idx, beta_med, lwd = 2, lty = 2)
  lines(idx, beta_true, lwd = 2)
  # Put legend outside the plotting region to avoid covering trajectories.
  op <- par(xpd = NA)
  legend("topright", inset = c(-0.20, 0),
         legend = c("True", "Median", paste0(round(100*probs_band[1]), "–", round(100*probs_band[2]), "% band")),
         lty = c(1,2,NA), lwd = c(2,2,NA), pch = c(NA,NA,15), pt.cex = c(NA,NA,2),
         col = c("black","black",gray(0.85)), bty = "n")
  par(op)
  invisible(NULL)
}


plot_ordered_profile_compare_models <- function(beta_true, beta_rep_list, file, scenario_name,
                                                component_label = expression(beta),
                                                probs_band = c(0.10, 0.90)) {
  # beta_rep_list: named list of matrices (R x p), e.g. list(shared_full=..., fusion_only=..., unpenalized=...)
  idx <- seq_along(beta_true)
  meds <- lapply(beta_rep_list, function(M) apply(M, 2, median, na.rm = TRUE))
  qlos <- lapply(beta_rep_list, function(M) apply(M, 2, quantile, probs = probs_band[1], na.rm = TRUE, names = FALSE))
  qhis <- lapply(beta_rep_list, function(M) apply(M, 2, quantile, probs = probs_band[2], na.rm = TRUE, names = FALSE))
  ylim <- range(c(beta_true, unlist(qlos), unlist(qhis)), na.rm = TRUE)
  R <- nrow(beta_rep_list[[1]])
  pdf(file, width = 9, height = 5.5)
  op0 <- par(no.readonly = TRUE)
  on.exit({par(op0); dev.off()}, add = TRUE)
  par(mar = c(5,5,4,8))
  main_txt <- paste0("Scenario: ", scenario_name, " — model comparison (median; band ",
                     round(100*probs_band[1]), "–", round(100*probs_band[2]), "%; R=", R, ")")
  plot(idx, beta_true, type = "l", lwd = 3, lty = 1, xaxt = "n",
       xlab = "", ylab = "Coefficient", main = main_txt,
       ylim = ylim)
  at <- idx
  if (length(idx) > 25) at <- unique(c(1, seq(5, max(idx)-5, by = 5), max(idx)))
  axis(1, at = at, labels = at)
  mtext(expression(j), side = 1, line = 2.5)
  # Add (q10,q90) band + median for each model (default palette is grayscale).
  ltys <- c(shared_full = 2, fusion_only = 3)
  cols <- c(shared_full = "black", fusion_only = "gray40")
  fills <- c(shared_full = grDevices::adjustcolor("gray75", alpha.f = 0.45),
             fusion_only = grDevices::adjustcolor("gray88", alpha.f = 0.45))
  for (nm in names(meds)) {
    polygon(c(idx, rev(idx)), c(qlos[[nm]], rev(qhis[[nm]])), col = (fills[[nm]] %||% grDevices::adjustcolor("gray85", 0.4)), border = NA)
    lines(idx, meds[[nm]], lwd = 2, lty = (ltys[[nm]] %||% 2), col = (cols[[nm]] %||% "gray50"))
  }
  op <- par(xpd = NA)
  legend("topright", inset = c(-0.24, 0),
         legend = c("True", names(meds)),
         lty = c(1, vapply(names(meds), function(nm) (ltys[[nm]] %||% 2), numeric(1))),
         lwd = c(3, rep(2, length(meds))),
         col = c("black", vapply(names(meds), function(nm) (cols[[nm]] %||% "gray50"), character(1))),
         bty = "n")
  par(op)
  invisible(NULL)
}

plot_changepoint_frequency_compare_models <- function(beta_rep_list, file, scenario_name, tol = 1e-4) {
  # beta_rep_list: named list of matrices
  freqs <- lapply(beta_rep_list, function(M) change_point_frequency_from_beta_mat(M, tol = tol))
  idx <- seq_along(freqs[[1]])
  pdf(file, width = 8.5, height = 4.5)
  op0 <- par(no.readonly = TRUE)
  on.exit({par(op0); dev.off()}, add = TRUE)
  par(mar = c(4.5,4.5,3.5,7))
  plot(idx, freqs[[1]], type = "n", xlab = "Boundary j -> j+1", ylab = "Selection frequency",
       main = paste("Change-point frequency (models) -", scenario_name), ylim = c(0, 1))
  ltys <- c(shared_full = 2, fusion_only = 3)
  for (nm in names(freqs)) {
    lt <- ltys[[nm]] %||% 2
    lines(idx, freqs[[nm]], lwd = 2, lty = lt)
  }
  abline(h = c(0.25, 0.50, 0.75), lty = 3, col = gray(0.7))
  op <- par(xpd = NA)
  legend("topright", inset = c(-0.22, 0), legend = names(freqs),
         lty = vapply(names(freqs), function(nm) (ltys[[nm]] %||% 2), numeric(1)),
         lwd = rep(2, length(freqs)), bty = "n")
  par(op)
  invisible(NULL)
}

plot_changepoint_frequency <- function(beta_rep, file, scenario_name, block_label = expression(beta^{(1)}), tol = 1e-4) {
  freq <- change_point_frequency_from_beta_mat(beta_rep, tol = tol)
  idx <- seq_along(freq)
  pdf(file, width = 8, height = 4.5)
  plot(idx, freq, type = "h", lwd = 3, xlab = "Boundary j -> j+1", ylab = "Selection frequency",
       main = paste("Change-point frequency -", scenario_name), ylim = c(0, 1))
  points(idx, freq, pch = 16)
  abline(h = c(0.25, 0.50, 0.75), lty = 3, col = gray(0.7))
  dev.off()
}

plot_calibration_summary <- function(diag_obj, file, scenario_name) {
  cal <- diag_obj$calibration
  pdf(file, width = 9, height = 4.5)
  op <- par(no.readonly = TRUE); on.exit({par(op); dev.off()}, add = TRUE)
  par(mfrow = c(1,2))
  plot(cal$mean_pred, cal$mean_obs, pch = 19, xlab = "Binned predicted mean", ylab = "Binned observed mean",
       main = paste("Mean calibration -", scenario_name))
  abline(0,1,lty=2)
  plot(cal$zero_pred, cal$zero_obs, pch = 19, xlab = "Predicted Pr(Y=0)", ylab = "Observed zero rate",
       main = paste("Zero-rate calibration -", scenario_name))
  abline(0,1,lty=2)
}

summarize_runtime_workload <- function(rep_df) {
  cols <- c("fit_elapsed_sec","grid_total_elapsed_sec","grid_size","em_iter","avg_admm_iter_1","avg_admm_iter_2")
  out <- data.frame(metric = character(), mean = numeric(), median = numeric(), q90 = numeric(), stringsAsFactors = FALSE)
  for (cn in cols[cols %in% names(rep_df)]) {
    x <- rep_df[[cn]]; x <- x[is.finite(x)]
    if (!length(x)) next
    out <- rbind(out, data.frame(metric = cn, mean = mean(x), median = stats::median(x), q90 = as.numeric(stats::quantile(x, 0.9))))
  }
  out
}
