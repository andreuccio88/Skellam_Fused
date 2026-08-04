# Grouped post-fusion refit and uncertainty intervals for beta1 and beta2
# CI methods:
#  - Wald (naive Poisson information or Louis-type observed information)
#  - Conditional parametric bootstrap after grouped refit

fit_skellam_double_unpenalized_em <- function(y, W1, W2, o1 = NULL, o2 = NULL,
                                              beta1_init = NULL, beta2_init = NULL,
                                              em_maxit = 200L, em_tol = 1e-7) {
  n <- length(y)
  if (is.null(o1)) o1 <- rep(0, n)
  if (is.null(o2)) o2 <- rep(0, n)
  p1 <- ncol(W1); p2 <- ncol(W2)
  beta1 <- beta1_init %||% rep(0, p1)
  beta2 <- beta2_init %||% rep(0, p2)
  if (all(beta1 == 0)) beta1 <- poisson_irls_unpenalized(W1, pmax(y, 0) + 0.1, offset = o1)$coef
  if (all(beta2 == 0)) beta2 <- poisson_irls_unpenalized(W2, pmax(-y, 0) + 0.1, offset = o2)$coef
  conv <- FALSE
  trace <- data.frame(iter = integer(), loglik = numeric(), db1 = numeric(), db2 = numeric(), stringsAsFactors = FALSE)
  for (it in seq_len(em_maxit)) {
    lambda <- exp(as.vector(o1 + W1 %*% beta1))
    mu <- exp(as.vector(o2 + W2 %*% beta2))
    es <- skellam_estep_pseudocounts(y, lambda, mu)
    beta1_old <- beta1; beta2_old <- beta2
    beta1 <- poisson_irls_unpenalized(W1, es$a, offset = o1, beta_init = beta1)$coef
    beta2 <- poisson_irls_unpenalized(W2, es$b, offset = o2, beta_init = beta2)$coef
    ll <- skellam_loglik(y, exp(as.vector(o1 + W1 %*% beta1)), exp(as.vector(o2 + W2 %*% beta2)))
    d1 <- vec_norm2(beta1 - beta1_old) / (1 + vec_norm2(beta1_old))
    d2 <- vec_norm2(beta2 - beta2_old) / (1 + vec_norm2(beta2_old))
    trace <- rbind(trace, data.frame(iter = it, loglik = ll, db1 = d1, db2 = d2))
    if (max(d1, d2) < em_tol) { conv <- TRUE; break }
  }
  lambda <- exp(as.vector(o1 + W1 %*% beta1))
  mu <- exp(as.vector(o2 + W2 %*% beta2))

  # Naive (complete-data) information matrices (Poisson blocks)
  H1 <- crossprod(W1, W1 * lambda)
  H2 <- crossprod(W2, W2 * mu)
  cov1 <- tryCatch(solve(H1 + diag(1e-8, ncol(W1))), error = function(e) safe_solve(H1, ridge = 1e-6))
  cov2 <- tryCatch(solve(H2 + diag(1e-8, ncol(W2))), error = function(e) safe_solve(H2, ridge = 1e-6))

  list(beta1 = beta1, beta2 = beta2, lambda_hat = lambda, mu_hat = mu,
       cov1 = cov1, cov2 = cov2,
       qr_rank_W1 = qr(W1)$rank, qr_rank_W2 = qr(W2)$rank,
       full_rank_W1 = (qr(W1)$rank == ncol(W1)), full_rank_W2 = (qr(W2)$rank == ncol(W2)),
       trace = trace, em_iter = it, em_converged = conv)
}

louis_covariance_alpha <- function(y, W1g, W2g, lambda_hat, mu_hat, ridge = 1e-8) {
  # Louis-type observed information under EM latent representation:
  # I_obs = -E[H_c|Y] - Cov(S_c|Y).
  # Here the complete-data Hessian has block-diagonal Poisson form,
  # while the missing information term introduces (i) reduced marginal info
  # and (ii) cross-block dependence due to Cov(A,B|Y).

  mom <- skellam_conditional_varK(y, lambda_hat, mu_hat)
  varK <- mom$varK

  # Information blocks
  w1 <- pmax(lambda_hat - varK, 1e-12)
  w2 <- pmax(mu_hat - varK, 1e-12)

  I11 <- crossprod(W1g, W1g * w1)
  I22 <- crossprod(W2g, W2g * w2)
  I12 <- -crossprod(W1g, W2g * varK)

  p1 <- ncol(W1g); p2 <- ncol(W2g)
  I <- matrix(0, nrow = p1 + p2, ncol = p1 + p2)
  I[1:p1, 1:p1] <- I11
  I[(p1 + 1):(p1 + p2), (p1 + 1):(p1 + p2)] <- I22
  I[1:p1, (p1 + 1):(p1 + p2)] <- I12
  I[(p1 + 1):(p1 + p2), 1:p1] <- t(I12)

  cov <- tryCatch(solve(I + diag(ridge, nrow(I))), error = function(e) safe_solve(I, ridge = 1e-6))
  list(cov_alpha = cov, varK = varK, I = I)
}

refit_grouped_double_core <- function(y, W, beta1_hat_pen, beta2_hat_pen,
                                      o1 = NULL, o2 = NULL,
                                      fuse_tol = 1e-4,
                                      compute_louis = TRUE) {
  grp1 <- detect_fused_groups(beta1_hat_pen, tol = fuse_tol)
  grp2 <- detect_fused_groups(beta2_hat_pen, tol = fuse_tol)
  G1 <- group_matrix_from_labels(grp1$labels)
  G2 <- group_matrix_from_labels(grp2$labels)
  W1g <- W %*% G1
  W2g <- W %*% G2
  alpha1_init <- as.vector(crossprod(G1, beta1_hat_pen) / pmax(colSums(G1), 1))
  alpha2_init <- as.vector(crossprod(G2, beta2_hat_pen) / pmax(colSums(G2), 1))

  fit_ref <- fit_skellam_double_unpenalized_em(y, W1g, W2g, o1 = o1, o2 = o2,
                                               beta1_init = alpha1_init, beta2_init = alpha2_init)
  beta1_ref <- as.vector(G1 %*% fit_ref$beta1)
  beta2_ref <- as.vector(G2 %*% fit_ref$beta2)

  # Naive covariance at beta-level (block-diagonal, complete-data information)
  cov_beta1_naive <- G1 %*% fit_ref$cov1 %*% t(G1)
  cov_beta2_naive <- G2 %*% fit_ref$cov2 %*% t(G2)

  cov_beta1_louis <- NULL
  cov_beta2_louis <- NULL
  cov_beta12_louis <- NULL
  varK <- NULL

  if (isTRUE(compute_louis)) {
    lc <- louis_covariance_alpha(y = y, W1g = W1g, W2g = W2g,
                                 lambda_hat = fit_ref$lambda_hat,
                                 mu_hat = fit_ref$mu_hat)
    cov_alpha <- lc$cov_alpha
    p1 <- ncol(W1g); p2 <- ncol(W2g)
    cov_a1 <- cov_alpha[1:p1, 1:p1, drop = FALSE]
    cov_a2 <- cov_alpha[(p1 + 1):(p1 + p2), (p1 + 1):(p1 + p2), drop = FALSE]
    cov_a12 <- cov_alpha[1:p1, (p1 + 1):(p1 + p2), drop = FALSE]

    cov_beta1_louis <- G1 %*% cov_a1 %*% t(G1)
    cov_beta2_louis <- G2 %*% cov_a2 %*% t(G2)
    cov_beta12_louis <- G1 %*% cov_a12 %*% t(G2)
    varK <- lc$varK
  }

  list(beta1_refit = beta1_ref, beta2_refit = beta2_ref,
       cov_beta1_naive = cov_beta1_naive, cov_beta2_naive = cov_beta2_naive,
       cov_beta1_louis = cov_beta1_louis, cov_beta2_louis = cov_beta2_louis,
       cov_beta12_louis = cov_beta12_louis,
       labels1 = grp1$labels, labels2 = grp2$labels,
       n_groups1 = grp1$n_groups, n_groups2 = grp2$n_groups,
       G1 = G1, G2 = G2, W1g = W1g, W2g = W2g,
       fit_ref = fit_ref, varK = varK)
}

wald_interval_bundle <- function(core_obj, conf_level = 0.95, max_ci_halfwidth = 50,
                                wald_type = c("louis", "naive")) {
  wald_type <- match.arg(wald_type)
  cov1 <- if (wald_type == "louis" && !is.null(core_obj$cov_beta1_louis)) core_obj$cov_beta1_louis else core_obj$cov_beta1_naive
  cov2 <- if (wald_type == "louis" && !is.null(core_obj$cov_beta2_louis)) core_obj$cov_beta2_louis else core_obj$cov_beta2_naive

  se1 <- sqrt(pmax(diag(cov1), 0))
  se2 <- sqrt(pmax(diag(cov2), 0))
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  ci1 <- cbind(lower = core_obj$beta1_refit - zcrit * se1, upper = core_obj$beta1_refit + zcrit * se1)
  ci2 <- cbind(lower = core_obj$beta2_refit - zcrit * se2, upper = core_obj$beta2_refit + zcrit * se2)
  hw1 <- (ci1[,2] - ci1[,1]) / 2; hw2 <- (ci2[,2] - ci2[,1]) / 2
  list(se_beta1 = se1, se_beta2 = se2,
       ci_beta1 = ci1, ci_beta2 = ci2,
       ci_ok_beta1 = is.finite(hw1) & (hw1 <= max_ci_halfwidth),
       ci_ok_beta2 = is.finite(hw2) & (hw2 <= max_ci_halfwidth),
       wald_type = wald_type)
}

bootstrap_interval_bundle <- function(y, core_obj, o1 = NULL, o2 = NULL,
                                      conf_level = 0.95, B = 200L,
                                      bootstrap_seed = NULL, progress = FALSE,
                                      max_ci_halfwidth = 50,
                                      wald_fallback_type = c("louis", "naive")) {
  wald_fallback_type <- match.arg(wald_fallback_type)
  n <- length(y)
  if (is.null(o1)) o1 <- rep(0, n)
  if (is.null(o2)) o2 <- rep(0, n)
  if (!is.null(bootstrap_seed)) set.seed(bootstrap_seed)
  W1g <- core_obj$W1g; W2g <- core_obj$W2g
  fit_ref <- core_obj$fit_ref
  p1 <- ncol(W1g); p2 <- ncol(W2g)
  boot_alpha1 <- matrix(NA_real_, nrow = B, ncol = p1)
  boot_alpha2 <- matrix(NA_real_, nrow = B, ncol = p2)

  for (b in seq_len(B)) {
    if (progress && (b %% max(1L, floor(B / 10L)) == 0L)) progress_message("Bootstrap replicate", b, "of", B)
    a_star <- stats::rpois(n, fit_ref$lambda_hat)
    b_star <- stats::rpois(n, fit_ref$mu_hat)
    y_star <- a_star - b_star
    fit_star <- tryCatch(
      fit_skellam_double_unpenalized_em(y_star, W1g, W2g, o1 = o1, o2 = o2,
                                        beta1_init = fit_ref$beta1, beta2_init = fit_ref$beta2,
                                        em_maxit = 120L, em_tol = 1e-6),
      error = function(e) NULL
    )
    if (!is.null(fit_star)) {
      boot_alpha1[b, ] <- fit_star$beta1
      boot_alpha2[b, ] <- fit_star$beta2
    }
  }

  keep1 <- complete.cases(boot_alpha1)
  keep2 <- complete.cases(boot_alpha2)
  boot_beta1 <- boot_alpha1[keep1, , drop = FALSE] %*% t(core_obj$G1)
  boot_beta2 <- boot_alpha2[keep2, , drop = FALSE] %*% t(core_obj$G2)

  alpha_lo <- (1 - conf_level) / 2
  alpha_hi <- 1 - alpha_lo

  if (nrow(boot_beta1) < 5L || nrow(boot_beta2) < 5L) {
    fallback <- wald_interval_bundle(core_obj, conf_level = conf_level,
                                    max_ci_halfwidth = max_ci_halfwidth,
                                    wald_type = wald_fallback_type)
    return(c(fallback,
             list(bootstrap_B_requested = B,
                  bootstrap_B_kept_beta1 = nrow(boot_beta1),
                  bootstrap_B_kept_beta2 = nrow(boot_beta2),
                  boot_beta1 = boot_beta1,
                  boot_beta2 = boot_beta2,
                  bootstrap_fallback_to_wald = TRUE)))
  }

  ci1 <- t(apply(boot_beta1, 2, stats::quantile, probs = c(alpha_lo, alpha_hi), na.rm = TRUE, names = FALSE))
  ci2 <- t(apply(boot_beta2, 2, stats::quantile, probs = c(alpha_lo, alpha_hi), na.rm = TRUE, names = FALSE))
  colnames(ci1) <- c("lower","upper"); colnames(ci2) <- c("lower","upper")
  hw1 <- (ci1[,2] - ci1[,1]) / 2; hw2 <- (ci2[,2] - ci2[,1]) / 2

  list(se_beta1 = apply(boot_beta1, 2, stats::sd, na.rm = TRUE),
       se_beta2 = apply(boot_beta2, 2, stats::sd, na.rm = TRUE),
       ci_beta1 = ci1, ci_beta2 = ci2,
       ci_ok_beta1 = is.finite(hw1) & (hw1 <= max_ci_halfwidth),
       ci_ok_beta2 = is.finite(hw2) & (hw2 <= max_ci_halfwidth),
       bootstrap_B_requested = B,
       bootstrap_B_kept_beta1 = nrow(boot_beta1),
       bootstrap_B_kept_beta2 = nrow(boot_beta2),
       boot_beta1 = boot_beta1,
       boot_beta2 = boot_beta2,
       bootstrap_fallback_to_wald = FALSE)
}

refit_grouped_double_ci <- function(y, W, beta1_hat_pen, beta2_hat_pen,
                                    o1 = NULL, o2 = NULL,
                                    fuse_tol = 1e-4, conf_level = 0.95,
                                    method = c("wald", "bootstrap"),
                                    wald_type = c("louis", "naive"),
                                    bootstrap_B = 200L,
                                    bootstrap_seed = NULL,
                                    bootstrap_progress = FALSE,
                                    max_ci_halfwidth = 50,
                                    core_obj = NULL) {
  method <- match.arg(method)
  wald_type <- match.arg(wald_type)

  core_obj <- core_obj %||% refit_grouped_double_core(y = y, W = W,
                                                      beta1_hat_pen = beta1_hat_pen,
                                                      beta2_hat_pen = beta2_hat_pen,
                                                      o1 = o1, o2 = o2,
                                                      fuse_tol = fuse_tol,
                                                      compute_louis = TRUE)

  if (method == "wald") {
    ci_obj <- wald_interval_bundle(core_obj, conf_level = conf_level,
                                   max_ci_halfwidth = max_ci_halfwidth,
                                   wald_type = wald_type)
    ci_obj$bootstrap_B_requested <- 0L
    ci_obj$bootstrap_B_kept_beta1 <- 0L
    ci_obj$bootstrap_B_kept_beta2 <- 0L
  } else {
    ci_obj <- bootstrap_interval_bundle(y = y, core_obj = core_obj, o1 = o1, o2 = o2,
                                        conf_level = conf_level, B = bootstrap_B,
                                        bootstrap_seed = bootstrap_seed,
                                        progress = bootstrap_progress,
                                        max_ci_halfwidth = max_ci_halfwidth,
                                        wald_fallback_type = wald_type)
  }

  c(list(beta1_refit = core_obj$beta1_refit, beta2_refit = core_obj$beta2_refit,
         labels1 = core_obj$labels1, labels2 = core_obj$labels2,
         n_groups1 = core_obj$n_groups1, n_groups2 = core_obj$n_groups2,
         fit_ref = core_obj$fit_ref,
         refit_rank_ok = isTRUE(core_obj$fit_ref$full_rank_W1) && isTRUE(core_obj$fit_ref$full_rank_W2),
         ci_method = method),
    ci_obj)
}

refit_grouped_double_ci_pipeline <- function(y, W, beta1_hat_pen, beta2_hat_pen,
                                             o1 = NULL, o2 = NULL,
                                             fuse_tol = 1e-4, conf_level = 0.95,
                                             wald_type = c("louis", "naive"),
                                             bootstrap_B = 200L,
                                             bootstrap_seed = NULL,
                                             bootstrap_progress = FALSE,
                                             max_ci_halfwidth = 50,
                                             run_bootstrap = TRUE) {
  wald_type <- match.arg(wald_type)
  core <- refit_grouped_double_core(y = y, W = W, beta1_hat_pen = beta1_hat_pen, beta2_hat_pen = beta2_hat_pen,
                                    o1 = o1, o2 = o2, fuse_tol = fuse_tol, compute_louis = TRUE)

  ci_wald <- refit_grouped_double_ci(y = y, W = W, beta1_hat_pen = beta1_hat_pen, beta2_hat_pen = beta2_hat_pen,
                                     o1 = o1, o2 = o2, fuse_tol = fuse_tol, conf_level = conf_level,
                                     method = "wald", wald_type = wald_type,
                                     bootstrap_B = bootstrap_B, bootstrap_seed = bootstrap_seed,
                                     bootstrap_progress = bootstrap_progress,
                                     max_ci_halfwidth = max_ci_halfwidth, core_obj = core)

  ci_boot <- NULL
  if (isTRUE(run_bootstrap)) {
    ci_boot <- refit_grouped_double_ci(y = y, W = W, beta1_hat_pen = beta1_hat_pen, beta2_hat_pen = beta2_hat_pen,
                                       o1 = o1, o2 = o2, fuse_tol = fuse_tol, conf_level = conf_level,
                                       method = "bootstrap", wald_type = wald_type,
                                       bootstrap_B = bootstrap_B, bootstrap_seed = bootstrap_seed,
                                       bootstrap_progress = bootstrap_progress,
                                       max_ci_halfwidth = max_ci_halfwidth, core_obj = core)
  }
  list(core = core, wald = ci_wald, bootstrap = ci_boot)
}
