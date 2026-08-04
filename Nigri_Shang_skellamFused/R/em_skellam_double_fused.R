# Symmetric Skellam regression with two penalized ordered coefficient blocks
# Same ordered predictor basis W enters both latent intensities.

poisson_irls_unpenalized <- function(X, y, offset = NULL, beta_init = NULL,
                                     maxit = 100L, tol = 1e-8, ridge = 1e-8) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(offset)) offset <- rep(0, n)
  beta <- beta_init %||% rep(0, p)
  conv <- FALSE
  for (it in seq_len(maxit)) {
    eta <- as.vector(offset + X %*% beta)
    mu <- exp(eta)
    grad <- as.vector(crossprod(X, y - mu))
    H <- crossprod(X, X * mu) + diag(ridge, p)
    step <- tryCatch(solve(H, grad), error = function(e) safe_solve(H, grad, ridge = 1e-6))
    step_size <- 1
    ll0 <- sum(y * eta - mu)
    accepted <- FALSE
    for (ls in 1:20) {
      bnew <- beta + step_size * step
      eta_new <- as.vector(offset + X %*% bnew)
      mu_new <- exp(eta_new)
      ll1 <- sum(y * eta_new - mu_new)
      if (is.finite(ll1) && ll1 >= ll0 + 1e-4 * step_size * sum(grad * step)) {
        beta <- bnew; accepted <- TRUE; break
      }
      step_size <- step_size / 2
    }
    if (!accepted) beta <- beta + 0.1 * step
    if (vec_norm2(step_size * step) < tol * (1 + vec_norm2(beta))) { conv <- TRUE; break }
  }
  eta <- as.vector(offset + X %*% beta)
  mu <- exp(eta)
  cov <- tryCatch(solve(crossprod(X, X * mu) + diag(ridge, p)),
                  error = function(e) safe_solve(crossprod(X, X * mu), ridge = 1e-6))
  list(coef = beta, mu = mu, eta = eta, converged = conv, niter = it, vcov = cov)
}

skellam_double_penalized_objective <- function(y, W, beta1, beta2, o1 = NULL, o2 = NULL,
                                               tau1 = 0, tau2 = 0,
                                               D, l1_weights = NULL) {
  n <- length(y)
  if (is.null(o1)) o1 <- rep(0, n)
  if (is.null(o2)) o2 <- rep(0, n)
  lambda <- exp(as.vector(o1 + W %*% beta1))
  mu <- exp(as.vector(o2 + W %*% beta2))
  ll <- skellam_loglik(y, lambda, mu)
  pen1 <- penalty_value_fused(beta1, tau1, tau2, D, l1_weights)
  pen2 <- penalty_value_fused(beta2, tau1, tau2, D, l1_weights)
  list(objective = ll - pen1 - pen2, loglik = ll, penalty1 = pen1, penalty2 = pen2,
       penalty_total = pen1 + pen2, lambda = lambda, mu = mu)
}

fit_skellam_double_fused_em <- function(y, W, o1 = NULL, o2 = NULL,
                                        tau1 = 0, tau2 = 0,
                                        D = NULL, l1_weights = NULL,
                                        beta1_init = NULL, beta2_init = NULL,
                                        admm_state1_init = NULL, admm_state2_init = NULL,
                                        em_maxit = 200L, em_tol = 1e-6,
                                        admm_control = list(), verbose = FALSE) {
  time_start <- proc.time()[3]
  n <- length(y); p <- ncol(W)
  if (is.null(o1)) o1 <- rep(0, n)
  if (is.null(o2)) o2 <- rep(0, n)
  if (is.null(D)) D <- make_diff_matrix(p)$D
  if (is.null(l1_weights)) l1_weights <- rep(1, p)

  beta1 <- beta1_init %||% rep(0, p)
  beta2 <- beta2_init %||% rep(0, p)
  if (all(beta1 == 0)) beta1 <- poisson_irls_unpenalized(W, pmax(y, 0) + 0.1, offset = o1)$coef
  if (all(beta2 == 0)) beta2 <- poisson_irls_unpenalized(W, pmax(-y, 0) + 0.1, offset = o2)$coef

  ctrl <- modifyList(list(
    rho = 1.0, max_admm = 300L, newton_steps = 3L, max_newton_line = 20L,
    tol_abs = 1e-4, tol_rel = 1e-4, ridge_hess = 1e-8, adaptive_rho = TRUE,
    rho_update_every = 10L, rho_mu = 10, rho_tau_inc = 2, rho_tau_dec = 2,
    verbose = FALSE, mono_tol_abs = 1e-5
  ), admm_control)

  admm_state1 <- admm_state1_init
  admm_state2 <- admm_state2_init
  trace <- data.frame(iter = integer(), objective = numeric(), loglik = numeric(), penalty_total = numeric(),
                      delta_beta1 = numeric(), delta_beta2 = numeric(),
                      admm_iter1 = integer(), admm_iter2 = integer(),
                      admm_conv1 = integer(), admm_conv2 = integer(),
                      em_elapsed = numeric(), stringsAsFactors = FALSE)

  conv <- FALSE
  for (it in seq_len(em_maxit)) {
    iter_t0 <- proc.time()[3]
    lambda <- exp(as.vector(o1 + W %*% beta1))
    mu <- exp(as.vector(o2 + W %*% beta2))
    estep <- skellam_estep_pseudocounts(y, lambda, mu)
    a_t <- estep$a; b_t <- estep$b

    beta1_old <- beta1; beta2_old <- beta2

    fit1 <- admm_fused_poisson(W, a_t, offset = o1, beta_init = beta1, D = D,
                               tau1 = tau1, tau2 = tau2, l1_weights = l1_weights,
                               rho = ctrl$rho, alpha_relax = (ctrl$alpha_relax %||% 1.6), max_admm = ctrl$max_admm, newton_steps = ctrl$newton_steps,
                               max_newton_line = ctrl$max_newton_line, tol_abs = ctrl$tol_abs,
                               tol_rel = ctrl$tol_rel, ridge_hess = ctrl$ridge_hess,
                               adaptive_rho = ctrl$adaptive_rho, rho_update_every = ctrl$rho_update_every,
                               rho_mu = ctrl$rho_mu, rho_tau_inc = ctrl$rho_tau_inc, rho_tau_dec = ctrl$rho_tau_dec,
                               verbose = ctrl$verbose, state_init = admm_state1)
    beta1 <- fit1$beta
    admm_state1 <- fit1[c("beta","z","v","u","s","rho")]

    fit2 <- admm_fused_poisson(W, b_t, offset = o2, beta_init = beta2, D = D,
                               tau1 = tau1, tau2 = tau2, l1_weights = l1_weights,
                               rho = ctrl$rho, alpha_relax = (ctrl$alpha_relax %||% 1.6), max_admm = ctrl$max_admm, newton_steps = ctrl$newton_steps,
                               max_newton_line = ctrl$max_newton_line, tol_abs = ctrl$tol_abs,
                               tol_rel = ctrl$tol_rel, ridge_hess = ctrl$ridge_hess,
                               adaptive_rho = ctrl$adaptive_rho, rho_update_every = ctrl$rho_update_every,
                               rho_mu = ctrl$rho_mu, rho_tau_inc = ctrl$rho_tau_inc, rho_tau_dec = ctrl$rho_tau_dec,
                               verbose = ctrl$verbose, state_init = admm_state2)
    beta2 <- fit2$beta
    admm_state2 <- fit2[c("beta","z","v","u","s","rho")]

    obj <- skellam_double_penalized_objective(y, W, beta1, beta2, o1, o2, tau1, tau2, D, l1_weights)
    d1 <- vec_norm2(beta1 - beta1_old) / (1 + vec_norm2(beta1_old))
    d2 <- vec_norm2(beta2 - beta2_old) / (1 + vec_norm2(beta2_old))
    trace <- rbind(trace, data.frame(
      iter = it, objective = obj$objective, loglik = obj$loglik, penalty_total = obj$penalty_total,
      delta_beta1 = d1, delta_beta2 = d2,
      admm_iter1 = fit1$niter, admm_iter2 = fit2$niter,
      admm_conv1 = as.integer(isTRUE(fit1$converged)), admm_conv2 = as.integer(isTRUE(fit2$converged)),
      em_elapsed = proc.time()[3] - iter_t0
    ))
    if (verbose) {
      message(sprintf("EM iter=%d obj=%.6f ll=%.6f d1=%.3e d2=%.3e admm=(%d,%d)",
                      it, obj$objective, obj$loglik, d1, d2, fit1$niter, fit2$niter))
    }
    if (max(d1, d2) < em_tol) { conv <- TRUE; break }
  }

  final <- skellam_double_penalized_objective(y, W, beta1, beta2, o1, o2, tau1, tau2, D, l1_weights)
  es_final <- skellam_estep_pseudocounts(y, final$lambda, final$mu)
  grad1 <- as.vector(crossprod(W, es_final$a - final$lambda))
  grad2 <- as.vector(crossprod(W, es_final$b - final$mu))

  if (nrow(trace) >= 2L) {
    obj_diff <- diff(trace$objective)
    mono_tol_abs <- ctrl$mono_tol_abs %||% 1e-5
    mono_viol <- sum(obj_diff < -abs(mono_tol_abs))
    mono_max_drop <- if (any(obj_diff < 0)) abs(min(obj_diff)) else 0
    mono_total_drop <- sum(abs(obj_diff[obj_diff < -abs(mono_tol_abs)]))
  } else {
    mono_viol <- 0L; mono_max_drop <- 0; mono_total_drop <- 0
  }

  list(beta1 = beta1, beta2 = beta2,
       lambda_hat = final$lambda, mu_hat = final$mu,
       objective = final$objective, loglik = final$loglik,
       penalty1 = final$penalty1, penalty2 = final$penalty2, penalty_total = final$penalty_total,
       tau1 = tau1, tau2 = tau2,
       D = D, l1_weights = l1_weights,
       em_converged = conv, em_iter = it, trace = trace,
       admm_state1 = admm_state1, admm_state2 = admm_state2,
       estep_last = es_final,
       elapsed_sec = proc.time()[3] - time_start,
       em_monotonicity_violations = mono_viol,
       em_monotonicity_max_drop = mono_max_drop,
       em_monotonicity_total_drop = mono_total_drop,
       surrogate_gradients = list(
         grad_beta1_sur_maxabs = max(abs(grad1)), grad_beta2_sur_maxabs = max(abs(grad2)),
         grad_beta1_sur_l2 = vec_norm2(grad1), grad_beta2_sur_l2 = vec_norm2(grad2)
       ))
}

fit_skellam_double_grid <- function(y, W, o1 = NULL, o2 = NULL, grid,
                                    D = NULL, l1_weights = NULL,
                                    criterion = c("bic_hybrid", "bic", "aic"),
                                    criterion_weight = 0.15,
                                    em_control = list(), admm_control = list(),
                                    verbose = FALSE) {
  criterion <- match.arg(criterion)
  t0 <- proc.time()[3]
  n <- length(y); p <- ncol(W)
  if (is.null(D)) D <- make_diff_matrix(p)$D
  if (is.null(l1_weights)) l1_weights <- rep(1, p)
  if (!all(c("tau1","tau2") %in% names(grid))) stop("grid must contain tau1 and tau2")

  grid_ord <- grid[order(grid$tau1 + grid$tau2, grid$tau1, grid$tau2), , drop = FALSE]
  best_score <- Inf; best_fit <- NULL; best_row <- NULL; best_df_eff <- Inf; best_loglik <- -Inf
  beta1_ws <- rep(0, p); beta2_ws <- rep(0, p)
  admm_state1 <- NULL; admm_state2 <- NULL
  report <- vector("list", nrow(grid_ord))

  for (g in seq_len(nrow(grid_ord))) {
    gr <- grid_ord[g, ]
    fit <- fit_skellam_double_fused_em(y = y, W = W, o1 = o1, o2 = o2,
                                       tau1 = gr$tau1, tau2 = gr$tau2,
                                       D = D, l1_weights = l1_weights,
                                       beta1_init = beta1_ws, beta2_init = beta2_ws,
                                       admm_state1_init = admm_state1, admm_state2_init = admm_state2,
                                       em_maxit = em_control$em_maxit %||% 180L,
                                       em_tol = em_control$em_tol %||% 1e-5,
                                       admm_control = admm_control,
                                       verbose = FALSE)
    beta1_ws <- fit$beta1; beta2_ws <- fit$beta2
    admm_state1 <- fit$admm_state1; admm_state2 <- fit$admm_state2

    groups1 <- count_fused_blocks(fit$beta1)
    groups2 <- count_fused_blocks(fit$beta2)
    df_eff <- groups1 + groups2
    if (criterion == "bic") score <- -2 * fit$loglik + log(n) * df_eff
    else if (criterion == "aic") score <- -2 * fit$loglik + 2 * df_eff
    else score <- (-2 * fit$loglik + log(n) * df_eff) + criterion_weight * (groups1 + groups2)

    report[[g]] <- data.frame(index = g, tau1 = gr$tau1, tau2 = gr$tau2,
                              score = score, loglik = fit$loglik, objective = fit$objective,
                              groups1 = groups1, groups2 = groups2, em_iter = fit$em_iter,
                              fit_elapsed_sec = fit$elapsed_sec, stringsAsFactors = FALSE)
    # Selection with tie-breaking: prefer smaller effective df (fewer fused blocks) when scores are essentially equal.
    eps_score <- 1e-8
    if (is.finite(score)) {
      if (score < best_score - eps_score) {
        best_score <- score; best_fit <- fit; best_row <- gr; best_df_eff <- df_eff; best_loglik <- fit$loglik
      } else if (abs(score - best_score) <= eps_score) {
        if (df_eff < best_df_eff) {
          best_score <- score; best_fit <- fit; best_row <- gr; best_df_eff <- df_eff; best_loglik <- fit$loglik
        } else if (df_eff == best_df_eff && fit$loglik > best_loglik) {
          best_score <- score; best_fit <- fit; best_row <- gr; best_df_eff <- df_eff; best_loglik <- fit$loglik
        }
      }
    }
  }
  grid_report <- do.call(rbind, report)
  list(best_fit = best_fit, best_score = best_score, best_grid_row = best_row,
       grid_report = grid_report, grid_ordered = grid_ord,
       total_elapsed_sec = proc.time()[3] - t0)
}
