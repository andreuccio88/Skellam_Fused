# admm_fused_poisson.R
# ADMM solver for fused-lasso penalized Poisson regression block
# Objective: min_beta f(beta) + tau1 ||beta||_1 + tau2 ||D beta||_1
# where f(beta)=sum(exp(offset + X beta) - a * (offset + X beta))

poisson_block_objective <- function(beta, X, a, offset, tau1, tau2, D, l1_weights = NULL) {
  eta <- as.vector(offset + X %*% beta)
  lam <- exp(eta)
  f <- sum(lam - a * eta)
  if (is.null(l1_weights)) l1_weights <- rep(1, length(beta))
  pen <- tau1 * sum(l1_weights * abs(beta)) + tau2 * sum(abs(drop(D %*% beta)))
  list(value = f + pen, smooth = f, lambda = lam, eta = eta, penalty = pen)
}

admm_fused_poisson <- function(
  X, a, offset = NULL, beta_init = NULL, D,
  tau1 = 0, tau2 = 0,
  l1_weights = NULL,
  rho = 1.0,
  max_admm = 300L,
  newton_steps = 3L,
  max_newton_line = 20L,
  tol_abs = 1e-4,
  tol_rel = 1e-4,
  ridge_hess = 1e-8,
  adaptive_rho = TRUE,
  rho_update_every = 10L,
  rho_mu = 10,
  rho_tau_inc = 2,
  rho_tau_dec = 2,
  verbose = FALSE,
  state_init = NULL,
  # Over-relaxation parameter (Boyd et al., 2011). Values in [1,2) often help.
  alpha_relax = 1.6,
  ...
) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(offset)) offset <- rep(0, n)
  if (is.null(beta_init)) beta_init <- rep(0, p)
  if (is.null(l1_weights)) l1_weights <- rep(1, p)

  rho <- as.numeric(rho)
  if (!is.finite(rho) || rho <= 0) rho <- 1.0

  if (!is.null(state_init)) {
    beta <- state_init$beta %||% beta_init
    z <- state_init$z %||% beta
    v <- state_init$v %||% drop(D %*% beta)
    u <- state_init$u %||% rep(0, p)
    s <- state_init$s %||% rep(0, nrow(D))
    if (!is.null(state_init$rho) && is.finite(state_init$rho) && state_init$rho > 0) {
      rho <- state_init$rho
    }
  } else {
    beta <- beta_init
    z <- beta
    v <- drop(D %*% beta)
    u <- rep(0, p)
    s <- rep(0, nrow(D))
  }

  I_p <- diag(1, p)
  history <- data.frame(iter = integer(), obj = numeric(), r_norm = numeric(), d_norm = numeric(),
                        eps_pri = numeric(), eps_dual = numeric(), rho = numeric(),
                        stringsAsFactors = FALSE)

  smooth_aug_obj <- function(b, zcur, vcur, ucur, scur, rho_cur) {
    eta <- as.vector(offset + X %*% b)
    lam <- exp(eta)
    f <- sum(lam - a * eta)
    q1 <- 0.5 * rho_cur * sum((b - zcur + ucur)^2)
    Db <- drop(D %*% b)
    q2 <- 0.5 * rho_cur * sum((Db - vcur + scur)^2)
    f + q1 + q2
  }

  r_norm <- Inf; d_norm <- Inf; eps_pri <- Inf; eps_dual <- Inf
  for (k in seq_len(max_admm)) {
    z_old <- z
    v_old <- v

    # (i) beta-update: smooth convex problem solved by few Newton steps
    bcur <- beta
    for (ns in seq_len(newton_steps)) {
      eta <- as.vector(offset + X %*% bcur)
      lam <- exp(eta)
      Dbcur <- drop(D %*% bcur)
      grad <- as.vector(crossprod(X, lam - a)) +
        rho * (bcur - z + u) +
        rho * as.vector(crossprod(D, Dbcur - v + s))

      W <- lam
      H <- crossprod(X, X * W) + rho * (I_p + crossprod(D)) + diag(ridge_hess, p)

      step <- tryCatch(solve(H, -grad), error = function(e) safe_solve(H, -grad, ridge = 1e-6))
      if (max(abs(step)) < 1e-10) break

      obj0 <- smooth_aug_obj(bcur, z, v, u, s, rho)
      step_size <- 1
      accepted <- FALSE
      for (ls in seq_len(max_newton_line)) {
        bnew <- bcur + step_size * step
        obj1 <- smooth_aug_obj(bnew, z, v, u, s, rho)
        if (is.finite(obj1) && (obj1 <= obj0 + 1e-4 * step_size * sum(grad * step))) {
          accepted <- TRUE
          bcur <- bnew
          break
        }
        step_size <- step_size / 2
      }
      if (!accepted) {
        bcur <- bcur + 0.1 * step
      }
      if (vec_norm2(step_size * step) < 1e-8 * (1 + vec_norm2(bcur))) break
    }
    beta <- bcur

    # (ii) z-update
    Dbeta <- drop(D %*% beta)
    a_rel <- as.numeric(alpha_relax)
    if (!is.finite(a_rel)) a_rel <- 1.0
    a_rel <- max(1.0, min(a_rel, 1.9))
    beta_hat <- a_rel * beta + (1 - a_rel) * z_old
    Dbeta_hat <- a_rel * Dbeta + (1 - a_rel) * v_old

    # (ii) z-update (with over-relaxation)
    z <- soft_threshold(beta_hat + u, (tau1 * l1_weights) / rho)

    # (iii) v-update (with over-relaxation)
    v <- soft_threshold(Dbeta_hat + s, tau2 / rho)

    # (iv) dual updates
    u <- u + beta_hat - z
    s <- s + Dbeta_hat - v

    # residuals (scaled form)
    r_primal <- c(beta - z, Dbeta - v)
    d_dual <- rho * c(z - z_old, v - v_old)
    r_norm <- sqrt(sum(r_primal^2))
    d_norm <- sqrt(sum(d_dual^2))

    eps_pri <- sqrt(length(r_primal)) * tol_abs +
      tol_rel * max(vec_norm2(c(beta, Dbeta)), vec_norm2(c(z, v)))
    eps_dual <- sqrt(length(d_dual)) * tol_abs +
      tol_rel * rho * vec_norm2(c(u, s))

    if (verbose && (k %% 10 == 0 || k == 1)) {
      obj_now <- poisson_block_objective(beta, X, a, offset, tau1, tau2, D, l1_weights = l1_weights)$value
      message(sprintf("ADMM iter=%d obj=%.4f r=%.3e d=%.3e rho=%.3g", k, obj_now, r_norm, d_norm, rho))
    }

    if (k %% 5 == 0 || k == 1 || k == max_admm) {
      obj_now <- poisson_block_objective(beta, X, a, offset, tau1, tau2, D, l1_weights = l1_weights)$value
      history <- rbind(history, data.frame(iter = k, obj = obj_now, r_norm = r_norm, d_norm = d_norm,
                                           eps_pri = eps_pri, eps_dual = eps_dual, rho = rho))
    }

    if (r_norm <= eps_pri && d_norm <= eps_dual) break

    # Adaptive rho update (Boyd et al.-style heuristic in scaled ADMM)
    if (isTRUE(adaptive_rho) && (k %% max(1L, as.integer(rho_update_every)) == 0L)) {
      if (is.finite(r_norm) && is.finite(d_norm) && r_norm > rho_mu * d_norm) {
        rho_old <- rho
        rho <- rho * rho_tau_inc
        u <- u * (rho_old / rho)
        s <- s * (rho_old / rho)
      } else if (is.finite(r_norm) && is.finite(d_norm) && d_norm > rho_mu * r_norm) {
        rho_old <- rho
        rho <- rho / rho_tau_dec
        rho <- max(rho, 1e-8)
        u <- u * (rho_old / rho)
        s <- s * (rho_old / rho)
      }
    }
  }

  final_obj <- poisson_block_objective(beta, X, a, offset, tau1, tau2, D, l1_weights = l1_weights)
  list(
    beta = beta,
    z = z,
    v = v,
    u = u,
    s = s,
    rho = rho,
    converged = (r_norm <= eps_pri && d_norm <= eps_dual),
    niter = k,
    history = history,
    r_norm = r_norm,
    d_norm = d_norm,
    eps_pri = eps_pri,
    eps_dual = eps_dual,
    objective = final_obj$value,
    smooth_objective = final_obj$smooth,
    penalty_value = final_obj$penalty,
    lambda_hat = final_obj$lambda
  )
}
