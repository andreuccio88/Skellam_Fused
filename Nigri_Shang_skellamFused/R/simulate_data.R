# Data-generating mechanisms for symmetric double-fused Skellam regression
# Same ordered predictor basis W enters both latent intensities.

make_ordered_group_design <- function(group_id, p) {
  n <- length(group_id)
  W <- matrix(0, nrow = n, ncol = p)
  W[cbind(seq_len(n), group_id)] <- 1
  W
}

true_group_labels_from_beta <- function(beta, tol = 1e-12) {
  if (length(beta) <= 1L) return(rep(1L, length(beta)))
  lbl <- integer(length(beta)); lbl[1] <- 1L
  for (j in 2:length(beta)) lbl[j] <- lbl[j - 1L] + as.integer(abs(beta[j] - beta[j - 1L]) > tol)
  lbl
}

resize_ordered_profile <- function(beta_base, p_target) {
  p_base <- length(beta_base)
  if (p_target == p_base) return(beta_base)
  if (p_target <= 0L) stop("p_target must be positive")
  x_old <- seq_len(p_base)
  x_new <- seq(1, p_base, length.out = p_target)
  as.numeric(stats::approx(x = x_old, y = beta_base, xout = x_new, method = "constant", rule = 2, f = 0)$y)
}

scenario_easy <- function(n = 2200L, p_groups = 20L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  g <- sample(seq_len(p_groups), size = n, replace = TRUE)
  W <- make_ordered_group_design(g, p_groups)
  beta1_base <- c(rep(0.55, 5), rep(0.15, 5), rep(-0.20, 5), rep(0.35, 5))
  beta2_base <- c(rep(0.10, 5), rep(-0.05, 5), rep(0.25, 5), rep(-0.15, 5))
  beta1_true <- resize_ordered_profile(beta1_base, p_groups)
  beta2_true <- resize_ordered_profile(beta2_base, p_groups)
  lambda_true <- exp(as.vector(W %*% beta1_true))
  mu_true <- exp(as.vector(W %*% beta2_true))
  y <- stats::rpois(n, lambda_true) - stats::rpois(n, mu_true)
  list(
    y = y, W = W, o1 = rep(0, n), o2 = rep(0, n),
    beta1_true = beta1_true, beta2_true = beta2_true,
    lambda_true = lambda_true, mu_true = mu_true,
    meta = list(scenario = "easy", n_obs = n, p_beta = p_groups,
                true_group_labels_beta1 = true_group_labels_from_beta(beta1_true),
                true_group_labels_beta2 = true_group_labels_from_beta(beta2_true),
                beta1_true_groups = count_fused_blocks(beta1_true),
                beta2_true_groups = count_fused_blocks(beta2_true))
  )
}

scenario_hard_mod <- function(n = 2200L, p_groups = 30L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  probs <- rep(1, p_groups)
  hot <- round(seq(3, p_groups - 1L, length.out = min(6L, max(2L, p_groups %/% 5L))))
  cold <- round(seq(5, p_groups - 2L, length.out = min(5L, max(2L, p_groups %/% 6L))))
  probs[unique(hot)] <- 1.8
  probs[unique(cold)] <- 0.7
  probs <- probs / sum(probs)
  g <- sample(seq_len(p_groups), size = n, replace = TRUE, prob = probs)
  W <- make_ordered_group_design(g, p_groups)
  beta1_base <- c(0.55,0.40,0.40,0.20,0.05,0.05,-0.10,-0.10,0.18,0.18,0.32,0.10,
                  -0.05,-0.05,-0.22,-0.22,0.08,0.22,0.22,0.02,0.02,-0.12,0.16,0.16,
                  0.30,0.05,-0.08,-0.08,0.12,0.28)
  beta2_base <- c(0.20,0.05,0.05,-0.10,-0.18,-0.02,0.12,0.12,0.28,0.10,-0.04,-0.04,
                  0.08,0.22,0.22,0.00,-0.15,-0.15,0.06,0.18,0.18,-0.05,-0.20,0.02,
                  0.14,0.14,0.30,0.08,-0.02,-0.18)
  beta1_true <- resize_ordered_profile(beta1_base, p_groups)
  beta2_true <- resize_ordered_profile(beta2_base, p_groups)
  lambda_true <- exp(as.vector(W %*% beta1_true))
  mu_true <- exp(as.vector(W %*% beta2_true))
  y <- stats::rpois(n, lambda_true) - stats::rpois(n, mu_true)
  list(
    y = y, W = W, o1 = rep(0, n), o2 = rep(0, n),
    beta1_true = beta1_true, beta2_true = beta2_true,
    lambda_true = lambda_true, mu_true = mu_true,
    meta = list(scenario = "hard_mod", n_obs = n, p_beta = p_groups,
                true_group_labels_beta1 = true_group_labels_from_beta(beta1_true),
                true_group_labels_beta2 = true_group_labels_from_beta(beta2_true),
                beta1_true_groups = count_fused_blocks(beta1_true),
                beta2_true_groups = count_fused_blocks(beta2_true))
  )
}

scenario_hard <- function(n = 2200L, p_groups = 30L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  # Hard scenario: still challenging (many coefficients, uneven design), but with a smoother
  # underlying trend (staircase shape) rather than alternating spikes at every index.
  # Difficulty is induced by (i) moderate signal-to-noise in beta2, (ii) unbalanced group counts.
  probs <- rep(1, p_groups)
  hot <- round(seq(4, p_groups - 1L, length.out = min(7L, max(3L, p_groups %/% 4L))))
  cold <- round(seq(2, p_groups - 2L, length.out = min(6L, max(3L, p_groups %/% 5L))))
  probs[unique(hot)] <- 2.2
  probs[unique(cold)] <- 0.45
  probs <- probs / sum(probs)
  g <- sample(seq_len(p_groups), size = n, replace = TRUE, prob = probs)
  W <- make_ordered_group_design(g, p_groups)
  # Staircase-like drift downwards then mild recovery (piecewise-constant approximation of a smooth curve)
  beta1_base <- c(
    rep(0.32, 4), rep(0.26, 2), rep(0.20, 2), rep(0.12, 2), rep(0.06, 2), rep(0.02, 2),
    rep(-0.02, 2), rep(-0.08, 2), rep(-0.14, 3), rep(-0.18, 2), rep(-0.12, 2),
    rep(-0.04, 2), rep(0.08, 3)
  )
  # Second component with weaker, noisier pattern and additional sign changes
  beta2_base <- c(
    rep(0.10, 4), rep(0.06, 2), rep(0.02, 2), rep(-0.02, 2), rep(-0.06, 2), rep(-0.08, 2),
    rep(-0.04, 2), rep(0.00, 2), rep(0.04, 3), rep(0.08, 2), rep(0.02, 2),
    rep(-0.06, 2), rep(-0.10, 3)
  )
  beta1_true <- resize_ordered_profile(beta1_base, p_groups)
  beta2_true <- resize_ordered_profile(beta2_base, p_groups)
  lambda_true <- exp(as.vector(W %*% beta1_true))
  mu_true <- exp(as.vector(W %*% beta2_true))
  y <- stats::rpois(n, lambda_true) - stats::rpois(n, mu_true)
  list(y = y, W = W, o1 = rep(0, n), o2 = rep(0, n),
       beta1_true = beta1_true, beta2_true = beta2_true,
       lambda_true = lambda_true, mu_true = mu_true,
       meta = list(scenario = "hard", n_obs = n, p_beta = p_groups,
                   true_group_labels_beta1 = true_group_labels_from_beta(beta1_true),
                   true_group_labels_beta2 = true_group_labels_from_beta(beta2_true),
                   beta1_true_groups = count_fused_blocks(beta1_true),
                   beta2_true_groups = count_fused_blocks(beta2_true)))
}

simulate_skellam_dataset <- function(scenario = c("easy", "hard_mod", "hard"), seed = NULL,
                                     p_beta_override = NULL) {
  scenario <- match.arg(scenario)
  p_override <- p_beta_override %||% switch(scenario, easy = 20L, hard_mod = 30L, hard = 30L)
  switch(scenario,
         easy = scenario_easy(seed = seed, p_groups = p_override),
         hard_mod = scenario_hard_mod(seed = seed, p_groups = p_override),
         hard = scenario_hard(seed = seed, p_groups = p_override))
}

simulation_design_summary <- function(scenario, seed = NA_integer_, p_beta_override = NULL) {
  obj <- simulate_skellam_dataset(scenario = scenario, seed = if (is.na(seed)) NULL else seed, p_beta_override = p_beta_override)
  data.frame(
    scenario = obj$meta$scenario,
    seed = seed,
    n_obs = obj$meta$n_obs,
    p_beta = obj$meta$p_beta,
    total_coefficients = 2L * obj$meta$p_beta,
    beta1_true_groups = obj$meta$beta1_true_groups,
    beta2_true_groups = obj$meta$beta2_true_groups,
    stringsAsFactors = FALSE
  )
}

default_tuning_grid <- function(data_obj, strength = c("fast", "moderate", "strong", "dense"),
                                scenario_name = NULL, model_variant = c("full", "fusion_only")) {
  strength <- match.arg(strength)
  model_variant <- match.arg(model_variant)
  scenario_name <- scenario_name %||% (data_obj$meta$scenario %||% "easy")

  if (strength == "fast") {
    tau1 <- c(0.0, 1e-4)
    tau2 <- c(0.25, 1, 4, 8)
  } else if (strength == "moderate") {
    tau1 <- c(0.0, 1e-5, 1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3)
    tau2 <- c(0, 0.1, 0.25, 0.5, 1, 2, 4, 6, 8, 10, 12, 16)
  } else if (strength == "strong") {
    tau1 <- c(0.0, 1e-5, 5e-5, 1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3)
    tau2 <- c(0, 0.05, 0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 12, 16)
  } else {
    # Dense grid: fine near 0 and extended upper tail for tau2
    tau1 <- c(0.0, 1e-6, 1e-5, 5e-5, 1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3)
    tau2 <- c(0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 16)
  }

  if (scenario_name %in% c("hard_mod", "hard")) {
    tau2 <- sort(unique(c(0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, tau2)))
  }
  # Easy scenario often benefits from allowing stronger fusion; extend upper tail of tau2.
  if (scenario_name == "easy") {
    tau2 <- sort(unique(c(tau2, 20, 24, 32)))
  }
  if (model_variant == "fusion_only") tau1 <- 0.0
  make_grid_tau2(tau1, tau2)
}
