
# Penalty utilities for ordered coefficient profiles

make_diff_matrix <- function(p) {
  if (p < 1) stop("p must be >= 1")
  D <- matrix(0, nrow = max(p - 1L, 0L), ncol = p)
  if (p >= 2L) {
    for (j in 2:p) {
      D[j - 1L, j] <- 1
      D[j - 1L, j - 1L] <- -1
    }
  }
  list(D = D, penalized_idx = seq_len(p))
}

penalty_value_fused <- function(beta, tau1, tau2, D, l1_weights = NULL) {
  if (is.null(l1_weights)) l1_weights <- rep(1, length(beta))
  tau1 * sum(l1_weights * abs(beta)) + tau2 * sum(abs(drop(D %*% beta)))
}

count_fused_blocks <- function(beta, tol = 1e-5) {
  if (length(beta) <= 1L) return(length(beta))
  1L + sum(abs(diff(beta)) > tol)
}

detect_fused_groups <- function(beta, tol = 1e-4) {
  p <- length(beta)
  labels <- integer(p)
  if (p == 0L) return(list(labels = labels, n_groups = 0L))
  labels[1] <- 1L
  if (p >= 2L) {
    for (j in 2:p) labels[j] <- labels[j - 1L] + as.integer(abs(beta[j] - beta[j - 1L]) > tol)
  }
  list(labels = labels, n_groups = max(labels))
}

group_matrix_from_labels <- function(labels) {
  p <- length(labels)
  G <- matrix(0, nrow = p, ncol = max(labels))
  G[cbind(seq_len(p), labels)] <- 1
  G
}

rand_index_labels <- function(a, b) {
  stopifnot(length(a) == length(b))
  n <- length(a)
  if (n <= 1L) return(1)
  agree <- 0L; total <- 0L
  for (i in 1:(n - 1L)) {
    for (j in (i + 1L):n) {
      same_a <- (a[i] == a[j])
      same_b <- (b[i] == b[j])
      agree <- agree + as.integer(same_a == same_b)
      total <- total + 1L
    }
  }
  agree / total
}
