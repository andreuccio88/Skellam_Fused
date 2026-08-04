# skellam_core.R
# Skellam distribution utilities and E-step pseudo-counts

bessel_ratio_I <- function(x, nu, eps = 1e-12) {
  # Returns I_{nu+1}(x) / I_{nu}(x), vectorized.
  # Uses exponentially scaled BesselI to improve numerical stability.
  x <- pmax(as.numeric(x), 0)
  nu <- as.numeric(nu)
  out <- numeric(length(x))
  x0 <- x < 1e-10
  if (any(x0)) {
    # Small-x asymptotic: I_{nu+1}(x)/I_nu(x) ~ x / (2*(nu+1))
    out[x0] <- x[x0] / (2 * (nu[x0] + 1))
  }
  if (any(!x0)) {
    xx <- x[!x0]
    nn <- nu[!x0]
    num <- besselI(xx, nn + 1, expon.scaled = TRUE)
    den <- besselI(xx, nn, expon.scaled = TRUE)
    bad <- !is.finite(num) | !is.finite(den) | abs(den) < eps
    tmp <- num / pmax(den, eps)
    if (any(bad)) {
      # Fallback recurrence-based approximation for problematic values
      tmp[bad] <- pmin(1, xx[bad] / (nn[bad] + sqrt(nn[bad]^2 + xx[bad]^2) + eps))
    }
    out[!x0] <- tmp
  }
  out
}

bessel_ratio_I2 <- function(x, nu, eps = 1e-12) {
  # Returns I_{nu+2}(x) / I_{nu}(x), vectorized.
  x <- pmax(as.numeric(x), 0)
  nu <- as.numeric(nu)
  out <- numeric(length(x))
  x0 <- x < 1e-10
  if (any(x0)) {
    # Small-x asymptotic: I_{nu+2}(x)/I_nu(x) ~ x^2 / (4*(nu+1)*(nu+2))
    out[x0] <- (x[x0]^2) / (4 * (nu[x0] + 1) * (nu[x0] + 2) + eps)
  }
  if (any(!x0)) {
    xx <- x[!x0]
    nn <- nu[!x0]
    num <- besselI(xx, nn + 2, expon.scaled = TRUE)
    den <- besselI(xx, nn, expon.scaled = TRUE)
    bad <- !is.finite(num) | !is.finite(den) | abs(den) < eps
    tmp <- num / pmax(den, eps)
    if (any(bad)) {
      # Fallback via ratio decomposition: I_{nu+2}/I_nu = (I_{nu+2}/I_{nu+1})*(I_{nu+1}/I_nu)
      r1 <- bessel_ratio_I(xx[bad], nn[bad], eps = eps)
      r2 <- bessel_ratio_I(xx[bad], nn[bad] + 1, eps = eps)
      tmp[bad] <- r1 * r2
    }
    out[!x0] <- tmp
  }
  out
}

skellam_logpmf <- function(y, lambda, mu, eps = 1e-12) {
  y <- as.integer(y)
  lambda <- pmax(as.numeric(lambda), eps)
  mu <- pmax(as.numeric(mu), eps)
  nu <- abs(y)
  s <- 2 * sqrt(lambda * mu)
  Is <- besselI(s, nu, expon.scaled = TRUE)
  # I_nu(s) = Is * exp(s) for s>=0
  logI <- log(pmax(Is, eps)) + s
  ll <- -(lambda + mu) + 0.5 * y * (log(lambda) - log(mu)) + logI
  ll
}

skellam_pmf <- function(y, lambda, mu) {
  exp(skellam_logpmf(y, lambda, mu))
}

skellam_loglik <- function(y, lambda, mu) {
  sum(skellam_logpmf(y, lambda, mu))
}

skellam_estep_pseudocounts <- function(y, lambda, mu) {
  # Returns E[A|Y], E[B|Y] under latent Poisson representation
  y <- as.integer(y)
  lambda <- as.numeric(lambda)
  mu <- as.numeric(mu)
  nu <- abs(y)
  s <- 2 * sqrt(lambda * mu)
  ratio <- bessel_ratio_I(s, nu)
  common <- sqrt(lambda * mu) * ratio
  a <- pmax(y, 0) + common
  b <- pmax(-y, 0) + common
  list(a = a, b = b, ratio = ratio, s = s)
}

skellam_conditional_varK <- function(y, lambda, mu, eps = 1e-12) {
  # Conditional variance of the latent Bessel component K given Y=y
  # Under A = max(y,0) + K and B = max(-y,0) + K.
  y <- as.integer(y)
  lambda <- pmax(as.numeric(lambda), eps)
  mu <- pmax(as.numeric(mu), eps)
  nu <- abs(y)
  s <- 2 * sqrt(lambda * mu)
  a0 <- sqrt(lambda * mu)
  r1 <- bessel_ratio_I(s, nu, eps = eps)
  r2 <- bessel_ratio_I2(s, nu, eps = eps)
  EK <- a0 * r1
  EK2 <- (a0^2) * r2 + EK
  varK <- pmax(EK2 - EK^2, 0)
  list(varK = varK, meanK = EK, s = s, r1 = r1, r2 = r2)
}

skellam_zero_prob <- function(lambda, mu, eps = 1e-12) {
  # p(Y=0) for potential zero-inflation extensions (not used in base model)
  s <- 2 * sqrt(lambda * mu)
  I0s <- besselI(s, 0, expon.scaled = TRUE)
  exp(-(lambda + mu) + s) * pmax(I0s, eps)
}
