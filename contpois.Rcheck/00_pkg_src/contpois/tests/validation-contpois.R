# Extended numerical validation of the continuous Poisson distribution.
# Executed automatically by R CMD check. Requires only base R and stats.
# Unlike test-contpois.R, this script emphasizes mathematical accuracy
# across parameter regimes rather than basic interface behavior.
library(contpois)

# Rates spanning several orders of magnitude.
rates <- c(0.01, 0.1, 1, 3, 10, 100, 1000)

# Report the numerical error and identify the parameter regime on failure.
check_error <- function(error, tol, label, lambda) {
  # Fail if the error is non-finite or exceeds the tolerance.
  if (!is.finite(error) || error > tol) {
    # Report the test name, parameter value, observed error, and permitted 
    # tolerance.
    stop(sprintf("%s failed: lambda=%g, error=%g, tolerance=%g",
                 label, lambda, error, tol), call. = FALSE)
  }
}

# 1. CDF: correspondence with the discrete Poisson distribution.
# F(k+1) = P(Poisson(lambda) <= k), for nonnegative integers k.
# Compare both tails directly, avoiding cancellation near probability one.
for (lambda in rates) {

  # Integer values covering essentially all probability mass.
  k <- 0:ceiling(lambda + 10 * sqrt(lambda) + 20)

  # Check both tails separately.
  for (lower in c(TRUE, FALSE)) {
    # Continuous Poisson CDF values.
    actual <- pcpois(k + 1, lambda, lower.tail = lower)
    # Ordinary Poisson CDF values.
    expected <- ppois(k, lambda, lower.tail = lower)
    # Largest discrepancy should be tiny.
    check_error(max(abs(actual - expected)), 1e-10,
                "CDF-Poisson correspondence", lambda)
  }
  # Evaluate the CDF on a fine grid that includes non-integers.
  x <- seq(0, max(k) + 1, length.out = 501)
  F <- pcpois(x, lambda)
  stopifnot(
    # CDF values should be finite.
    all(is.finite(F)),
    # CDF values should stay within [0,1].
    all(F >= 0 & F <= 1),
    # CDF should be nondecreasing.
    all(diff(F) >= -1e-14)
  )
}

# 2. Density: normalization, interval probabilities and differentiation.
# Split the integration around the distribution's mass to avoid missing
# a narrow peak far from zero when lambda is large. The final interval
# extends to infinity, so the normalization check covers the full support.
for (lambda in rates) {

  # Characteristic width of the distribution.
  width <- sqrt(lambda + 1)

  # Integration intervals covering low, central, and upper regions.
  cuts <- sort(unique(c(0, max(0, lambda - 8 * width),
                        lambda, lambda + 8 * width, Inf)))
  
  # Compute probability mass in each interval separately.
  mass <- vapply(seq_len(length(cuts) - 1L), function(i) {
    integrate(function(x) dcpois(x, lambda),
              lower = cuts[i], upper = cuts[i + 1L],
              rel.tol = 1e-7, abs.tol = 1e-9,
              subdivisions = 500L)$value
  }, numeric(1))

  # Total integrated density should equal 1.
  check_error(abs(sum(mass) - 1), 1e-6,
              "Density normalization", lambda)

  # Central 80% interval.
  a <- qcpois(0.1, lambda)
  b <- qcpois(0.9, lambda)

  # Integrate the density over the interval.
  integral <- integrate(function(x) dcpois(x, lambda), a, b,
                        rel.tol = 1e-7, abs.tol = 1e-9)$value
  # Compare with the corresponding CDF difference.
  check_error(abs(integral - (pcpois(b, lambda) - pcpois(a, lambda))),
              1e-6, "Density-CDF interval agreement", lambda)

  # Independently approximate the density by central differences of F.
  # Scale the step to the distribution and keep it inside the support.
  #
  # Quantiles where the density will be checked.
  x <- qcpois(c(0.01, 0.1, 0.5, 0.9, 0.99), lambda)
  # Finite-difference step size.
  h <- pmin(x / 4, 1e-4 * width)
  # Analytic density.
  f <- dcpois(x, lambda)
  # Numerical derivative of the CDF.
  fd <- (pcpois(x + h, lambda) - pcpois(x - h, lambda)) / (2 * h)
  # Density should be positive and finite.
  stopifnot(all(is.finite(f) & f > 0))
  # Relative derivative error should be very small.
  check_error(max(abs(fd / f - 1)), 1e-5,
              "Relative density derivative error", lambda)
}

# 3. Quantiles: invert both tails on the log probability scale.
# Using log probabilities makes errors in very small probabilities visible.
# Restrict lower-tail targets to representable quantiles for these rates.
# For example, exp(-1000) can require x below the smallest positive double.
for (lambda in rates) {
  for (lower in c(TRUE, FALSE)) {
    # Log probabilities used for inversion tests.
    lp <- if (lower) c(-100, -30, -10, -2, -log(2), -0.1, -1e-8) else
      c(-1000, -100, -30, -10, -2, -log(2), -0.1, -1e-8)
    # At large rates the lower gamma-shape limit can also make very small
    # quantiles difficult to resolve; the selected grid avoids underflow.
    #
    # Compute quantiles from log probabilities.
    q <- qcpois(lp, lambda, lower.tail = lower, log.p = TRUE)
    # Quantiles should be finite and positive.
    stopifnot(all(is.finite(q) & q > 0))
    # Transform back through the CDF.
    actual <- pcpois(q, lambda, lower.tail = lower, log.p = TRUE)
    # Relative log-probability error, with an absolute floor near log(p)=0.
    error <- max(abs(actual - lp) / pmax(1, abs(lp)))
    # Quantile inversion should be highly accurate.
    check_error(error, 1e-7, "Log-tail quantile inversion", lambda)
    # Quantiles should be monotone in probability.
    stopifnot(if (lower) all(diff(q) > 0) else all(diff(q) < 0))
  }
}

# 4. Random generation: probability integral transform and Poisson identity.
# If X has the continuous Poisson distribution, F(X) is Uniform(0,1)
# and floor(X) is Poisson(lambda). Use the two-sided DKW bound for the
# empirical CDF of each transformed sample. A small per-check error
# probability avoids flaky package checks (a fixed seed adds reproducibility).
#
# Fixed seed for reproducibility.
set.seed(624)
# Sample size.
n <- 2000L
# Target failure probability for the DKW bound.
alpha <- 1e-6
# DKW tolerance for empirical CDF deviations.
tol <- sqrt(log(2 / alpha) / (2 * n))

for (lambda in c(0.1, 3, 100)) {

  # Generate a random sample.
  y <- rcpois(n, lambda)
  # Samples should be finite, positive, and the correct length.
  stopifnot(length(y) == n, all(is.finite(y) & y > 0))

  # Probability integral transform: If Y follows the target distribution, F(Y) 
  # should be Uniform(0,1).
  u <- sort(pcpois(y, lambda))
  # Order statistics indices.
  i <- seq_len(n)
  # Kolmogorov-Smirnov-type supremum distance.
  D <- max(i / n - u, u - (i - 1) / n)
  # Compare against the DKW bound.
  check_error(D, tol, "Simulation probability integral transform", lambda)

  # Check the empirical CDF of the integer part against the discrete CDF.
  # Evaluate both sides of each observed jump, including gaps in the sample.
  #
  # Integer part of the sample.
  z <- floor(y)
  # Evaluate all observed jumps and neighboring points.
  k <- sort(unique(c(-1, z - 1, z)))
  # Compare empirical and theoretical Poisson CDFs.
  D <- max(abs(ecdf(z)(k) - ppois(k, lambda)))
  # The integer part should behave like a Poisson random variable.
  check_error(D, tol, "Simulation discrete Poisson correspondence", lambda)
}
