# Essential tests for the continuous Poisson distribution.
#
# These tests are executed automatically by R CMD check.
# They rely only on stopifnot() and base R facilities,
# so no external testing framework (e.g. testthat) is required.
library(contpois)

# Common parameter used throughout the tests.
lambda <- 3

# Representative x values in the support of the distribution.
x <- c(0.5, 1, 3, 5, 10)

# Representative probabilities for testing quantiles and CDF inversion.
p <- c(0.001, 0.1, 0.5, 0.9, 0.999)

# pcpois(): support, monotonicity, tails, and discrete Poisson identity.
stopifnot(
  # CDF should be 0 below the support and 1 at +Inf.
  all(pcpois(c(-Inf, -1, 0, Inf), lambda) == c(0, 0, 0, 1)),
  # CDF should be strictly increasing in x.
  all(diff(pcpois(x, lambda)) > 0),
  # Lower and upper tails should sum to 1.
  all(abs(pcpois(x, lambda) +
            pcpois(x, lambda, lower.tail = FALSE) - 1) < 1e-10),
  # log.p = TRUE should agree with taking logs afterwards.
  all(abs(exp(pcpois(x, lambda, log.p = TRUE)) - pcpois(x, lambda)) < 1e-10)
)

# For the continuous Poisson distribution, P(k <= X < k+1) should equal the 
# ordinary Poisson probability mass at integer k.
k <- 0:100
for (rate in c(0.1, 1, 5, 10, 100)) {
  stopifnot(max(abs(pcpois(k + 1, rate) - pcpois(k, rate) -
                      dpois(k, rate))) < 1e-8)
}

# dcpois(): support, positivity, normalization, and agreement with F'(x).
# Density values at several points.
f <- dcpois(x, lambda)
# Small step size for numerical differentiation.
h <- 1e-4
stopifnot(
  # Density should be zero outside the support.
  all(dcpois(c(-Inf, -1, Inf), lambda) == 0),
  # Log-density should be -Inf outside the support.
  all(dcpois(c(-1, Inf), lambda, log = TRUE) == -Inf),
  # Density at zero should be finite and positive (right-hand limit exists).
  is.finite(dcpois(0, lambda)), dcpois(0, lambda) > 0,
  # Density should be finite and positive at typical interior points.
  all(is.finite(f) & f > 0),
  # Density should integrate to 1.
  abs(integrate(function(t) dcpois(t, lambda), 0, Inf)$value - 1) < 1e-5,
  # Density should equal the derivative of the CDF.
  max(
    abs(f - (pcpois(x + h, lambda) - pcpois(x - h, lambda)) / (2 * h))
  ) < 1e-6,
  # log-density should agree with exponentiation.
  max(abs(exp(dcpois(x, lambda, log = TRUE)) - f)) < 1e-10
)

# qcpois(): endpoint behavior and inversion on both tails and scales.
stopifnot(
  # Lower-tail quantiles:
  # p = 0 -> 0
  # p = 1 -> Inf
  all(qcpois(c(0, 1), lambda) == c(0, Inf)),

  # Upper-tail quantiles:
  # p = 0 -> Inf
  # p = 1 -> 0
  all(qcpois(c(0, 1), lambda, lower.tail = FALSE) == c(Inf, 0)),

  # Quantiles should increase with probability.
  all(diff(qcpois(p, lambda)) > 0)
)

# Check inversion for both lower and upper tails.
for (lower in c(TRUE, FALSE)) {

  # Compute quantiles.
  q <- qcpois(p, lambda, lower.tail = lower)

  # Applying the CDF to the quantile should recover the original probability.
  stopifnot(max(abs(pcpois(q, lambda, lower.tail = lower) - p)) < 1e-8)
  # Probabilities on the log scale. Includes extremely small probabilities.
  lp <- c(-1000, -20, -1, -0.01)
  # The lower-tail probability exp(-1000) corresponds to a quantile too small to
  # represent numerically, so remove it.
  if (lower) lp <- lp[-1L]
  # Compute quantiles from log probabilities.
  q <- qcpois(lp, lambda, lower.tail = lower, log.p = TRUE)
  # Applying the log-CDF to those quantiles should recover the original log
  # probabilities.
  stopifnot(
    max(abs(pcpois(q, lambda, lower.tail = lower, log.p = TRUE) - lp)) < 1e-6
  )
}

# rcpois(): sample size, support, reproducibility, and distributional fit.
# Fix the random seed for reproducibility.
set.seed(624)
# Generate a sample.
y <- rcpois(2000, lambda)
# Reset the seed and regenerate.
set.seed(624)
stopifnot(
  # Same seed should give identical results.
  identical(y, rcpois(2000, lambda)),
  # Correct sample size and support.
  length(y) == 2000, all(is.finite(y) & y > 0),
  # n = 0 should return an empty vector.
  identical(rcpois(0, lambda), numeric(0)),
  # If n has length > 1, use its length.
  length(rcpois(1:5, lambda)) == 5,
  # Empirical CDF should be close to the theoretical continuous-Poisson CDF.
  # The 0.05 tolerance allows for ordinary Monte Carlo sampling variability.
  max(abs(ecdf(y)(x) - pcpois(x, lambda))) < 0.05
)

# Shared d/p/q interface: recycling, empty vectors, missing and invalid inputs.
for (fun in list(dcpois, pcpois, qcpois)) {

  # Test values.
  a <- c(0.2, 0.5, 0.8)

  # Rates used to test recycling.
  rates <- c(1, 3)
  stopifnot(
    # Recycling should match explicit recycling.
    isTRUE(all.equal(fun(a, rates), fun(a, c(1, 3, 1)))),
    # Empty input should return empty output.
    length(fun(numeric(0), lambda)) == 0,
    # Missing values should propagate as NA.
    identical(fun(NA_real_, lambda), NA_real_),
    # NaN inputs should propagate as NaN.
    is.nan(fun(NaN, lambda)),
    # Invalid lambda values should return NaN.
    all(is.nan(suppressWarnings(fun(0.5, c(-1, 0, Inf)))))
  )
}
stopifnot(
  # Probabilities outside [0,1] are invalid.
  all(is.nan(suppressWarnings(qcpois(c(-0.1, 1.1), lambda)))),
  # Invalid lambda should return NaN.
  is.nan(suppressWarnings(rcpois(1, -1))),
  # Negative sample size should throw an error.
  inherits(try(rcpois(-1, lambda), silent = TRUE), "try-error")
)
