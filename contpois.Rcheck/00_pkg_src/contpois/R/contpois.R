# Continuous Poisson distribution (Ilienko, 2013):
# F(x; lambda) = Gamma(x, lambda) / Gamma(x), x > 0, lambda > 0
# Only base R and stats are required. Helpers are not exported.

################################################################################

# Match the usual d/p/q recycling rules: no warning for fractional recycling,
# and an empty numeric argument produces an empty result.
.cp_recycle <- function(a, lambda) {

  # Ensure 'a' is numeric or logical; otherwise stop with an error
  if (!is.numeric(a) && !is.logical(a)) {
    stop("Non-numeric argument", call. = FALSE)
  }
  
  # Ensure 'lambda' is numeric or logical; otherwise stop with an error
  if (!is.numeric(lambda) && !is.logical(lambda)) {
    stop("Non-numeric lambda", call. = FALSE)
  }
  
  # Determine the target length:
  # - if either input has length 0, use length 0
  # - otherwise use the longer of the two lengths
  n <- if (!length(a) || !length(lambda)) {
    0L
  } else {
    max(length(a), length(lambda))
  }

  # Convert inputs to numeric and recycle them to length n, returning both
  # vectors as a named list
  # Example: rep_len(c("A", "B", "C"), length.out = 7)
  # Output: [1] "A" "B" "C" "A" "B" "C" "A"
  list(a = rep_len(as.numeric(a), n), lambda = rep_len(as.numeric(lambda), n))
}

################################################################################

# This function validates a logical flag argument. It checks that the argument
# is not empty, keeps only its first element, converts that element to a logical
# value (TRUE or FALSE), and throws an error if the conversion results in NA. If
# the input passes all checks, the function returns a single validated logical
# value. This is useful for arguments such as lower.tail or log.p where
# a function expects exactly one logical flag and ignores any additional
# elements.
# 
# Example 1: .cp_flag(TRUE, "lower.tail")
# Output: [1] TRUE
# 
# Example 2: .cp_flag(c(FALSE, TRUE, TRUE), "log.p")
# Output: [1] FALSE
# 
# Example 3: .cp_flag(1, "log.p")
# Output: [1] TRUE
# 
# Example 4: .cp_flag(logical(0), "lower.tail")
# Output: [1] Error: Invalid 'lower.tail' argument
#
# Example 5: .cp_flag(NA, "lower.tail")
# Output: [1] Error: Invalid 'lower.tail' argument
.cp_flag <- function(x, name) {

  # Throw an error if x is empty (has length 0). The error message includes the
  # argument name supplied in `name`.
  if (!length(x)) {
    stop("Invalid '", name, "' argument", call. = FALSE)
  }

  # Take only the first element of x and coerce it to TRUE/FALSE. This matches
  # the behavior of many base R functions, which ignore  any additional elements
  # in a logical argument.
  x <- as.logical(x[1L])

  # Throw an error if the result is NA (e.g., x[1] cannot be unambiguously
  # interpreted as TRUE or FALSE).
  if (is.na(x)) {
    stop("Invalid '", name, "' argument", call. = FALSE)
  }

  # Return the validated logical value.
  x
}

################################################################################

# Preserve NA and NaN, with NA taking precedence. Invalid nonmissing rates
# produce NaN and a single warning per call, rather than stopping.
#
# Example 1: .cp_prepare(a = c(1, 2, 3), lambda = c(5, 5, 5))
# Output: $ans
# [1] NA NA NA
# $ok
# [1] TRUE TRUE TRUE
# $invalid
# [1] FALSE FALSE FALSE
#
# Example 2: .cp_prepare(a = c(1, NA, 3), lambda = 5)
# Output: $ans
# [1] NA NA NA
# $ok
# [1] TRUE FALSE TRUE
#
# Example 3: .cp_prepare(a = c(1, 2, 3), lambda = c(5, 0, -1))
# Output: $ans
# [1]  NA NaN NaN
# $ok
# [1]  TRUE FALSE FALSE
# $invalid
# [1] FALSE  TRUE  TRUE
#
# Example 4: .cp_prepare(a = c(1, NaN, 3), lambda = 5)
# Output: $ans
# [1]  NA NaN  NA
# $ok
# [1] TRUE FALSE TRUE
.cp_prepare <- function(a, lambda) {

  # Recycle a and lambda to a common length.
  v <- .cp_recycle(a, lambda)

  # Extract the recycled vectors.
  a <- v$a
  lambda <- v$lambda

  # Identify positions where either input is NA. These observations are
  # considered "missing".
  missing <- is.na(a) | is.na(lambda)

  # Identify positions with invalid lambda values:
  # - not missing
  # - lambda is not finite (Inf, -Inf, NaN)
  # - lambda is less than or equal to zero
  invalid <- !missing & (!is.finite(lambda) | lambda <= 0)

  # Initialize the output vector with NA values.
  ans <- rep(NA_real_, length(a))

  # Preserve NaN values. However, if a value is actually NA (NA takes precedence 
  # over NaN), leave the output as NA.
  ans[(is.nan(a) | is.nan(lambda)) &  # At least one NaN
      !(is.na(a) & !is.nan(a)) &  # "a" is not NA or "a" is NaN
      !(is.na(lambda) & !is.nan(lambda))] <- NaN
  
  # Invalid lambda values should produce NaN rather than an error.
  ans[invalid] <- NaN

  # Return everything needed for the downstream computation:
  # - recycled inputs
  # - partially completed answer vector
  # - logical indicator of valid positions
  # - logical indicator of invalid positions
  list(a = a, lambda = lambda, ans = ans, ok = !missing & !invalid,
       invalid = invalid)
}

################################################################################

# CDF: the lower tail of the continuous Poisson is the upper gamma tail.
# 
# Ask pgamma for the desired tail and scale directly, avoiding cancellation
# from subtracting probabilities from one or taking logs of underflowed values.
pcpois <- function(q, lambda, lower.tail = TRUE, log.p = FALSE) {

  # Validate lower.tail and reduce it to a single TRUE/FALSE value.
  lower.tail <- .cp_flag(lower.tail, "lower.tail")

  # Validate log.p and reduce it to a single TRUE/FALSE value.
  log.p <- .cp_flag(log.p, "log.p")

  # Recycle q and lambda to a common length and identify missing/invalid values.
  v <- .cp_prepare(q, lambda)

  # Extract the recycled inputs and partially completed answer vector.
  q <- v$a
  lambda <- v$lambda
  ans <- v$ans

  # Values representing probability 0, depending on whether probabilities are
  # returned on the standard or log scale.
  zero <- if (log.p) -Inf else 0

  # Values representing probability 1, depending on whether probabilities are
  # returned on the standard or log scale.
  one <- if (log.p) 0 else 1

  # For valid observations with q <= 0: P(X <= q) = 0 and P(X > q) = 1.
  ans[v$ok & q <= 0] <- if (lower.tail) zero else one

  # For valid observations with q = Inf: P(X <= Inf) = 1 and P(X > Inf) = 0.
  ans[v$ok & q == Inf] <- if (lower.tail) one else zero

  # Indices where an actual gamma calculation is needed.
  i <- which(v$ok & q > 0 & is.finite(q))

  # Compute the continuous Poisson CDF using the gamma identity:
  # lower Poisson tail = upper gamma tail.
  #
  # Therefore:
  #   P(X <= q) = pgamma(lambda, shape = q, lower.tail = FALSE)
  #
  # The logical NOT flips the gamma tail so the user receives the requested 
  # Poisson tail.
  ans[i] <- stats::pgamma(lambda[i], shape = q[i],
                          lower.tail = !lower.tail, log.p = log.p)
  
  # Warn once if any lambda values were invalid.
  if (any(v$invalid)) {
    warning("NaNs produced: lambda must be finite and positive", call. = FALSE)
  }

  # Return the CDF values.
  ans
}

################################################################################

# Stable log(1 - exp(z)) for z <= 0, including very small tail probabilities.
.cp_log1mexp <- function(z) {

  # Compute log(1 - exp(z)) in a numerically stable way. Different formulas are
  # used depending on the size of z.
  if (z < -log(2)) {

    # When exp(z) is small (< 1/2), use log1p(x), which accurately computes
    # log(1 + x) for small x.
    log1p(-exp(z))

  } else {

    # When exp(z) is close to 1, 1 - exp(z) suffers from catastrophic
    # cancellation. Using expm1(z) = exp(z) - 1 gives a more accurate result.
    log(-expm1(z))
  }
}

################################################################################

# Invert the CDF in log(x), not x, to retain relative accuracy near zero. Solve
# in whichever probability tail is smaller, on the log probability scale.
.cp_quantile <- function(lp, lambda, lower.tail) {

  # Handle probability p = 0. For the lower tail, the quantile is 0. For the
  # upper tail, the quantile is Inf.
  if (lp == -Inf) return(if (lower.tail) 0 else Inf)
  
  # Handle probability p = 1. For the lower tail, the quantile is Inf. For the
  # upper tail, the quantile is 0.
  if (lp == 0) return(if (lower.tail) Inf else 0)
  
  # If p > 0.5, switch to the complementary probability so that the smaller tail
  # is used in the root-finding. This improves numerical accuracy.
  if (lp > -log(2)) {
    # Convert log(p) to log(1 - p).
    lp <- .cp_log1mexp(lp)
    # Switch from lower to upper tail (or vice versa).
    lower.tail <- !lower.tail
  }

  # Define the root-finding objective.
  #
  # We solve:
  #   log(CDF(x)) = lp
  #
  # but work with z = log(x), so x = exp(z).
  objective <- function(z) {

    # Transform back to the original scale. 
    x <- exp(z)  # candidate quantile

    # Handle x = 0 separately.
    val <- if (x == 0) {
      if (lower.tail) -Inf else 0  # log scale
    # Handle x = Inf separately.
    } else if (is.infinite(x)) {
      if (lower.tail) 0 else -Inf  # log scale
    } else {
      # Compute log-CDF (or log-survival probability) using the gamma
      # representation of the continuous Poisson distribution.
      stats::pgamma(lambda, shape = x, lower.tail = !lower.tail, log.p = TRUE)
    }

    # Flip sign so the objective increases regardless of which tail is being
    # solved.
    if (!lower.tail) val <- -val

    # Target value after the sign adjustment.
    target <- if (lower.tail) lp else -lp

    # Root occurs when:
    #   val - target = 0
    #
    # Clamp to finite values because uniroot()
    # requires finite function evaluations.
    max(-.Machine$double.xmax, min(.Machine$double.xmax, val - target))
  }
  # Full representable positive-double range, including subnormal numbers.
  lo <- log(.Machine$double.xmin) + log(.Machine$double.eps)
  hi <- log(.Machine$double.xmax)
  # Start around lambda and expand geometrically in log-space as needed.
  center <- log(lambda)
  # Initial search interval.
  a <- max(lo, center - 1)
  b <- min(hi, center + 1)
  # Evaluate objective at endpoints.
  fa <- objective(a)
  fb <- objective(b)

  # Expand the lower endpoint until the root is bracketed or the minimum
  # representable value is reached.
  step <- 2
  while (fa > 0 && a > lo) {
    a <- max(lo, center - step)
    fa <- objective(a)
    step <- step * 2
  }

  # Expand the upper endpoint until the root is bracketed or the maximum
  # representable value is reached.
  step <- 2
  while (fb < 0 && b < hi) {
    b <- min(hi, center + step)
    fb <- objective(b)
    step <- step * 2
  }

  # If the true quantile is below the smallest representable double, return 0.
  if (fa > 0) return(0)
  # If the true quantile is above the largest representable double, return Inf.
  if (fb < 0) return(Inf)
  
  # Exact root at the lower endpoint.
  if (fa == 0) return(exp(a))
  
  # Exact root at the upper endpoint.
  if (fb == 0) return(exp(b))
  
  # Use numerical root-finding on the log scale. Convert the resulting 
  # log-quantile back to x.
  exp(stats::uniroot(objective, c(a, b), f.lower = fa, f.upper = fb,
                     tol = 1e-12, maxiter = 1000L, check.conv = TRUE)$root)
}

################################################################################

qcpois <- function(p, lambda, lower.tail = TRUE, log.p = FALSE) {

  # Validate lower.tail and reduce it to a single TRUE/FALSE value.
  lower.tail <- .cp_flag(lower.tail, "lower.tail")

  # Validate log.p and reduce it to a single TRUE/FALSE value.
  log.p <- .cp_flag(log.p, "log.p")

  # Recycle p and lambda to a common length and identify missing/invalid values.
  v <- .cp_prepare(p, lambda)

  # Extract the recycled inputs and partially completed answer vector.
  p <- v$a
  lambda <- v$lambda
  ans <- v$ans

  # Identify probabilities larger than 1 (or larger than 0 on the
  # log-probability scale), which are invalid.
  bad <- v$ok & (p > (if (log.p) 0 else 1))

  # When probabilities are supplied on the ordinary scale, also identify
  # probabilities below 0.
  if (!log.p) bad <- bad | (v$ok & p < 0)
  
  # Return NaN for invalid probabilities.
  ans[bad] <- NaN

  # Keep track of numerical failures during quantile computation.
  failed <- FALSE
  # Compute quantiles for all valid inputs.
  for (i in which(v$ok & !bad)) {
    # Convert probability to log scale if necessary.
    lp <- if (log.p) p[i] else log(p[i])
    # Compute the continuous-Poisson quantile. If the numerical solver fails,
    # return NaN and remember that at least one failure occurred.
    ans[i] <- tryCatch(.cp_quantile(lp, lambda[i], lower.tail),
                       error = function(e) { failed <<- TRUE; NaN })
  }
  # Warn once if any probabilities or lambda values were invalid.
  if (any(v$invalid | bad)) {
    warning("NaNs produced: invalid probability or lambda", call. = FALSE)
  }

  # Warn once if the numerical root-finding failed.
  if (failed) {
    warning("Continuous Poisson quantile computation failed", call. = FALSE)
  }

  # Return the quantiles.
  ans
}

################################################################################

# Density from differentiation under the gamma integral:
# f(x) = integral_lambda^Inf g(t;x) * (log(t) - digamma(x)) dt.
# Equivalently integrate g(t;x) * (digamma(x) - log(t)) from 0 to lambda.
# Choose the representation whose integrand is nonnegative throughout.
# Substitute t = lambda * exp(s), then scale s to concentrate quadrature
# near its important region. Factor out the gamma density at lambda so
# extreme densities can be returned on the log scale without underflow.
.cp_logdensity <- function(x, lambda) {
  
  # Right-hand density at zero is E1(lambda) = integral_lambda^Inf exp(-t)/t dt.
  #
  # For extremely small x, evaluating the general density formula
  # becomes numerically unstable because terms involving digamma(x)
  # blow up. Instead, use the limiting density at x = 0.
  if (x < 1e-150) {

    # Choose a scaling factor that keeps the numerical integration in a stable 
    # range.
    scale <- max(lambda, 1 / (1 + abs(log(lambda))))

    # Integrand for the numerical approximation of E1(lambda).
    integrand <- function(u) {

      # Rescale the integration variable.
      s <- u / scale

      # Compute lambda*(exp(s)-1) accurately.
      #
      # For small s, use expm1(s) to avoid cancellation:
      # exp(s)-1 ≈ s.
      #
      # For larger s, switch to an equivalent form.
      delta <- ifelse(s < 0.5, lambda * expm1(s), exp(log(lambda) + s) - lambda)

      # Integrand value.
      exp(-delta)
    }

    # Numerically integrate from 0 to infinity.
    z <- stats::integrate(integrand, 0, Inf, rel.tol = 1e-9,
                          abs.tol = 0, subdivisions = 500L)$value
    
    # Return the log-density at (essentially) x = 0.
    return(-lambda + log(z) - log(scale))
  }

  # Compute psi(x) = digamma(x), the derivative of log Gamma(x).
  psi <- digamma(x)

  # Store log(lambda) because it is used repeatedly.
  ll <- log(lambda)

  # Determine whether log(lambda) lies above or below digamma(x).
  upper <- ll >= psi

  # Direction in which the numerical integration should proceed.
  direction <- if (upper) 1 else -1

  # Distance between log(lambda) and digamma(x).
  offset <- abs(ll - psi)

  # Choose a scaling factor that roughly matches the width of the integrand.
  # This improves numerical stability and efficiency.
  scale <- if (upper) {
    max(lambda - x, sqrt(lambda), 1 / (1 + abs(ll)))
  } else {
    max(x - lambda, min(sqrt(lambda), x), .Machine$double.xmin)
  }

  # Normalize the linear term appearing in the integral. This prevents underflow 
  # when offset is tiny.
  factor <- max(offset, 1 / scale)

  # Define the integrand used to compute the density.
  integrand <- function(u) {

    # Rescale and orient the integration variable.
    s <- direction * u / scale
    
    # Compute: expm1(s) - s carefully near s = 0 because expm1(s) ~ s and direct 
    # subtraction would lose precision.
    rem <- numeric(length(s))
    small <- abs(s) < 1e-4

    # Taylor approximation: expm1(s)-s = s^2/2 + s^3/6 + s^4/24 + ...
    rem[small] <- s[small]^2 * (0.5 + s[small] * (1/6 + s[small]/24))

    # Moderate values of s.
    regular <- !small & s < 700
    rem[regular] <- expm1(s[regular]) - s[regular]

    # Very large s would overflow.
    rem[!small & !regular] <- Inf

    # Main exponent appearing in the density integral.
    exponent <- (x - lambda) * s - lambda * rem

    # For extremely large positive s and tiny lambda, use an algebraically 
    # equivalent expression that avoids overflow.
    j <- which(s >= 700)
    if (length(j)) exponent[j] <- x * s[j] - exp(ll + s[j]) + lambda

    # Evaluate the remaining linear factor.
    val <- exp(exponent) * (offset / factor + (abs(s) / factor))

    # Replace indeterminate 0 * Inf forms with exact 0.
    val[which(is.nan(val) & exponent == -Inf)] <- 0
    val
  }

  # Numerically evaluate the integral.
  z <- stats::integrate(integrand, 0, Inf, rel.tol = 1e-9,
                        abs.tol = 0, subdivisions = 500L)$value
  
  # Combine the integral approximation with the gamma-density terms to obtain 
  # the log-density of the continuous Poisson distribution.
  stats::dgamma(lambda, shape = x, log = TRUE) + ll +
    log(factor) - log(scale) + log(z)
}

################################################################################

dcpois <- function(x, lambda, log = FALSE) {

  # Validate the log argument and reduce it to a single TRUE/FALSE value.
  log <- .cp_flag(log, "log")

  # Recycle x and lambda to a common length and identify missing/invalid values.
  v <- .cp_prepare(x, lambda)

  # Extract the recycled inputs and partially completed answer vector.
  x <- v$a
  lambda <- v$lambda
  ans <- v$ans

  # The continuous Poisson distribution has support on [0, Inf). For x < 0 or 
  # x = Inf: f(x) = 0. On the log scale: log(f(x)) = -Inf
  ans[v$ok & (x < 0 | x == Inf)] <- if (log) -Inf else 0

  # Track numerical failures during density computation.
  failed <- FALSE

  # Compute the density for all valid x values in the support.
  for (i in which(v$ok & x >= 0 & is.finite(x))) {

    # Compute the log-density.
    ld <- tryCatch(.cp_logdensity(x[i], lambda[i]),
                   error = function(e) { failed <<- TRUE; NaN })
    
    # Return either the log-density or ordinary density, depending on the log 
    # argument.
    ans[i] <- if (log) ld else exp(ld)
  }
  # Warn once if any lambda values were invalid.
  if (any(v$invalid)) {
    warning("NaNs produced: lambda must be finite and positive", call. = FALSE)
  }
  # Warn once if the numerical integration failed.
  if (failed) {
    warning("Continuous Poisson density computation failed", call. = FALSE)
  }

  # Return the density values.
  ans
}

################################################################################

# Inverse-transform sampling. As with rnorm(), a vector n specifies its
# length; scalar n specifies the requested number (truncated toward zero).
# Recycle lambda to that length and draw uniforms only for valid parameters.
rcpois <- function(n, lambda) {

  # Match the behavior of base R random-generation functions. If n has length > 
  # 1, use its length as the sample size.
  if (length(n) != 1L) {
    n <- length(n)
  } else {
    # Check that n is a valid nonnegative finite number.
    if (!is.numeric(n) || !is.finite(n) || n < 0)
      stop("Invalid 'n' argument", call. = FALSE)
    # Random-generation functions use truncation: e.g. n = 5.9 becomes 5.
    n <- trunc(n)
  }

  # Return an empty numeric vector if no random values were requested.
  if (n == 0) return(numeric(0))
  
  # Check that lambda is numeric or logical.
  if (!is.numeric(lambda) && !is.logical(lambda)) {
    stop("Non-numeric lambda", call. = FALSE)
  }

  # Handle an empty lambda vector.
  if (!length(lambda)) {
    warning("NAs produced: empty lambda", call. = FALSE)
    return(rep(NaN, n))
  }

  # Coerce lambda to numeric and recycle it to length n.
  lambda <- rep_len(as.numeric(lambda), n)

  # Identify valid rate parameters. Continuous Poisson requires lambda > 0 and 
  # finite.
  ok <- is.finite(lambda) & lambda > 0

  # Initialize output with NaN values.
  ans <- rep(NaN, n)

  # Generate random values for valid lambdas.
  #
  # Method:
  # 1. Draw U ~ Uniform(0,1)
  # 2. Compute the continuous-Poisson quantile at U
  #
  # This is inverse-transform sampling.
  ans[ok] <- qcpois(stats::runif(sum(ok)), lambda[ok])

  # Warn once if any lambda values were invalid.
  if (any(!ok)) {
    warning("NAs produced: lambda must be finite and positive", call. = FALSE)
  }

  # Return the random sample.
  ans
}

################################################################################
  