# Compare contpois with the optional cNBP package (Ohemeng and Kozubowski).
# Run: Rscript tests/cnbp-comparison-contpois.R
# cNBP is a comparator, not a numerical oracle or runtime dependency.
# Only contpois failures trigger assertions; cNBP failures are reported.

# Check whether the optional cNBP package is installed.
if (!requireNamespace("cNBP", quietly = TRUE)) {
  # Skip the comparison if cNBP is unavailable.
  message("Skipping cNBP comparison: optional package cNBP is not installed.")
} else {
  # Report the versions of both packages being compared.
  message("contpois ", utils::packageVersion("contpois"),
          "; cNBP ", utils::packageVersion("cNBP"))

  # Capture warnings and errors without concealing them. Some cNBP functions
  # suppress their own warnings internally; those cannot be recovered here.
  #
  # Evaluate a function call and collect warnings/errors safely.
  evaluate <- function(fun, ..., n) {
    # Store warning messages generated during evaluation.
    warnings <- character()
    # Store any error message generated during evaluation.
    error <- NULL
    # Run the function while intercepting warnings and errors.
    value <- tryCatch(withCallingHandlers(fun(...), warning = function(w) {
      # Save the warning message.
      warnings <<- c(warnings, conditionMessage(w))
      # Suppress repeated printing of the warning.
      invokeRestart("muffleWarning")
    }), error = function(e) {
      # Save the error message.
      error <<- conditionMessage(e)
      # Return NULL after an error.
      NULL
    })
    # Check that the result has the expected numeric type and length.
    if (!is.numeric(value) || length(value) != n) {
      # Record a generic error if no error has already been captured.
      if (is.null(error)) error <- "Unexpected result type or length"
      # Replace invalid output with missing values.
      value <- rep(NA_real_, n)
    }
    # Return the result, warnings, and any error message.
    list(value = as.numeric(value), warnings = unique(warnings), error = error)
  }

  # The theoretical CDF, independent of either package's wrapper.
  #
  # Evaluate the continuous Poisson CDF from the gamma-function identity.
  F <- function(x, lambda, lower.tail = TRUE, log.p = FALSE) {
    # Initialize output for boundary cases.
    ans <- rep(if (lower.tail) 0 else 1, length(x))
    # Convert to log scale if requested.
    if (log.p) ans <- log(ans)
    # Identify positive finite x values.
    i <- which(is.finite(x) & x > 0)
    # Compute the CDF (or survival function) using pgamma().
    ans[i] <- stats::pgamma(lambda, shape = x[i],
                           lower.tail = !lower.tail, log.p = log.p)
    # Handle x = Inf explicitly.
    ans[which(x == Inf)] <- if (lower.tail) {
      if (log.p) 0 else 1
    } else {
      if (log.p) -Inf else 0
    }
    # Preserve missing values.
    ans[is.na(x)] <- NA_real_
    # Return the CDF values.
    ans
  }

  # Record discrepancies against a reference, rather than treating agreement
  # between two implementations as proof that either is correct.
  #
  # Summarize agreement between a package result and a reference value.
  summarize <- function(test, lambda, package, result, reference, tol,
                        valid = rep(TRUE, length(reference))) {
    # Extract computed values.
    v <- result$value
    # Determine observations eligible for comparison.
    ok <- is.finite(v) & is.finite(reference) & !is.na(valid) & valid
    # Compute absolute errors.
    err <- abs(v[ok] - reference[ok])
    # Return one-row summary statistics.
    data.frame(test = test, lambda = lambda, package = package,
               n = length(v), invalid = sum(!ok),
               max_abs_error = if (length(err)) max(err) else NA_real_,
               above_tol = sum(err > tol), tolerance = tol,
               warnings = paste(result$warnings, collapse = "; "),
               error = if (is.null(result$error)) "" else result$error)
  }

  # Storage for all validation results.
  rows <- list()
  # Append a summary row to the results list.
  add <- function(row) rows[[length(rows) + 1L]] <<- row
  # Continuous Poisson rates to test.
  rates <- c(0.01, 0.1, 1, 5, 10, 100, 1000)
  # Packages included in the comparison.
  packages <- c("contpois", "cNBP")

  # Test each rate parameter separately.
  for (lambda in rates) {
    # Positive interior points shared by both implementations. Include the
    # central mass and tails, without relying on either package's quantiles.
    #
    # Representative positive evaluation points spanning both the center
    # and tails of the distribution.
    x <- sort(unique(c(0.01, 0.1, 0.5, 1,
      # Add points roughly +/-2 and +/-4 standard deviations from the mean.
                       pmax(0.001,lambda + c(-4, -2, 0, 2, 4) * sqrt(lambda)))))

    # 1. CDF: compare both tails with the gamma identity.
    #
    # Check both the lower-tail CDF and upper-tail survival function.
    for (lower in c(TRUE, FALSE)) {
      # Theoretical reference values from the gamma identity.
      ref <- F(x, lambda, lower.tail = lower)
      # Compare each package against the theoretical reference.
      for (pkg in packages) {
        # Evaluate the package CDF implementation.
        r <- evaluate(getExportedValue(pkg, "pcpois"), x, lambda,
                      lower.tail = lower, n = length(x))
        # Record accuracy, validity, warnings, and errors.
        add(summarize(if (lower) "CDF" else "Survival", lambda, pkg, r,
                      ref, 1e-12, r$value >= 0 & r$value <= 1))
      }
    }

    # 2. Density: use central differences of the theoretical CDF. Select the
    # smaller tail to avoid subtracting two probabilities close to one.
    # Exclude reference values below 1e-10 from this finite-difference test:
    # extremely tiny densities need a separate high-precision oracle.
    #
    # Finite-difference step size for numerical differentiation.
    h <- pmin(x / 100, 1e-4 * pmax(1, sqrt(x)))
    # Identify the smaller probability tail at each x.
    lower <- F(x, lambda) <= 0.5
    # Approximate the density by differentiating the reference CDF.
    ref <- ifelse(lower,
                  (F(x + h, lambda) - F(x - h, lambda)) / (2 * h),
                  (F(x - h, lambda, FALSE) - F(x + h, lambda, FALSE)) / (2 * h))
    # Ignore densities too small for reliable finite-difference approximation.
    keep <- is.finite(ref) & ref > 1e-10
    # Only continue if some usable reference values remain.
    if (any(keep)) {
      # Compare each package density implementation.
      for (pkg in packages) {
        # Evaluate one point at a time so failures remain localized.
        rr <- lapply(x[keep], function(z) {
          evaluate(getExportedValue(pkg, "dcpois"), z, lambda, n = 1L)
        })
        # Collect results into a single structure.
        r <- list(value = vapply(rr, function(a) a$value[1L], numeric(1)),
                  warnings = unique(unlist(lapply(rr, function(a) a$warnings))),
                  error = paste(unique(unlist(lapply(rr, function(a) a$error))),
                                collapse = "; "))
        # Relative errors reveal inaccurate small densities that an absolute
        # error criterion might miss. Here the reference is one after scaling.
        #
        # Check that density estimates are nonnegative.
        nonnegative <- r$value >= 0
        # Convert to relative error scale.
        r$value <- r$value / ref[keep]
        # Perfect agreement would equal 1 after scaling.
        add(summarize("Density (relative)", lambda, pkg, r,
                      rep(1, sum(keep)), 1e-4, nonnegative))
      }
    }

    # 3. Quantiles: assess inversion in the smaller log-probability tail.
    # Both packages accept ordinary probabilities strictly between 0 and 1.
    #
    # Probabilities ranging from extreme tails to the median.
    p <- c(1e-12, 1e-8, 1e-4, 0.01, 0.5, 0.99, 1 - 1e-8, 1 - 1e-12)
    # Expected log-tail probabilities after inversion.
    ref <- ifelse(p <= 0.5, log(p), log1p(-p))
    # Compare quantile implementations.
    for (pkg in packages) {
      # Evaluate package quantiles.
      r <- evaluate(getExportedValue(pkg, "qcpois"), p, lambda, n = length(p))
      # Quantiles should be finite and strictly positive.
      valid <- is.finite(r$value) & r$value > 0
      # Quantile outputs.
      z <- r$value
      # Convert quantiles back into log-tail probabilities.
      r$value <- ifelse(p <= 0.5, F(z, lambda, TRUE, TRUE),
                        F(z, lambda, FALSE, TRUE))
      # Measure inversion accuracy.
      add(summarize("Quantile (log-tail)", lambda, pkg, r, ref, 1e-7, valid))
    }
  }

  # 4. Random generation: compare the probability integral transform against
  # Uniform(0,1) using the exact empirical CDF discrepancy. Use a fixed seed
  # and a conservative DKW tolerance to minimize stochastic false failures.
  #
  # Sample size for the probability-integral-transform test.
  n <- 500L
  # Target significance level for the DKW bound.
  alpha <- 1e-6
  # Maximum acceptable empirical-CDF deviation.
  epsilon <- sqrt(log(2 / alpha) / (2 * n))
  # Test random generation at a few representative rates.
  for (lambda in c(0.1, 5, 100)) {
    # Compare both package generators.
    for (pkg in packages) {
      # Use a fixed seed for reproducibility.
      set.seed(624)
      # Generate random samples.
      r <- evaluate(getExportedValue(pkg, "rcpois"), n, lambda, n = n)
      # Samples must be finite and positive.
      valid <- is.finite(r$value) & r$value > 0
      if (all(valid)) {
        # Transform samples to Uniform(0,1) via the true CDF.
        u <- sort(F(r$value, lambda))
        # Exact Kolmogorov-type discrepancy statistic.
        D <- max(seq_len(n) / n - u, u - (seq_len(n) - 1) / n)
        # Mark the test as invalid if any sample fails validation.
      } else D <- NA_real_
      # Record the DKW test result.
      add(data.frame(test = "Random (DKW)", lambda = lambda, package = pkg,
                     n = n, invalid = sum(!valid), max_abs_error = D,
                     above_tol = if (is.finite(D)) as.integer(D > epsilon) else NA_integer_,
                     tolerance = epsilon, warnings = paste(r$warnings, collapse = "; "),
                     error = if (is.null(r$error)) "" else r$error))
    }
  }

  # Combine all test summaries into one table.
  results <- do.call(rbind, rows)
  # Treat missing validity indicators as failures rather than ignoring them.
  results$failed <- with(results, is.na(invalid) | invalid > 0 |
                          is.na(above_tol) | above_tol > 0 | nzchar(error))
  # Print all comparison results.
  print(results, row.names = FALSE)
  # Summarize failures by package.
  message("Comparison failures by package (number of parameter/test cases):")
  # Count passed vs failed test cases for each package.
  print(with(results, table(package, failed)))

  # 5. Runtime comparison. Keep timing separate from the accuracy checks:
  # do not time reference calculations, printing, or input construction.
  # Use modest workloads so this script remains suitable for local checks.
  # Increase these settings for a more extensive performance study.
  #
  # Rate parameters used in the benchmarks.
  benchmark_rates <- c(0.1, 5, 100)
  # Vector lengths used in the benchmarks.
  benchmark_sizes <- c(10L, 50L)
  # Number of timed repetitions per workload.
  repetitions <- 3L
  # Minimum target duration for a timed batch (seconds).
  target_seconds <- 0.05
  # Maximum number of repeated calls in one batch.
  max_batch <- 10000L

  # Warm up each function, then calibrate the number of calls per timed batch.
  # Batching reduces clock-resolution problems for very fast CDF evaluations.
  # Report elapsed wall-clock seconds per vector call, not per observation.
  benchmark <- function(fun, args, n, valid_output) {
    # Collected warning messages.
    warnings <- character()
    # Captured error message, if any.
    error <- NULL
    # Per-call benchmark timings.
    times <- numeric()
    # Initial calls per batch.
    batch <- 1L

    # Capture warnings and errors outside the timed loop. A failed call must
    # not be interpreted as a fast, successful computation.
    #
    # Capture warnings and errors outside the timed loop.
    run <- function(k) {
      # Store the most recent function result.
      value <- NULL
      # Time k repeated calls to the function.
      elapsed <- system.time({
        # Repeatedly evaluate the function.
        for (i in seq_len(k)) value <- do.call(fun, args)
      }, gcFirst = FALSE)[["elapsed"]]
      # Verify the result is valid.
      if (!is.numeric(value) || length(value) != n ||
          !all(is.finite(value)) || !isTRUE(valid_output(value))) {
        # Stop if the output is invalid.
        stop("Invalid benchmark output")
      }
      # Return total elapsed time.
      elapsed
    }

    # Execute benchmark while collecting warnings and errors.
    tryCatch(withCallingHandlers({
      # Untimed warm-up also catches obvious input/output failures.
      value <- do.call(fun, args)
      if (!is.numeric(value) || length(value) != n ||
          !all(is.finite(value)) || !isTRUE(valid_output(value))) {
        # Stop if warm-up output is invalid.
        stop("Invalid benchmark output")
      }

      # Calibrate separately for each implementation; normalize by the number
      # of calls so the resulting per-call times remain comparable.
      repeat {
        # Time the current batch size.
        elapsed <- run(batch)
        # Stop calibration once the batch is large enough.
        if (elapsed >= target_seconds || batch >= max_batch) break
        # Increase batch size by a factor of 10.
        batch <- as.integer(min(max_batch, batch * 10L))
      }

      # Perform repeated benchmark runs.
      for (i in seq_len(repetitions)) {
        # Run garbage collection outside the timed interval.
        gc(verbose = FALSE)  # Outside the timed interval.
        # Store elapsed time per function call.
        times[i] <- run(batch) / batch
      }
    }, warning = function(w) {
      # Save warning text.
      warnings <<- c(warnings, conditionMessage(w))
      # Suppress warning printing.
      invokeRestart("muffleWarning")
    }), error = function(e) {
      # Save error text.
      error <<- conditionMessage(e)
    })

    # Check whether benchmarking completed successfully.
    complete <- is.null(error) && length(times) == repetitions &&
      all(is.finite(times)) && all(times > 0)
    # Return benchmark summary statistics.
    data.frame(batch = batch, completed = length(times),
               median_ms = if (complete) 1000 * median(times) else NA_real_,
               min_ms = if (complete) 1000 * min(times) else NA_real_,
               max_ms = if (complete) 1000 * max(times) else NA_real_,
               warnings = paste(unique(warnings), collapse = "; "),
               error = if (!is.null(error)) error else if (!complete)
                 "Timing below clock resolution or incomplete" else "")
  }

  # Storage for benchmark results.
  timing_rows <- list()
  # Announce start of benchmarking.
  message("Benchmarking both packages (elapsed millisecs. per vector call)...")
  # Loop over benchmark rate parameters.
  for (lambda in benchmark_rates) {
    # Loop over benchmark vector lengths.
    for (size in benchmark_sizes) {
      # Use identical central-range inputs for both implementations. Tail
      # accuracy is already covered by the more demanding validation above.
      x <- seq(max(0.01, lambda - 2 * sqrt(lambda)),
               lambda + 2 * sqrt(lambda), length.out = size)
      # Create representative probability values.
      p <- seq(0.05, 0.95, length.out = size)
      # Independently verify deterministic benchmark outputs outside timing.
      #
      # Reference CDF values.
      cdf_ref <- F(x, lambda)
      # Step size for finite-difference density approximation.
      h <- pmin(x / 100, 1e-4 * pmax(1, sqrt(x)))
      # Reference density values from numerical differentiation.
      density_ref <- ifelse(cdf_ref <= 0.5,
        (F(x + h, lambda) - F(x - h, lambda)) / (2 * h),
        (F(x - h, lambda, FALSE) - F(x + h, lambda, FALSE)) / (2 * h))
      
      # Benchmark each exported distribution function.
      for (fn in c("pcpois", "dcpois", "qcpois", "rcpois")) {
        # Arguments appropriate for the selected function.
        args <- switch(fn, pcpois = list(x, lambda),
                       dcpois = list(x, lambda), qcpois = list(p, lambda),
                       rcpois = list(size, lambda))
        # These checks are performed after timing. Random samples are checked
        # for support here; their distribution is tested by the DKW test above.
        #
        # Post-benchmark output validation function.
        valid_output <- switch(fn,
          # CDF values must be probabilities and match the reference.
          pcpois = function(v) all(v >= 0 & v <= 1) &&
            max(abs(v - cdf_ref)) <= 1e-12,
          # Density values must be nonnegative and accurate.
          dcpois = function(v) all(v >= 0) &&
            all(abs(v - density_ref) <= 1e-4 * pmax(density_ref, 1e-10)),
          # Quantiles must invert the CDF accurately.
          qcpois = function(v) all(v > 0) &&
            max(abs(F(v, lambda) - p)) <= 1e-7,
          # Random draws must lie in the support.
          rcpois = function(v) all(v > 0))
        
        # Benchmark both implementations.
        for (pkg in packages) {
          # Reset the RNG outside timing; both packages start from the same
          # seed, although adaptive batching may consume different draws.
          #
          # Reset RNG before benchmarking.
          set.seed(624)
          # Run the benchmark.
          b <- benchmark(getExportedValue(pkg, fn), args, size, valid_output)
          # Save benchmark results.
          timing_rows[[length(timing_rows) + 1L]] <- data.frame(
            function_name = fn, lambda = lambda, n = size, package = pkg, b)
        }
      }
    }
  }

  # Combine benchmark rows into a single table.
  timings <- do.call(rbind, timing_rows)
  # Display benchmark results.
  print(timings, row.names = FALSE)

  # Join by workload, rather than relying on the ordering of the rows.
  # A speedup above one favors contpois. Missing or invalid timings remain NA.
  #
  # Keys defining identical benchmark workloads.
  keys <- c("function_name", "lambda", "n")
  # Timing results from contpois.
  own_time <- timings[timings$package == "contpois", c(keys, "median_ms")]
  # Timing results from cNBP.
  other_time <- timings[timings$package == "cNBP", c(keys, "median_ms")]
  # Match corresponding workloads across packages.
  speedups <- merge(own_time, other_time, by = keys,
                    suffixes = c("_contpois", "_cNBP"))
  # Compute speedup relative to contpois.
  speedups$speedup <- with(speedups, median_ms_cNBP / median_ms_contpois)
  # Report speedup summary.
  message(
    "Runtime comparison (median milliseconds; speedup > 1 favors contpois):"
  )
  # Display the speedup table.
  print(speedups, row.names = FALSE)

  # Timings are descriptive, not assertions: hardware, system load, and
  # garbage collection can change runtimes. Only accuracy tests fail checks.

  # External-package disagreements are research results, not regressions in
  # contpois. Its own reference checks, however, must pass.
  #
  # Keep only contpois validation results.
  own <- results[results$package == "contpois", ]
  # Fail the script if any contpois accuracy check failed.
  stopifnot(!any(own$failed))

  # End cNBP comparison block.
}
