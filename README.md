# contpois

An R package implementing Ilienko's (2013) continuous analogue of the
Poisson distribution, with density, cumulative distribution, quantile,
and random generation functions.

## Installation

Install directly from GitHub using the `remotes` package:

```r
# install.packages("remotes")
remotes::install_github("carsonordyna/contpois")
```

Alternatively, clone the repository and install from the command line:

```bash
git clone https://github.com/carsonordyna/contpois.git
cd contpois
R CMD INSTALL .
```

The package has no third-party runtime dependencies.

## Distribution

The continuous Poisson distribution is defined by the cumulative
distribution function

$$
F(x;\lambda) =
\begin{cases}
0, & x \leq 0, \\
\displaystyle\frac{\Gamma(x,\lambda)}{\Gamma(x)}, & x > 0,
\end{cases}
$$

where $\lambda > 0$ and $\Gamma(x,\lambda)$ is the upper
incomplete gamma function.

A fundamental property of this distribution is that if
$X \sim \text{CPois}(\lambda)$, then

$$
\lfloor X \rfloor \sim \text{Poisson}(\lambda).
$$

## Functions

The package provides four functions whose interfaces follow R's
standard probability distribution functions.

| Function | Description |
|----------|-------------|
| `dcpois()` | Probability density function |
| `pcpois()` | Cumulative distribution function |
| `qcpois()` | Quantile function |
| `rcpois()` | Random variate generation |

The functions support vectorized arguments, parameter recycling,
log densities, and upper- and lower-tail probabilities, where
applicable.

## Usage

```r
library(contpois)

# Probability density
dcpois(3, lambda = 5)

# Cumulative probability
pcpois(3, lambda = 5)

# Upper-tail probability
pcpois(3, lambda = 5, lower.tail = FALSE)

# Quantiles
qcpois(c(0.025, 0.5, 0.975), lambda = 5)

# Random generation
set.seed(123)
x <- rcpois(1000, lambda = 5)
```

### Visualization

```r
# Plot the probability density function
curve(dcpois(x, lambda = 5),
      from = 0, to = 15,
      xlab = "x", ylab = "Density",
      main = "Continuous Poisson Distribution")

# Compare simulated observations with the theoretical density
hist(x, probability = TRUE, breaks = 30,
     xlab = "x", main = "Continuous Poisson Random Variates")

curve(dcpois(x, lambda = 5),
      add = TRUE, col = "red", lwd = 2)
```

### Documentation

Access the package documentation in R:

```r
?contpois
```

## Implementation

The package uses the following numerical methods:

- **Density:** Analytical differentiation and adaptive numerical integration.
- **CDF:** Evaluation of the regularized incomplete gamma function.
- **Quantiles:** Numerical root-finding.
- **Random generation:** Inverse-transform sampling.

The implementation uses standard R functionality and requires no
compiled code or third-party runtime dependencies.

## Comparison with Existing Implementations

The continuous Poisson distribution is also implemented in the [cNBP](https://github.com/mohemeng/cNBP) R package developed by Ohemeng and Kozubowski.

While both packages implement the same continuous Poisson distribution, `contpois` emphasizes:

- Compatibility with R's canonical probability distribution function interfaces.
- One-dimensional rather than two-dimensional numerical integration for density evaluation.
- Adaptive, log-scale root-finding for quantile computation.
- Support for logarithmic densities and probabilities.
- Upper- and lower-tail probability and quantile calculations.
- Vectorized parameters and argument recycling.
- Explicit handling of boundary cases and invalid inputs.
- No third-party runtime dependencies.
- Comprehensive automated testing and numerical validation.

The repository includes comparative numerical validation against mathematical reference values to evaluate the accuracy and reliability of both implementations. Computational efficiency is investigated separately through benchmarking.

## Testing and Validation

The package includes automated tests and numerical validation covering:

- Distribution support and boundary behavior.
- Density normalization and nonnegativity.
- Density and CDF consistency.
- Quantile inversion accuracy.
- Discrete Poisson correspondence.
- Random generation and distributional agreement.
- Vectorization and argument handling.
- Numerical stability across a range of parameter values.

To run the package checks locally:

```bash
R CMD build .
R CMD check --no-manual contpois_0.0.1.tar.gz
```

Version 0.0.1 has passed `R CMD check --no-manual` with zero
errors, warnings, or notes.

## Reference

Ilienko, A. (2013). Continuous counterparts of Poisson and binomial
distributions and their properties.

## License

MIT License.
