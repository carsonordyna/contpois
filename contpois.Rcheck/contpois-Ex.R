pkgname <- "contpois"
source(file.path(R.home("share"), "R", "examples-header.R"))
options(warn = 1)
library('contpois')

base::assign(".oldSearch", base::search(), pos = 'CheckExEnv')
base::assign(".old_wd", base::getwd(), pos = 'CheckExEnv')
cleanEx()
nameEx("contpois")
### * contpois

flush(stderr()); flush(stdout())

### Name: contpois
### Title: The Continuous Poisson Distribution
### Aliases: contpois dcpois pcpois qcpois rcpois
### Keywords: distribution

### ** Examples

# Density and distribution function
dcpois(3, lambda = 4)
pcpois(3, lambda = 4)

# Upper-tail probability and log density
pcpois(3, lambda = 4, lower.tail = FALSE)
dcpois(3, lambda = 4, log = TRUE)

# Quantiles and inverse-CDF identity
p <- c(0.025, 0.5, 0.975)
q <- qcpois(p, lambda = 4)
pcpois(q, lambda = 4)

# Generate random observations
set.seed(123)
rcpois(10, lambda = 4)

# Relationship to the ordinary Poisson distribution
k <- 0:10
cbind(continuous = pcpois(k + 1, 4) - pcpois(k, 4),
      discrete = dpois(k, 4))

# Plot the density
curve(dcpois(x, lambda = 4), from = 0, to = 15,
      xlab = "x", ylab = "Density")



### * <FOOTER>
###
cleanEx()
options(digits = 7L)
base::cat("Time elapsed: ", proc.time() - base::get("ptime", pos = 'CheckExEnv'),"\n")
grDevices::dev.off()
###
### Local variables: ***
### mode: outline-minor ***
### outline-regexp: "\\(> \\)?### [*]+" ***
### End: ***
quit('no')
