
################################################################################
################################################################################
#  SHIDE: EXAMPLES OF USE
#
#  Run this file in the folder that contains Functions-SHIDE.R.  Only base R is
#  needed.  The nine examples are independent of each other; SHIDE-tutorial.Rmd
#  explains the method step by step and reports small simulation studies.
#
#  Reference:
#    N. Tenkorang, K. A. Ohene-Obeng and X. Su (2025).
#    "Kernel Density Estimation and Convolution Revisited."
#    arXiv:2510.19960 [stat.ME].  https://arxiv.org/abs/2510.19960
################################################################################
################################################################################

# rm(list = ls(all.names = TRUE))
source("Functions-SHIDE.R")

# colours used in all plots
col.shide  <- "#257de0"      # SHIDE
col.kde    <- "#f47230"      # kernel estimate
col.transf <- "#00b894"      # transformation kernel estimate
col.true   <- "grey40"       # true density


# ==============================================================================
# 1. A VARIABLE ON THE REAL LINE
# ==============================================================================
# Sample from the normal mixture 0.35 N(-1, 1) + 0.65 N(1, 4).

set.seed(1)
x <- rmixnorm2(500)

fit <- shide(x)              # SHIDE_infinity: closed form, no simulation
fit                          # smoothing parameters and size of the spline

t <- seq(-8, 10, length.out = 601)
b <- bw.gauss(x)             # the same Sheather-Jones bandwidth for the kernel estimate
plot(t, dmixnorm2(t), type = "l", col = col.true, xlab = "x", ylab = "density",
     main = "1. Real line: SHIDE and the kernel estimate")
lines(t, kde.gauss(x, b)(t), col = col.kde, lwd = 2, lty = 2)
lines(fit, col = col.shide, lwd = 2)             # lines() and plot() work for a fit
rug(x, col = "grey60")
legend("topright", c("SHIDE", "Gaussian kernel estimate", "true density"), bty = "n",
       col = c(col.shide, col.kde, col.true), lty = c(1, 2, 1), lwd = c(2, 2, 1))

# integrated squared errors of the two estimates for this sample
c(SHIDE  = compute_ise(fit$f, dmixnorm2, from = -13, to = 15),
  kernel = compute_ise(kde.gauss(x, b), dmixnorm2, from = -13, to = 15))


# ==============================================================================
# 2. THE FITTED OBJECT
# ==============================================================================
# The estimate is a cubic spline, and the fit carries its density, distribution
# function and quantile function.

fit$f(c(-1, 0, 1))                      # density at new points; same as predict(fit, c(-1, 0, 1))
fit$f(c(-1, 0, 1), deriv = 1)           # first derivative of the density
fit$cdf(0)                              # P(X <= 0); pshide(0, fit) is the same
pmixnorm2(0)                            #   ... the true value
quantile(fit, c(0.05, 0.5, 0.95))       # quantiles; qshide(p, fit) is the same
summary(fit)                            # mean, standard deviation and quantiles
set.seed(2)
z <- rshide(1000, fit)                  # random numbers from the estimated density
c(mean(z), sd(z))

c(n = fit$n, knots = fit$nknots)        # 500 observations, a spline with 78 knots
integrate(fit$f, min(fit$knots), max(fit$knots), rel.tol = 1e-8)     # the estimate integrates to one

# the estimate (left) and its distribution function with the empirical one (right)
op <- par(mfrow = c(1, 2))
plot(fit, col = col.shide, lwd = 2, xlab = "x", main = "2. Density")
plot(ecdf(x), col = "grey60", main = "2. Distribution function", xlab = "x", ylab = "probability")
lines(t, fit$cdf(t), col = col.shide, lwd = 2)
par(op)


# ==============================================================================
# 3. THE CLOSED FORM VERSUS THE SIMULATED VERSION
# ==============================================================================
# m = Inf (the default) integrates the simulation out.  A finite m simulates m
# pseudo-observations per data point: the result changes from run to run and
# is, on average, less accurate.

set.seed(3)
x <- rmixnorm2(200)
fit.inf <- shide(x)
plot(t, dmixnorm2(t), type = "l", col = col.true, ylim = c(0, 0.28), xlab = "x", ylab = "density",
     main = "3. Twenty simulated estimates (m = 10) and the closed form")
ise.sim <- numeric(20)
for (i in 1:20) {
  fit.sim <- shide(x, m = 10)
  lines(fit.sim, col = "#84b9f3", lwd = 0.8)
  ise.sim[i] <- compute_ise(fit.sim$f, dmixnorm2, from = -13, to = 15)
}
lines(fit.inf, col = col.shide, lwd = 2)
legend("topright", c("SHIDE, m = Inf", "SHIDE, m = 10", "true density"), bty = "n",
       col = c(col.shide, "#84b9f3", col.true), lwd = c(2, 1, 1))

c(closed.form = compute_ise(fit.inf$f, dmixnorm2, from = -13, to = 15),
  simulated.mean = mean(ise.sim), simulated.min = min(ise.sim), simulated.max = max(ise.sim))

set.seed(4); f1 <- shide(x, m = 10)     # a seed makes the simulated version reproducible
set.seed(4); f2 <- shide(x, m = 10)
identical(f1$y, f2$y)


# ==============================================================================
# 4. A POSITIVE VARIABLE
# ==============================================================================
# A known lower bound is given as `lower`.  The exponential density is largest
# at the boundary, where the kernel estimate loses half of its mass and the
# transformation kernel estimate (a kernel estimate of log x) is unstable.

set.seed(5)
x <- rexp(300)
fit <- shide(x, lower = 0)
fit

t <- seq(0, 4, length.out = 801)
f.kde    <- kde.trunc(x, lower = 0)     # Gaussian kernel estimate, set to zero below 0
f.transf <- kde.transf(x, lower = 0)    # transformation kernel estimate
plot(t, dexp(t), type = "l", col = col.true, ylim = c(0, 1.5), xlab = "x", ylab = "density",
     main = "4. Positive variable: Exp(1)")
lines(t, f.kde(t), col = col.kde, lwd = 2, lty = 2)
lines(t, f.transf(t), col = col.transf, lwd = 2, lty = 4)
lines(t, fit$f(t), col = col.shide, lwd = 2)
legend("topright", c("SHIDE", "kernel estimate", "transformation kernel estimate", "true density"),
       bty = "n", col = c(col.shide, col.kde, col.transf, col.true), lty = c(1, 2, 4, 1), lwd = c(2, 2, 2, 1))

# behaviour at the boundary (the true density is 1 at zero), and integrated squared errors
rbind(SHIDE = fit$f(c(0, 0.01, 0.05)), kernel = f.kde(c(0, 0.01, 0.05)),
      transformation = f.transf(c(0, 0.01, 0.05)), truth = dexp(c(0, 0.01, 0.05)))
c(SHIDE          = compute_ise(fit$f,    dexp, lower = 0, to = 40),
  kernel         = compute_ise(f.kde,    dexp, lower = 0, to = 40),
  transformation = compute_ise(f.transf, dexp, lower = 0, to = 40))


# ==============================================================================
# 5. A BOUNDED VARIABLE
# ==============================================================================
# Two bounds: `lower` and `upper`.  The estimate is zero outside the interval
# and integrates to one inside it.

set.seed(6)
x <- rbeta(300, 2, 5)
fit <- shide(x, lower = 0, upper = 1)
fit

t <- seq(0, 1, length.out = 801)
plot(t, dbeta(t, 2, 5), type = "l", col = col.true, ylim = c(0, 3), xlab = "x", ylab = "density",
     main = "5. Bounded variable: Beta(2, 5)")
lines(t, kde.trunc(x, 0, 1)(t), col = col.kde, lwd = 2, lty = 2)
lines(t, fit$f(t), col = col.shide, lwd = 2)
legend("topright", c("SHIDE", "kernel estimate", "true density"), bty = "n",
       col = c(col.shide, col.kde, col.true), lty = c(1, 2, 1), lwd = c(2, 2, 1))

fit$f(c(-0.1, 1.1))                     # zero outside the support
c(fit$cdf(0), fit$cdf(1))               # all the mass lies inside


# ==============================================================================
# 6. AN UPPER BOUND ONLY
# ==============================================================================

set.seed(7)
x <- 10 - rexp(300)                     # a variable that cannot exceed 10
fit <- shide(x, upper = 10)
t <- seq(5, 11, length.out = 801)
plot(t, dexp(10 - t), type = "l", col = col.true, ylim = c(0, 1.3), xlab = "x", ylab = "density",
     main = "6. Upper bound only")
lines(t, kde.gauss(x)(t), col = col.kde, lwd = 2, lty = 2)
lines(t, fit$f(t), col = col.shide, lwd = 2)
legend("topleft", c("SHIDE", "kernel estimate", "true density"), bty = "n",
       col = c(col.shide, col.kde, col.true), lty = c(1, 2, 1), lwd = c(2, 2, 1))
c(mass.above.10 = 1 - fit$cdf(10), density.at.10.5 = fit$f(10.5))


# ==============================================================================
# 7. HEAVY TAILS
# ==============================================================================
# The occupied bins fall into several segments; nothing has to be changed.

set.seed(8)
x <- rcauchy(1000)
fit <- shide(x)
c(min = min(x), max = max(x), segments = fit$nsegments, knots = fit$nknots)
t <- seq(-10, 10, length.out = 801)
plot(t, dcauchy(t), type = "l", col = col.true, xlab = "x", ylab = "density", main = "7. Cauchy sample")
lines(t, fit$f(t), col = col.shide, lwd = 2)
legend("topright", c("SHIDE", "true density"), bty = "n", col = c(col.shide, col.true), lwd = c(2, 1))
c(estimate = 1 - fit$cdf(10) + fit$cdf(-10), truth = 2 * pcauchy(-10))     # P(|X| > 10)


# ==============================================================================
# 8. OPTIONS
# ==============================================================================

set.seed(9)
x <- rmixnorm2(300)

# Bandwidth: any bandwidth for the Gaussian kernel is converted by shide.cfac()
shide(x)$h                              # Sheather-Jones (default)
shide(x, bw = "NR")$h                   # normal reference
shide(x, bw = bw.nrd0(x))$h             # a number: Gaussian-kernel bandwidth from any selector
shide(x, h = 1.2)$h                     # or the half-width of the noise itself
shide.cfac()                            # the conversion factor, 2.572 by default

# Kernel order k (1 to 6) and ratio tau of the bin width to the half-width
shide(x, k = 4)
shide(x, tau = 1)
shide.constants()                       # constants of the default configuration

# Bin width on a bounded support: theta = tau * h * (alpha-quantile of the
# distances to the boundary), alpha = 0.25 by default.  A smaller alpha gives
# narrower bins, which suits densities with a sharp mode near the boundary such
# as the lognormal; a larger alpha suits densities that are flat there, such as
# the exponential.  Mean integrated squared error (x 1000) over 50 samples:
set.seed(10)
alphas <- c(0.10, 0.25, 0.50)
mise <- function(rgen, dens) 1000 * rowMeans(replicate(50, {
  y <- rgen(200)
  sapply(alphas, function(a) compute_ise(shide(y, lower = 0, alpha = a)$f, dens, lower = 0, to = 3 * max(y) + 10))
}))
rbind(alpha = alphas, lognormal = mise(rlnorm, dlnorm), exponential = mise(rexp, dexp))


# ==============================================================================
# 9. REAL DATA
# ==============================================================================

op <- par(mfrow = c(1, 3))

# (a) Durations of eruptions of Old Faithful: real line, two modes
x <- faithful$eruptions
fit <- shide(x)
hist(x, breaks = 30, freq = FALSE, col = "grey92", border = "white", xlab = "duration (minutes)",
     main = "9a. Old Faithful")
lines(fit, col = col.shide, lwd = 2)
# modes and antimode: zeros of the derivative of the spline
g <- seq(1.5, 5.2, length.out = 2000)
i <- which(diff(sign(fit$f(g, deriv = 1))) != 0)
sapply(i, function(a) uniroot(function(u) fit$f(u, deriv = 1), g[a + 0:1])$root)

# (b) Peak accelerations of earthquakes: positive, many values near zero
x <- attenu$accel
fit <- shide(x, lower = 0)
hist(x, breaks = seq(0, 0.82, 0.02), freq = FALSE, col = "grey92", border = "white",
     xlim = c(-0.1, 0.6), xlab = "peak acceleration (g)", main = "9b. Peak accelerations")
t <- seq(-0.1, 0.6, length.out = 801)
lines(t, kde.gauss(x)(t), col = col.kde, lwd = 2, lty = 2)
lines(t, fit$f(t), col = col.shide, lwd = 2)
mean(pnorm(-x / bw.gauss(x)))           # mass that the kernel estimate puts below zero

# (c) Percentage of Catholics in 47 Swiss provinces: U-shaped on [0, 100].
#     The value 100 lies on the boundary and is moved inside by half the rounding unit.
x <- pmin(swiss$Catholic, 100 - 0.005)
fit <- shide(x, lower = 0, upper = 100)
hist(x, breaks = seq(0, 100, 5), freq = FALSE, col = "grey92", border = "white", xlim = c(-30, 130),
     ylim = c(0, 0.09), xlab = "per cent Catholic", main = "9c. Swiss provinces")
t <- seq(-30, 130, length.out = 1201)
lines(t, kde.gauss(x)(t), col = col.kde, lwd = 2, lty = 2)
lines(t, fit$f(t), col = col.shide, lwd = 2)
legend("top", c("SHIDE", "kernel estimate"), bty = "n", col = c(col.shide, col.kde), lty = c(1, 2), lwd = 2)
c(below.10 = fit$cdf(10), above.90 = 1 - fit$cdf(90))     # estimated shares of provinces

par(op)


#
