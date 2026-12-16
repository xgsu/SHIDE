SHIDE step by step
================
N. Tenkorang, K. A. Ohene-Obeng and X. Su
December 2026

- [1. What SHIDE is](#1-what-shide-is)
- [2. Quick start](#2-quick-start)
- [3. The closed form, step by step](#3-the-closed-form-step-by-step)
  - [Steps 1 and 2: smoothing parameters and
    grid](#steps-1-and-2-smoothing-parameters-and-grid)
  - [Step 3: expected heights](#step-3-expected-heights)
  - [Step 4: cubic spline](#step-4-cubic-spline)
  - [Step 5: a small correction](#step-5-a-small-correction)
  - [An explicit formula](#an-explicit-formula)
- [4. Why the simulation is not
  needed](#4-why-the-simulation-is-not-needed)
- [5. On the real line](#5-on-the-real-line)
  - [Accuracy](#accuracy)
  - [What the fitted object offers](#what-the-fitted-object-offers)
- [6. Positive and bounded variables](#6-positive-and-bounded-variables)
  - [The boundary problem](#the-boundary-problem)
  - [Other shapes](#other-shapes)
  - [A small simulation study](#a-small-simulation-study)
  - [One bound only, at the top](#one-bound-only-at-the-top)
- [7. Heavy tails](#7-heavy-tails)
- [8. Real data](#8-real-data)
  - [Eruptions of Old Faithful](#eruptions-of-old-faithful)
  - [Peak accelerations of
    earthquakes](#peak-accelerations-of-earthquakes)
  - [Catholic population of Swiss
    provinces](#catholic-population-of-swiss-provinces)
- [9. Options](#9-options)
  - [Bandwidth](#bandwidth)
  - [Kernel order, bin width and the simulated
    version](#kernel-order-bin-width-and-the-simulated-version)
  - [The bin width on a bounded
    support](#the-bin-width-on-a-bounded-support)
- [10. Computing time and
  limitations](#10-computing-time-and-limitations)
- [Reference](#reference)

This document explains how to use the functions in `Functions-SHIDE.R`,
what they compute, and where the method helps. It accompanies the
article *Kernel Density Estimation and Convolution Revisited*
([arXiv:2510.19960](https://arxiv.org/abs/2510.19960)). Everything below
runs in base R; knitting the document takes one to two minutes, most of
it in a few small simulation studies whose sizes are set at the top of
their chunks. Shorter examples are collected in `example.R`, and
`R01-Simulation.R` reproduces the simulation study of the article.

``` r
source("Functions-SHIDE.R")
```

# 1. What SHIDE is

A kernel density estimate has a simple probabilistic reading: it is the
density of an observation drawn at random from the sample, plus
independent noise. SHIDE (Simulation and Histogram Interpolation for
Density Estimation) takes this reading literally. Every observation
$X_i$ is perturbed $m$ times with noise from a polynomial kernel
supported on $[-h, h]$, the $nm$ pseudo-observations are collected in a
histogram with bin width $\theta$, and the histogram heights are
interpolated at the bin midpoints by a cubic spline.

The simulation turns out to be unnecessary. Given the data, the expected
height of the bin with edges $e_r < e_{r+1}$ is known exactly,

$$
\bar p_r = \frac{1}{n \theta} \sum_{i=1}^{n} \left[ P\left(\frac{e_{r+1} - X_i}{h}\right) - P\left(\frac{e_r - X_i}{h}\right) \right] ,
$$

where $P$ is the distribution function of the kernel. This is the
average of the kernel estimate over the bin. Interpolating the expected
heights instead of the simulated ones gives the estimator that we call
SHIDE<sub>∞</sub>, because it is the limit of SHIDE as $m \to \infty$.
It is deterministic, it is cheaper to compute, and by the Rao–Blackwell
argument its mean integrated squared error (MISE) is smaller than that
of SHIDE with any finite $m$. It is the default of `shide()`, and it is
what this document is mostly about.

Three properties make the estimator useful in practice. The first is its
form: the estimate is a cubic spline with a moderate number of knots, so
that its distribution function, quantiles and derivatives come with it.
The second is its accuracy on the real line, which is that of a kernel
estimate, with a slightly smaller MISE. The third, and the most
important one, concerns variables with a bounded support. There the
noise is added on the logarithmic or logit scale and the histogram is
formed on the original scale, which removes both the boundary bias of
the ordinary kernel estimate and the instability of the transformation
kernel estimate.

# 2. Quick start

A call to `shide()` needs only the data. The example uses a sample from
the mixture $0.35 N(-1, 1) + 0.65 N(1, 4)$, which is also one of the
test densities of the article.

``` r
set.seed(1)
x <- rmixnorm2(500)
fit <- shide(x)
fit
```

    #> 
    #> SHIDE density estimate (closed form, m = Inf)
    #> 
    #>   Data: x, n = 500;  support: (-Inf, Inf)
    #>   Kernel order k = 3;  half-width h = 1.324  (Gaussian bandwidth 0.5148 x 2.572)
    #>   Bin width theta = 0.8827;  cubic spline with 78 knots in 1 segment
    #>   Corrected to a density: shifted down by 5.5e-06 and truncated at zero

The printout shows the two smoothing parameters. The half-width $h$ of
the noise is obtained from a bandwidth chosen for the Gaussian kernel
(Sheather–Jones by default), multiplied by a known constant, here 2.572;
the bin width is $\theta = 2h/3$. The estimate is a cubic spline with 78
knots, of which 60 are the empty bins added at the two ends. The fitted
object contains the estimate as a function, together with its
distribution function and quantile function.

``` r
fit$f(c(-1, 0, 1))                    # the density estimate at three points
```

    #> [1] 0.2029 0.1886 0.1443

``` r
fit$cdf(0)                            # estimated P(X <= 0); the true value is 0.495
```

    #> [1] 0.5067

``` r
quantile(fit, c(0.1, 0.5, 0.9))       # estimated quantiles
```

    #>      10%      50%      90% 
    #> -2.25654 -0.03557  3.13615

``` r
c(knots = fit$nknots, mean = fit$mean, sd = fit$sd)
```

    #>   knots    mean      sd 
    #> 78.0000  0.2308  2.1371

The figures in this document share a few colours and helper functions,
which are defined once. To keep the document readable, the code that
draws the figures with several panels is not shown; it is in
`SHIDE-tutorial.Rmd`.

``` r
col.shide  <- "#257de0"    # SHIDE: blue, solid
col.kde    <- "#f47230"    # kernel estimate: orange, dashed
col.transf <- "#00b894"    # transformation kernel estimate: green, dot-dash
ink <- "#191919"; ink2 <- "#666666"

fig.par <- function(mfrow = c(1, 1), ...)
  par(mfrow = mfrow, mar = c(3.4, 4.3, 2, 0.7), mgp = c(2.2, 0.6, 0), tcl = -0.3, las = 1,
      bty = "n", col.axis = ink2, col.lab = ink2, col.main = ink, fg = "#c2c2c2",
      cex.main = 1, font.main = 1, ...)
canvas <- function(xlim, ylim, xlab = "x", ylab = "density", main = "", ...) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = "", main = main,
       xaxs = "i", yaxs = "i", ...)
  title(ylab = ylab, line = 3)
  abline(h = axTicks(2)[-1], col = "#e7e7e7")
}
truth <- function(t, y) {             # a true density: grey wash with a thin outline
  polygon(c(t[1], t, t[length(t)]), c(0, y, 0), col = adjustcolor(ink2, 0.13), border = NA)
  lines(t, y, col = ink2, lwd = 1)
}
key <- function(pos, labels, col, lty = 1, lwd = 2, ...)
  legend(pos, legend = labels, col = col, lty = lty, lwd = lwd, bty = "n", text.col = ink,
         cex = 0.85, seg.len = 2.6, ...)
```

``` r
t <- seq(-8, 10, length.out = 601)
fig.par()
canvas(c(-8, 10), c(0, 0.25))
truth(t, dmixnorm2(t))
lines(t, fit$f(t), col = col.shide, lwd = 2)
rug(x, col = ink2, ticksize = 0.02, lwd = 0.5)
key("topright", c(expression(SHIDE[infinity]), "true density"), c(col.shide, ink2), lwd = c(2, 1))
```

<img src="SHIDE-tutorial_files/figure-gfm/quick-plot-1.png" alt="SHIDE estimate of the normal mixture density from 500 observations, close to the true density."  />

# 3. The closed form, step by step

This section carries out the computation by hand for a small sample and
checks the result against `shide()`. There are five steps.

## Steps 1 and 2: smoothing parameters and grid

The noise has a polynomial kernel $K$ on $[-1, 1]$, the density of the
scaled sum of $k$ independent uniform variables; the default $k = 3$ is
the quadratic B-spline. Its half-width is $h = c \times b$, where $b$ is
a bandwidth for the Gaussian kernel and the factor $c = 2.572$ converts
it to the scale of SHIDE. The bins have width $\theta = 2h/k$ and edges
at the multiples of $\theta$, so that the grid depends on the data only
through $h$.

``` r
set.seed(2026)
x <- sort(rmixnorm2(60))
n <- length(x); k <- 3

b <- bw.gauss(x, "SJ")                # Sheather-Jones bandwidth for the Gaussian kernel
h <- shide.cfac(k) * b                # half-width of the noise
theta <- 2 * h / k                    # bin width
c(b = b, cfac = shide.cfac(k), h = h, theta = theta)
```

    #>      b   cfac      h  theta 
    #> 0.6931 2.5721 1.7828 1.1885

``` r
## bins [j theta, (j + 1) theta) reached by the kernels, and 30 empty bins on each side
j <- (floor((min(x) - h) / theta) - 30):(floor((max(x) + h) / theta) + 30)
edges <- theta * c(j, max(j) + 1)
mids  <- theta * (j + 0.5)
```

## Step 3: expected heights

Simulation would now generate $m$ pseudo-observations
$X_i + \varepsilon_{ij}$ per data point and count them in the bins. The
expected count is available without simulating: the probability that
$X_i + \varepsilon$ falls in a bin is a difference of the kernel
distribution function `pkern()` at the two bin edges.

``` r
P <- sapply(edges, function(e) sum(pkern((e - x) / h, k)))    # sum_i P((e - X_i) / h)
p <- diff(P) / (n * theta)                                    # expected heights
sum(p) * theta                                                # the heights integrate to one
```

    #> [1] 1

Each height is the average over its bin of the kernel estimate with
kernel $K$ and bandwidth $h$, as a numerical check confirms.

``` r
kde.K <- function(t) sapply(t, function(u) mean(dkern((u - x) / h, k)) / h)
r <- which.max(p)                                             # the tallest bin
c(height = p[r], bin.average = integrate(kde.K, edges[r], edges[r + 1])$value / theta)
```

    #>      height bin.average 
    #>      0.2091      0.2091

## Step 4: cubic spline

The heights are interpolated at the bin midpoints by a natural cubic
spline. Thanks to the empty bins on both sides, the result agrees to
machine precision with the cardinal spline interpolant that is used in
the theory.

``` r
S <- splinefun(mids, p, method = "natural")
```

## Step 5: a small correction

A cubic spline through nonnegative heights can dip slightly below zero
where the heights drop to zero. The spline is therefore shifted down by
a small constant $\xi$, truncated at zero, and thus turned into a
density that integrates to one; this correction never increases the
integrated squared error. The constant is tiny, and `shide()` reports
it.

``` r
fit <- shide(x)
t <- seq(-8, 11, length.out = 2001)
c(min.of.spline = min(S(t)), xi = fit$xi)
```

    #> min.of.spline            xi 
    #>    -1.488e-03     7.196e-05

``` r
c(spline = max(abs(S(t) - fit$f.raw(t))),                     # hand computation against shide()
  final  = max(abs(pmax(S(t) - fit$xi, 0) - fit$f(t))))
```

    #>   spline    final 
    #> 2.22e-16 2.22e-16

The hand computation and `shide()` agree. The three panels below show
the steps: the kernels placed at the observations and their average, the
kernel estimate; the expected heights, each of which averages the kernel
estimate over a bin; and the spline through the heights.

<img src="SHIDE-tutorial_files/figure-gfm/steps-figure-1.png" alt="Three panels: kernels at the observations and their average; expected bin heights as bin averages of the kernel estimate; the cubic spline through the heights with the true density."  />

## An explicit formula

Because every step is linear in the data, the estimate before the
correction can be written as an average over the observations,

$$
\tilde f_\infty(x) = \frac{1}{n} \sum_{i=1}^{n} \omega(x; X_i) ,
$$

exactly as a kernel estimate $n^{-1}\sum_i K_h(x - X_i)$, with the
kernel replaced by an *effective kernel* $\omega$. The function
`shide.kernel()` evaluates it, and the average reproduces the spline.

``` r
t0 <- c(-2, 0, 1.5, 4)
rbind(formula = rowMeans(shide.kernel(t0, x, h, theta, k)), spline = fit$f.raw(t0))
```

    #>           [,1]  [,2]  [,3]    [,4]
    #> formula 0.1746 0.167 0.119 0.02978
    #> spline  0.1746 0.167 0.119 0.02978

The effective kernel is close to the noise kernel smoothed over one bin.
It depends slightly on where the observation lies within its bin, and it
has small negative lobes, which is why the estimate can be slightly
negative before the correction. These lobes are also the reason why the
variance of SHIDE<sub>∞</sub> is a little smaller than that of the
kernel estimate with the same kernel.

``` r
u <- seq(-3.4, 3.4, length.out = 681)                 # h = 1, theta = 2/3
fig.par()
canvas(c(-3.4, 3.4), c(-0.1, 1.45), xlab = "(x - y) / h", ylab = "h times kernel")
abline(h = 0, col = "#c2c2c2")
lines(u, dkern(u), col = ink2, lwd = 1.5, lty = 3)
lines(u, shide.kernel(u + 1/3, 1/3, 1)[, 1], col = col.shide, lwd = 2)
lines(u, shide.kernel(u + 2/3, 2/3, 1)[, 1], col = "#84b9f3", lwd = 2, lty = 2)
key("topright", c("observation at a bin midpoint", "observation at a bin edge", "noise kernel K"),
    c(col.shide, "#84b9f3", ink2), lty = c(1, 2, 3), lwd = c(2, 2, 1.5))
```

<img src="SHIDE-tutorial_files/figure-gfm/effective-kernel-1.png" alt="The effective kernel of SHIDE for an observation at a bin midpoint and at a bin edge, with the noise kernel."  />

# 4. Why the simulation is not needed

The original SHIDE simulates the pseudo-data, and `shide(x, m = 10)`
still does so. The simulated estimate is random: two runs on the same
data give two different curves. The left panel below shows twenty runs
with $m = 10$ for one sample of size 200, and the closed-form estimate,
which is their conditional mean.

The right panel reports a small simulation study: the MISE of SHIDE with
$m$ pseudo-observations per data point, relative to SHIDE<sub>∞</sub>,
estimated from `R` samples of size 200. The curve is the asymptotic
value from the article. With $m = 10$ the simulated version loses about
eight per cent, and with $m = 1$ about seventy per cent. No finite $m$
does better than the closed form, and the closed form is also the
fastest to compute.

``` r
R <- 300                                      # number of samples; reduce for a faster run
ms <- c(1, 2, 5, 10, 20, 50)
ise.of <- function(fit) compute_ise(fit$f, dmixnorm2, from = -13, to = 15, n.grid = 1401)
set.seed(10)
ise <- matrix(NA, R, length(ms) + 1, dimnames = list(NULL, c("Inf", ms)))
for (r in 1:R) {
  x <- rmixnorm2(200)
  b <- bw.gauss(x)
  ise[r, 1] <- ise.of(shide(x, bw = b))                               # closed form
  for (i in seq_along(ms)) ise[r, i + 1] <- ise.of(shide(x, bw = b, m = ms[i]))
}
ratio <- colMeans(ise[, -1]) / mean(ise[, 1])
se <- apply(ise[, -1] - ise[, 1], 2, sd) / sqrt(R) / mean(ise[, 1])
round(rbind(MISE.relative.to.closed.form = ratio, standard.error = se), 3)
```

    #>                                  1     2     5    10    20    50
    #> MISE.relative.to.closed.form 1.714 1.327 1.170 1.076 1.042 1.015
    #> standard.error               0.045 0.030 0.018 0.013 0.009 0.006

<img src="SHIDE-tutorial_files/figure-gfm/simulation-figure-1.png" alt="Left: twenty simulated SHIDE estimates scatter around the closed-form estimate. Right: the MISE of the simulated version relative to the closed form decreases from about 1.7 at m = 1 to 1.02 at m = 50."  />

# 5. On the real line

## Accuracy

On the real line SHIDE<sub>∞</sub> is a close relative of the kernel
estimate, and the two curves are usually hard to tell apart. The
comparison below uses the same Sheather–Jones bandwidth for both
estimators, rescaled to each kernel, so that the difference is due to
the estimators alone.

``` r
set.seed(3)
x <- rmixnorm2(500); b <- bw.gauss(x)
fit <- shide(x, bw = b)
t <- seq(-8, 10, length.out = 601)
fig.par()
canvas(c(-8, 10), c(0, 0.25))
truth(t, dmixnorm2(t))
lines(t, kde.gauss(x, b)(t), col = col.kde, lwd = 2, lty = 2)
lines(t, fit$f(t), col = col.shide, lwd = 2)
key("topright", c(expression(SHIDE[infinity]), "Gaussian kernel estimate", "true density"),
    c(col.shide, col.kde, ink2), lty = c(1, 2, 1), lwd = c(2, 2, 1))
```

<img src="SHIDE-tutorial_files/figure-gfm/real-line-figure-1.png" alt="SHIDE and the Gaussian kernel estimate for a mixture sample are almost identical and close to the true density."  />

Over repeated samples SHIDE<sub>∞</sub> has a slightly smaller MISE. The
gain is small, a few per cent, but it is systematic: it comes from the
interpolation step and agrees with the theory, which gives an asymptotic
ratio of 0.961 for the default settings.

``` r
R <- 400
set.seed(20)
models <- list(`N(0,1)`         = list(r = rnorm,     d = dnorm,     from = -9,  to = 9),
               `normal mixture` = list(r = rmixnorm2, d = dmixnorm2, from = -13, to = 15))
tab <- NULL
for (nm in names(models)) {
  M <- models[[nm]]
  ISE <- function(f) compute_ise(f, M$d, from = M$from, to = M$to, n.grid = 1401)
  ise <- t(replicate(R, {
    x <- M$r(200)
    b <- bw.gauss(x)
    c(kde = ISE(kde.gauss(x, b)), shide = ISE(shide(x, bw = b)$f))
  }))
  tab <- rbind(tab, data.frame(
    model = nm, n = 200,
    `kernel estimate` = 1e4 * mean(ise[, "kde"]),
    `SHIDE` = 1e4 * mean(ise[, "shide"]),
    ratio = mean(ise[, "shide"]) / mean(ise[, "kde"]),
    `s.e. of ratio` = sd(ise[, "shide"] - ise[, "kde"]) / sqrt(R) / mean(ise[, "kde"]),
    check.names = FALSE))
}
knitr::kable(tab, digits = c(0, 0, 2, 2, 3, 3),
             caption = "Mean integrated squared error (times 10,000) on the real line.")
```

| model          |   n | kernel estimate | SHIDE | ratio | s.e. of ratio |
|:---------------|----:|----------------:|------:|------:|--------------:|
| N(0,1)         | 200 |           39.55 | 37.93 | 0.959 |         0.002 |
| normal mixture | 200 |           24.83 | 24.23 | 0.976 |         0.002 |

Mean integrated squared error (times 10,000) on the real line.

We do not suggest that these few per cent are a reason to replace the
kernel estimate. The practical advantages of SHIDE<sub>∞</sub> on the
real line lie in the form of the result.

## What the fitted object offers

The standard kernel estimate is returned as a table of values on a grid.
SHIDE returns a cubic spline with a moderate number of knots, however
large the sample, and the spline is a density: it is nonnegative and
integrates to one.

``` r
c(n = fit$n, knots = fit$nknots)
```

    #>     n knots 
    #>   500    78

``` r
integrate(fit$f, min(fit$knots), max(fit$knots), rel.tol = 1e-8)
```

    #> 1 with absolute error < 5.5e-09

The distribution function and the quantile function are part of the
object, in the style of `pnorm()` and `qnorm()`, and so are the first
two derivatives of the density. Random numbers from the estimated
density are drawn by inversion.

``` r
pshide(c(-2, 0, 2), fit)                      # distribution function ...
```

    #> [1] 0.1129 0.5164 0.8067

``` r
pmixnorm2(c(-2, 0, 2))                        # ... and the truth
```

    #> [1] 0.09895 0.49502 0.79898

``` r
qshide(c(0.05, 0.5, 0.95), fit)               # quantiles
```

    #> [1] -2.6048 -0.0915  3.7124

``` r
fit$cdf(qshide(0.95, fit))                    # the two functions are inverse to each other
```

    #> [1] 0.95

``` r
fit$f(c(-1, 1), deriv = 1)                    # first derivative of the density
```

    #> [1]  0.002579 -0.007034

``` r
set.seed(4); summary(rshide(10000, fit))      # random numbers from the estimate
```

    #>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    #>  -6.403  -1.268  -0.092   0.179   1.547   6.116

``` r
summary(fit)                                  # mean, sd and quantiles of the estimate
```

    #>    mean      sd      5%     25%     50%     75%     95% 
    #>  0.1904  1.9629 -2.6048 -1.2656 -0.0915  1.5592  3.7124

Section 8 uses the derivative to locate the modes of a real data set.

# 6. Positive and bounded variables

This is where SHIDE differs most from the kernel estimate. If the
variable is known to lie in $(a, \infty)$ or in $(a, b)$, the bounds are
passed as `lower` and `upper`. The noise is then added to $\log(x - a)$
or to the logit of $(x - a)/(b - a)$, so that every pseudo-observation
stays inside the support, and the histogram is formed on the original
scale.

## The boundary problem

The exponential density is the standard test case, because it is largest
at the boundary. Two common estimates fail there in opposite ways. The
ordinary kernel estimate ignores the boundary: half of each kernel near
zero falls on the negative axis, so the estimate at zero is about half
of what it should be. The transformation kernel estimate, a kernel
estimate of $\log x$ transformed back, respects the boundary but is
unstable next to it, because the back-transformation divides by $x$.

The next chunk computes the three estimates for 200 samples of size 200,
and the figure shows the average estimate and the band between the 10%
and 90% points, against the true density.

``` r
R <- 200
set.seed(30)
tg <- seq(0, 3, length.out = 301)
est <- array(NA, c(3, R, length(tg)), list(c("kde", "transf", "shide"), NULL, NULL))
for (r in 1:R) {
  x <- rexp(200)
  est["kde", r, ]    <- kde.trunc(x, lower = 0)(tg)        # kernel estimate, zero below 0
  est["transf", r, ] <- kde.transf(x, lower = 0)(tg)       # kernel estimate of log x
  est["shide", r, ]  <- shide(x, lower = 0)$f(tg)          # SHIDE on (0, Inf)
}
round(rbind(`mean estimate at x = 0`     = apply(est[, , 1], 1, mean),
            `mean estimate at x = 0.01`  = apply(est[, , 2], 1, mean),
            `sd of estimate at x = 0.01` = apply(est[, , 2], 1, sd)), 2)
```

    #>                             kde transf shide
    #> mean estimate at x = 0     0.45   0.00  1.05
    #> mean estimate at x = 0.01  0.47   1.02  1.04
    #> sd of estimate at x = 0.01 0.07   0.64  0.21

<img src="SHIDE-tutorial_files/figure-gfm/boundary-bands-1.png" alt="Mean and 10 to 90 per cent band of three estimates of the exponential density over 200 samples: the kernel estimate is biased at zero, the transformation estimate is very variable near zero, SHIDE follows the true density."  />

The kernel estimate is biased at the boundary. The transformation
estimate is very variable next to it and drops to zero at the boundary
point itself. SHIDE<sub>∞</sub> follows the true density up to the
boundary with a moderate spread. The reason is the histogram: the height
of the first bin is simply the share of the smoothed mass that falls
into it, a bounded and stable quantity.

## Other shapes

The next figure shows single samples of size 300 from four densities:
the exponential, a gamma density that vanishes at the boundary, a beta
density on the unit interval, and a normal density truncated to
$(-1, 0.5)$, which is positive at both ends. The integrated squared
error of each estimate for the sample shown is given in the legend.
Where the true density vanishes at the boundary, as for the gamma and
beta densities, SHIDE does not force the estimate to zero there, and the
kernel estimate is a serious competitor.

<img src="SHIDE-tutorial_files/figure-gfm/bounded-figure-1.png" alt="SHIDE, kernel and transformation estimates for single samples from the exponential, gamma, beta and truncated normal densities."  />

## A small simulation study

Single samples can mislead, so the table reports mean integrated squared
errors over repeated samples for the five bounded-support models of the
article. Besides the two estimates above it includes the reflection
estimate, which folds the kernel estimate back at the boundary. The
integrated squared error is computed on the transformed scale, which
resolves spikes at a boundary.

``` r
R <- 200                                      # the article uses 500
models <- list(
  `Exp(1)`           = list(L = 0,  U = Inf, r = function(n) rexp(n),      d = dexp),
  `Gamma(2,1)`       = list(L = 0,  U = Inf, r = function(n) rgamma(n, 2), d = function(t) dgamma(t, 2)),
  `Lognormal(0,1)`   = list(L = 0,  U = Inf, r = function(n) rlnorm(n),    d = dlnorm),
  `Truncated normal` = list(L = -1, U = 0.5, r = function(n) rtnorm(n, 0, 3, -1, 0.5),
                                             d = function(t) dtnorm(t, 0, 3, -1, 0.5)),
  `Beta(2,5)`        = list(L = 0,  U = 1,   r = function(n) rbeta(n, 2, 5),
                                             d = function(t) dbeta(t, 2, 5)))
set.seed(50)
res <- sapply(models, function(M) {
  ise <- replicate(R, {
    x <- M$r(200)
    f <- list(Kernel         = kde.trunc(x, M$L, M$U),
              Reflection     = kde.reflect(x, M$L, M$U),
              Transformation = kde.transf(x, M$L, M$U),
              SHIDE          = shide(x, M$L, M$U)$f)
    sapply(f, compute_ise, f = M$d, lower = M$L, upper = M$U, to = 3 * max(x) + 10,
           n.grid = 2001)
  })
  1000 * rowMeans(ise)
})
knitr::kable(t(res), digits = 2, caption = "Mean integrated squared error (times 1000), n = 200.")
```

|                  | Kernel | Reflection | Transformation | SHIDE |
|:-----------------|-------:|-----------:|---------------:|------:|
| Exp(1)           |  26.31 |       7.28 |          56.14 |  7.75 |
| Gamma(2,1)       |   5.14 |       9.71 |           5.83 |  4.21 |
| Lognormal(0,1)   |  13.08 |      27.06 |           7.35 | 15.55 |
| Truncated normal |  21.52 |       3.63 |          47.76 | 13.93 |
| Beta(2,5)        |  28.84 |      64.59 |          34.93 | 26.29 |

Mean integrated squared error (times 1000), n = 200.

The table tells the whole story, including the part that does not favour
SHIDE. For the exponential density SHIDE<sub>∞</sub> and reflection are
the two best methods, and the difference between them is within the
simulation error. For the gamma density SHIDE<sub>∞</sub> has the
smallest error, and for the beta density it is on a par with the kernel
estimate and ahead of the others. Whenever the density is positive at a
boundary it improves greatly on the transformation estimate, here by
factors of 7 (exponential) and 3.4 (truncated normal). It is not the
best method for the lognormal density, for which the logarithm is the
ideal transformation and the default bins of SHIDE are too wide, or for
the nearly uniform truncated normal density, which is the ideal case for
reflection. Section 9 shows how the bin width can be adapted, and
Section 10 returns to these limitations.

## One bound only, at the top

A variable with an upper bound and no lower bound is handled by `upper`
alone; the method is then applied to `upper - x`.

``` r
set.seed(60)
x <- 10 - rgamma(300, 2)                             # a variable that cannot exceed 10
fit <- shide(x, upper = 10)
c(density.at.9 = fit$f(9), density.above.10 = fit$f(10.5), mass.below.10 = fit$cdf(10))
```

    #>     density.at.9 density.above.10    mass.below.10 
    #>           0.3427           0.0000           1.0000

# 7. Heavy tails

Heavy-tailed data need no special treatment. The occupied bins then fall
into several segments, separated by long empty stretches; a spline is
fitted to each segment, and the cost is proportional to the number of
occupied bins and not to the range of the data. A Cauchy sample of size
1000 illustrates this.

``` r
set.seed(70)
x <- rcauchy(1000)
fit <- shide(x)
c(min = min(x), max = max(x), segments = fit$nsegments, knots = fit$nknots)
```

    #>      min      max segments    knots 
    #>   -207.2    268.4      6.0    706.0

``` r
c(estimate = 1 - fit$cdf(10) + fit$cdf(-10), truth = 2 * pcauchy(-10))     # P(|X| > 10)
```

    #> estimate    truth 
    #>  0.06887  0.06345

``` r
t <- seq(-10, 10, length.out = 801)
fig.par()
canvas(c(-10, 10), c(0, 0.36))
truth(t, dcauchy(t))
lines(t, fit$f(t), col = col.shide, lwd = 2)
key("topright", c(expression(SHIDE[infinity]), "Cauchy density"), c(col.shide, ink2), lwd = c(2, 1))
```

<img src="SHIDE-tutorial_files/figure-gfm/heavy-tails-1.png" alt="SHIDE estimate of the Cauchy density from 1000 observations, shown between -10 and 10."  />

Because the result is a function and not a table of values, no
evaluation grid has to be chosen. With heavy tails this matters in
practice: `density(x)` spreads its 512 grid points over the whole range
of the sample, so that the spacing of the grid can exceed the bandwidth,
and the limits `from` and `to` then have to be set by hand.

``` r
d <- density(x)
c(bandwidth = d$bw, grid.spacing = diff(d$x)[1])
```

    #>    bandwidth grid.spacing 
    #>       0.3475       0.9347

# 8. Real data

Three data sets that come with R illustrate the three types of support.

## Eruptions of Old Faithful

The durations of 272 eruptions are bimodal and far from any boundary.
SHIDE<sub>∞</sub> and the kernel estimate with the same bandwidth
selector agree closely. The derivative of the spline locates the two
modes and the antimode between them, and the distribution function gives
the share of short eruptions.

``` r
x <- faithful$eruptions
fit.f <- shide(x)
d1 <- function(u) fit.f$f(u, deriv = 1)                      # derivative of the estimate
g <- seq(1.5, 5.2, length.out = 2000)
i <- which(diff(sign(d1(g))) != 0)                           # where the derivative changes sign
z <- sapply(i, function(a) uniroot(d1, g[a + 0:1], tol = 1e-10)$root)
data.frame(location = z, density = fit.f$f(z),
           type = ifelse(fit.f$f(z, deriv = 2) < 0, "mode", "antimode"))
```

    #>   location density     type
    #> 1    1.894 0.52396     mode
    #> 2    2.972 0.03123 antimode
    #> 3    4.433 0.59326     mode

``` r
fit.f$cdf(z[2])                                              # share of short eruptions
```

    #> [1] 0.3547

## Peak accelerations of earthquakes

The data set `attenu` contains 182 peak accelerations measured at
stations in California. An acceleration is positive, and many values are
close to zero. The kernel estimate puts part of its mass on negative
accelerations, five per cent with the Sheather–Jones bandwidth and nine
per cent with the default bandwidth of `density()`, and it
underestimates the density near zero accordingly.

``` r
x <- attenu$accel
fit.a <- shide(x, lower = 0)
below <- function(b) mean(pnorm(-x / b))                     # kernel mass below zero
c(SJ = below(bw.gauss(x)), default = below(bw.nrd0(x)), SHIDE = fit.a$cdf(0))
```

    #>      SJ default   SHIDE 
    #> 0.05083 0.09323 0.00000

``` r
rbind(empirical = quantile(x, c(0.25, 0.5, 0.75)), SHIDE = fit.a$quantile(c(0.25, 0.5, 0.75)))
```

    #>               25%    50%    75%
    #> empirical 0.04425 0.1130 0.2193
    #> SHIDE     0.04112 0.1073 0.2221

## Catholic population of Swiss provinces

The variable `Catholic` of the data set `swiss` is the percentage of
Catholics in 47 provinces in 1888. Most provinces are almost entirely
Protestant or almost entirely Catholic, so the distribution is U-shaped
on the interval from 0 to 100. One province is recorded as 100; an
observation on the boundary has to be moved inside the support, here by
half the rounding unit. The kernel estimate puts a good part of its mass
on impossible values, below 0 or above 100 (17 per cent with the
Sheather–Jones bandwidth, a third with the default bandwidth), and it
flattens both peaks.

``` r
x <- pmin(swiss$Catholic, 100 - 0.005)
fit.s <- shide(x, lower = 0, upper = 100)
outside <- function(b) mean(pnorm(-x / b)) + mean(pnorm((x - 100) / b))    # kernel mass outside
c(SJ = outside(bw.gauss(x)), default = outside(bw.nrd0(x)))
```

    #>      SJ default 
    #>  0.1682  0.3358

``` r
rbind(empirical = c(`below 10%` = mean(x < 10), `above 90%` = mean(x > 90)),
      SHIDE     = c(fit.s$cdf(10), 1 - fit.s$cdf(90)))
```

    #>           below 10% above 90%
    #> empirical    0.4255    0.3191
    #> SHIDE        0.3930    0.2978

<img src="SHIDE-tutorial_files/figure-gfm/real-data-figure-1.png" alt="SHIDE and kernel estimates with histograms for the Old Faithful eruptions, the peak accelerations and the percentage of Catholics in Swiss provinces."  />

# 9. Options

## Bandwidth

SHIDE has the same bias–variance structure as a kernel estimate and
needs no bandwidth selector of its own. Any bandwidth chosen for the
Gaussian kernel can be used, after multiplication by the factor returned
by `shide.cfac()`. The argument `bw` accepts `"SJ"` (Sheather–Jones, the
default), `"NR"` (normal reference) or a number; alternatively the
half-width `h` can be given directly. For a bounded support these
quantities refer to the transformed data.

``` r
set.seed(80)
x <- rmixnorm2(300)
c(SJ      = shide(x)$h,                       # default
  NR      = shide(x, bw = "NR")$h,            # normal reference
  own.bw  = shide(x, bw = bw.nrd0(x))$h,      # any other bandwidth for the Gaussian kernel
  given.h = shide(x, h = 1.2)$h)
```

    #>      SJ      NR  own.bw given.h 
    #>   1.173   1.679   1.426   1.200

``` r
shide.constants()                             # constants of the default configuration
```

    #>          k        tau          m   sigma2.K        R.K sigma2.tau          V       cfac 
    #>     3.0000     0.6667        Inf     0.1111     0.8250     0.1481     0.6970     2.5721 
    #> eff.kernel  eff.gauss 
    #>     0.9804     0.9606

The last line lists the constants of the default configuration. The
entries `eff.kernel` and `eff.gauss` are the asymptotic MISE of
SHIDE<sub>∞</sub> relative to the kernel estimate with the same kernel
and with the Gaussian kernel.

## Kernel order, bin width and the simulated version

The kernel order `k` (an integer from 1 to 6, default 3) and the ratio
`tau` of the bin width to the half-width (default $2/k$) rarely need to
be changed. Wider bins reduce the asymptotic variance a little further
but make the estimate depend on the position of the grid, and the
default is a deliberate compromise. A finite `m` gives the simulated
version; a seed makes it reproducible.

``` r
rbind(default = unlist(shide(x)[c("h", "theta", "nknots")]),
      `k = 4` = unlist(shide(x, k = 4)[c("h", "theta", "nknots")]),
      `tau = 1` = unlist(shide(x, tau = 1)[c("h", "theta", "nknots")]))
```

    #>             h  theta nknots
    #> default 1.173 0.7817     79
    #> k = 4   1.402 0.7012     81
    #> tau = 1 1.015 1.0152     74

``` r
set.seed(1); f1 <- shide(x, m = 10)
set.seed(1); f2 <- shide(x, m = 10)
identical(f1$y, f2$y)
```

    #> [1] TRUE

## The bin width on a bounded support

On a bounded support the bin width is a second smoothing parameter. The
default is $\theta = (2h/k) \times q_\alpha$, where $q_\alpha$ is the
$\alpha$-quantile of the distances $x_i - a$ (or of
$(x_i - a)(b - x_i)/(b - a)$ for an interval) and $\alpha = 0.25$.
Narrow bins suit densities with a sharp feature near the boundary, wide
bins suit densities that are flat there, and no single value of $\alpha$
is best for all densities. The lognormal and the exponential density
pull in opposite directions.

``` r
R <- 100
set.seed(90)
alphas <- c(0.10, 0.25, 0.50)
study <- function(r, d) rowMeans(replicate(R, {
  x <- r(200)
  sapply(alphas, function(a) {
    fit <- shide(x, lower = 0, alpha = a)
    compute_ise(fit$f, d, lower = 0, to = 3 * max(x) + 10, n.grid = 2001)
  })
}))
tab <- 1000 * rbind(`Lognormal(0,1)` = study(rlnorm, dlnorm), `Exp(1)` = study(rexp, dexp))
colnames(tab) <- paste("alpha =", alphas)
knitr::kable(tab, digits = 2, caption =
  "Mean integrated squared error (times 1000) of SHIDE for three bin widths, n = 200.")
```

|                | alpha = 0.1 | alpha = 0.25 | alpha = 0.5 |
|:---------------|------------:|-------------:|------------:|
| Lognormal(0,1) |        5.78 |        14.53 |       34.74 |
| Exp(1)         |       12.40 |         7.92 |        3.91 |

Mean integrated squared error (times 1000) of SHIDE for three bin
widths, n = 200.

If the density is believed to have a sharp mode close to the boundary, a
smaller `alpha` (or a bin width `theta` given directly) is the better
choice. A reliable automatic rule is an open problem.

# 10. Computing time and limitations

Apart from sorting the data, the cost of SHIDE<sub>∞</sub> grows in
proportion to the sample size. The timings below are for the machine on
which this document was knitted. The fit to a million observations is a
spline with fewer than two hundred knots, and the cost of evaluating it
does not depend on the sample size.

``` r
set.seed(100)
tg <- seq(-5, 8, length.out = 1e5)
tab <- t(sapply(c(1e4, 1e5, 1e6), function(n) {
  x <- rmixnorm2(n)
  b <- bw.gauss(x)
  fit <- shide(x, bw = b)
  c(n = n, `seconds to fit` = system.time(shide(x, bw = b))[["elapsed"]], knots = fit$nknots,
    `seconds for 100,000 evaluations` = system.time(fit$f(tg))[["elapsed"]])
}))
tab <- data.frame(tab, check.names = FALSE)
tab$n <- format(tab$n, big.mark = ",", scientific = FALSE)
knitr::kable(tab, digits = c(0, 2, 0, 3), align = "r")
```

|         n | seconds to fit | knots | seconds for 100,000 evaluations |
|----------:|---------------:|------:|--------------------------------:|
|    10,000 |           0.01 |    97 |                           0.005 |
|   100,000 |           0.05 |   126 |                           0.009 |
| 1,000,000 |           1.10 |   179 |                           0.006 |

The fast Fourier transform behind `density()` is quicker still for very
large samples, because it bins the data first; SHIDE<sub>∞</sub> uses
every observation exactly.

Some limitations should be kept in mind. On the real line the gain in
accuracy over the kernel estimate is small. On a bounded support
SHIDE<sub>∞</sub> is not uniformly best: the transformation estimate is
better when the transformation happens to make the density nearly
normal, as for the lognormal, and reflection is better when the density
is flat at the boundary. The bin width on a bounded support has no
reliable data-driven rule yet. All observations must lie strictly inside
the support, so that values recorded exactly on a boundary have to be
moved inside first. Finally, the functions are for a single variable; a
product version for two or three variables is described in the article
but is not implemented here.

# Reference

N. Tenkorang, K. A. Ohene-Obeng and X. Su (2025). *Kernel Density
Estimation and Convolution Revisited*. arXiv:2510.19960 \[stat.ME\].
<https://arxiv.org/abs/2510.19960>

``` r
sessionInfo()$R.version$version.string
```

    #> [1] "R version 4.3.3 (2024-02-29)"
