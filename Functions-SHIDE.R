
################################################################################
################################################################################
#  FUNCTIONS IN SHIDE
#  (SIMULATION AND HISTOGRAM INTERPOLATION FOR DENSITY ESTIMATION)
#
#  Version 2.0, December 2026
#
#  Reference:
#    N. Tenkorang, K. A. Ohene-Obeng and X. Su (2025).
#    "Kernel Density Estimation and Convolution Revisited."
#    arXiv:2510.19960 [stat.ME].  https://arxiv.org/abs/2510.19960
#
#  Only base R is required (packages stats and graphics; R >= 3.5.0).
#  Usage:  source("Functions-SHIDE.R");  fit <- shide(x);  plot(fit)
################################################################################
################################################################################
#
#  CONTENTS
#   1. Small utilities ................ expit(), logit()
#   2. Uniform-sum kernels ............ dkern(), pkern(), rkern(), rNoise()
#   3. Constants of the method ........ cardinal.spline(), shide.constants(),
#                                       shide.cfac()
#   4. Bandwidth ...................... bw.gauss()
#   5. The estimator .................. shide()
#   6. Working with a fitted object ... print(), summary(), plot(), lines(),
#                                       predict(), quantile(), dshide(),
#                                       pshide(), qshide(), rshide()
#   7. The effective kernel ........... shide.kernel()
#   8. Reference estimators ........... kde.gauss(), kde.trunc(), kde.reflect(),
#                                       kde.transf(), bw.reflect()
#   9. Accuracy ....................... compute_ise()
#  10. Test densities ................. r/d/p mixnorm2(), r/d tnorm()
#  11. Names kept from version 1 ...... predict.SHIDE()
#
#  THE METHOD IN BRIEF
#  SHIDE perturbs every observation m times, X'_ij = X_i + e_ij, with noise e_ij
#  from a polynomial kernel K_h supported on [-h, h]; bins the pseudo-data on a
#  grid of width theta; and interpolates the histogram heights at the bin
#  midpoints by a cubic spline.  Conditionally on the data the expected height
#  of a bin is available in closed form: it is the average of the kernel
#  estimate over the bin.  Using these expected heights removes the simulation
#  altogether.  The result, SHIDE_infinity (m = Inf, the default), is
#  deterministic, is cheaper to compute, and has smaller mean integrated squared
#  error than SHIDE with any finite m.  For a positive or bounded variable the
#  noise is added on the logarithmic or logit scale and the histogram is formed
#  on the original scale, which removes the boundary problems of kernel
#  estimators.
#
################################################################################


# ==============================================================================
# 1. SMALL UTILITIES
# ==============================================================================

expit <- function(x) plogis(x)        # inverse logit
logit <- function(p) qlogis(p)        # log(p / (1 - p))


# ==============================================================================
# 2. UNIFORM-SUM KERNELS
# ==============================================================================
# The kernel of order k is the density of (2/k) (U_1 + ... + U_k), where the U_i
# are independent Uniform(-1/2, 1/2): a piecewise polynomial of degree k - 1
# supported on [-1, 1].  k = 1 is the uniform kernel, k = 2 the triangular
# kernel, k = 3 the quadratic and k = 4 the cubic B-spline kernel.
#   dkern(u, k)  density K(u)
#   pkern(u, k)  distribution function
#   rkern(n, k)  random numbers
# Its variance is 1 / (3k) and int K^2 = 1/2, 2/3, 33/40, 302/315 for k = 1..4.

# density and distribution function of U_1 + ... + U_k (centred Irwin-Hall)
.dIH <- function(v, k) {
  if (k == 1) return(as.numeric(abs(v) < 0.5))
  x <- v + k / 2
  out <- numeric(length(x))
  for (j in 0:k) out <- out + (-1)^j * choose(k, j) * pmax(x - j, 0)^(k - 1)
  out <- out / factorial(k - 1)
  out[x <= 0 | x >= k] <- 0
  pmax(out, 0)
}
.pIH <- function(v, k) {
  x <- v + k / 2
  out <- numeric(length(x))
  for (j in 0:k) out <- out + (-1)^j * choose(k, j) * pmax(x - j, 0)^k
  out <- out / factorial(k)
  out[x <= 0] <- 0
  out[x >= k] <- 1
  pmin(pmax(out, 0), 1)
}

dkern <- function(u, k = 3) (k / 2) * .dIH(k * u / 2, k)
pkern <- function(u, k = 3) .pIH(k * u / 2, k)
rkern <- function(n, k = 3) (2 / k) * (rowSums(matrix(runif(n * k), ncol = k)) - k / 2)

# rNoise(): noise with half-width `bound` (the name used in version 1)
rNoise <- function(n, k = 3, bound = 1) bound * rkern(n, k)

.RK    <- function(k) (k / 2) * .dIH(0, 2 * k)     # int K(u)^2 du
.sigK2 <- function(k) 1 / (3 * k)                  # int u^2 K(u) du


# ==============================================================================
# 3. CONSTANTS OF THE METHOD
# ==============================================================================

# ------------------------------------------------------------------------------
# cardinal.spline(): the fundamental cubic spline L(u).
# L is the cubic spline with knots at the integers, L(0) = 1 and L(j) = 0 for
# every other integer j.  The SHIDE estimate is sum_r p_r L((x - b_r) / theta),
# where the p_r are the bin heights and the b_r the bin midpoints.
# ------------------------------------------------------------------------------
.rho    <- 2 - sqrt(3)                  # decay rate of L
.kappa2 <- (56 + 3 * sqrt(3)) / 70      # int L(u)^2 du = 0.8742

cardinal.spline <- function(u) {
  j <- floor(u)
  t <- u - j
  s <- numeric(length(u))
  for (i in -1:2) s <- s + (-.rho)^abs(j + i) * .dIH(t - i, 4)
  out <- sqrt(3) * s
  dim(out) <- dim(u)
  out
}

# G(d) = int L(u) L(u - d) du
.Gcorr <- function(d) vapply(d, function(dd) {
  e <- -3:3
  sum(.dIH(e, 8) * (-.rho)^abs(e - dd) * (3 * abs(e - dd) + 2 * sqrt(3)))
}, 0)

# density of sum_i a_i U_i with U_i ~ Uniform(-1/2, 1/2) and a_i > 0
.dsumunif <- function(x, a) {
  N <- length(a)
  A <- sum(a) / 2
  out <- numeric(length(x))
  for (s in 0:(2^N - 1)) {
    S <- bitwAnd(s, 2^(0:(N - 1))) > 0
    out <- out + (-1)^sum(S) * pmax(x + A - sum(a[S]), 0)^(N - 1)
  }
  out <- out / (factorial(N - 1) * prod(a))
  out[abs(x) >= A] <- 0
  pmax(out, 0)
}

# variance constant of SHIDE_infinity with bin width theta = tau * h
.Abar <- function(tau, k = 3) {
  if (tau == 0) return(.RK(k))
  if (isTRUE(all.equal(tau, 2 / k))) {               # default bins: closed form
    d <- -k:k
    return((k / 2) * sum(.Gcorr(d) * .dIH(d, 2 * k + 2)))
  }
  D <- ceiling((2 + tau) / tau)
  sum(.Gcorr(-D:D) * .dsumunif((-D:D) * tau, c(rep(2 / k, 2 * k), tau, tau)))
}
.Vtaum <- function(tau, m = Inf, k = 3) {
  if (tau == 0) return(.RK(k))
  (1 - 1 / m) * .Abar(tau, k) + .kappa2 / (m * tau)
}
.check.k <- function(k) {
  if (length(k) != 1 || !is.finite(k) || k != round(k) || k < 1 || k > 6)
    stop("the kernel order k must be an integer between 1 and 6")
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# shide.constants(): constants of SHIDE with kernel order k, bin width
# theta = tau * h and m pseudo-observations per data point.
#   sigma2.K, R.K   variance and int K^2 of the kernel
#   sigma2.tau      sigma2.K + tau^2 / 12   (smoothing by the kernel and by the bin)
#   V               variance constant: the integrated variance is V / (n h)
#   cfac            h = cfac * (bandwidth of a Gaussian-kernel estimate)
#   eff.kernel      minimal asymptotic MISE relative to the kernel estimate with
#                   the same kernel K (values below one favour SHIDE)
#   eff.gauss       the same, relative to the Gaussian-kernel estimate
# ------------------------------------------------------------------------------
shide.constants <- function(k = 3, tau = 2 / k, m = Inf) {
  .check.k(k)
  if (tau < 0) stop("tau must be nonnegative")
  s2 <- .sigK2(k) + tau^2 / 12
  V  <- .Vtaum(tau, m, k)
  c(k = k, tau = tau, m = m,
    sigma2.K = .sigK2(k), R.K = .RK(k), sigma2.tau = s2, V = V,
    cfac = (2 * sqrt(pi) * V / s2^2)^(1 / 5),
    eff.kernel = (sqrt(s2) * V / (sqrt(.sigK2(k)) * .RK(k)))^(4 / 5),
    eff.gauss  = (sqrt(s2) * V * 2 * sqrt(pi))^(4 / 5))
}

# ------------------------------------------------------------------------------
# shide.cfac(): the factor that converts a bandwidth b chosen for the Gaussian
# kernel into the half-width h of SHIDE,  h = shide.cfac(k, tau, m) * b.
# The default (k = 3, tau = 2/3, m = Inf) is 2.572.  tau = 0 gives the factor
# for the kernel alone (2.985 for k = 3), which is used on the transformed
# scale when the support is bounded.
# ------------------------------------------------------------------------------
shide.cfac <- function(k = 3, tau = 2 / k, m = Inf) {
  .check.k(k)
  (2 * sqrt(pi) * .Vtaum(tau, m, k) / (.sigK2(k) + tau^2 / 12)^2)^(1 / 5)
}


# ==============================================================================
# 4. BANDWIDTH
# ==============================================================================
# bw.gauss(): a bandwidth for the Gaussian kernel.
#   method = "SJ"  Sheather-Jones plug-in (stats::bw.SJ).  With heavy-tailed
#                  data the 1000 bins used by bw.SJ are too coarse and the
#                  selected bandwidth collapses, so the number of bins is
#                  increased until a bin is at most 1/25 of the
#                  normal-reference bandwidth.
#   method = "NR"  normal reference, 1.06 min(sd, IQR / 1.349) n^(-1/5).
# SHIDE needs no selector of its own: any bandwidth chosen for the Gaussian
# kernel is converted by shide.cfac().

bw.gauss <- function(x, method = c("SJ", "NR")) {
  method <- match.arg(method)
  n <- length(x)
  s <- min(sd(x), IQR(x) / 1.349)
  if (!is.finite(s) || s <= 0) s <- sd(x)
  nr <- 1.06 * s * n^(-1 / 5)
  if (method == "NR") return(nr)
  nb <- ceiling(25 * diff(range(x)) / nr)
  if (nb > 2^20) return(nr)
  b <- tryCatch(suppressWarnings(bw.SJ(x, nb = max(1000L, nb))), error = function(e) NA_real_)
  if (is.finite(b)) b else nr
}


# ==============================================================================
# 5. THE ESTIMATOR
# ==============================================================================

# transformation T, its inverse, and the local scale v = 1 / T'
.shide.transform <- function(lower, upper) {
  if (is.finite(lower) && is.finite(upper)) {
    list(type = "logit",
         T    = function(x) qlogis((x - lower) / (upper - lower)),
         Tinv = function(y) lower + (upper - lower) * plogis(y),
         v    = function(x) (x - lower) * (upper - x) / (upper - lower))
  } else if (is.finite(lower)) {
    list(type = "log",
         T    = function(x) log(x - lower),
         Tinv = function(y) lower + exp(y),
         v    = function(x) x - lower)
  } else {
    list(type = "identity",
         T    = function(x) x,
         Tinv = function(y) y,
         v    = function(x) rep(1, length(x)))
  }
}

# merge the integer intervals [a_i, b_i] into segments; intervals separated by
# at most `gap` empty bins are joined
.shide.merge <- function(a, b, gap) {
  o <- order(a)
  a <- a[o]
  b <- b[o]
  cm <- cummax(b)
  brk <- c(TRUE, a[-1] > cm[-length(cm)] + gap)
  list(start = a[brk], end = as.vector(tapply(b, cumsum(brk), max)))
}

# composite Simpson weights on a uniform grid with an even number of intervals
.simpson <- function(npts, dx) {
  w <- rep(c(2, 4), length.out = npts)
  w[c(1, npts)] <- 1
  w * dx / 3
}

# S(e) = sum_i P(e - y_i), P = distribution function of the kernel with half-width
# h, for a vector of bin edges e and sorted data y.  An edge meets only the
# observations within h of it; those below e - h contribute one each.
.shide.Sfun <- function(e, y, h, k) {
  lo <- findInterval(e - h, y)
  hi <- findInterval(e + h, y, left.open = TRUE)
  cnt <- pmax(hi - lo, 0L)
  S <- as.numeric(lo)
  if (sum(cnt) > 0) {
    e.id <- rep.int(seq_along(e), cnt)
    i.id <- rep.int(lo, cnt) + sequence(cnt)
    add <- rowsum(pkern((e[e.id] - y[i.id]) / h, k), e.id, reorder = FALSE)
    id <- as.integer(rownames(add))
    S[id] <- S[id] + add[, 1]
  }
  S
}

# integral of a function from the first node to every node of a uniform grid
# (Simpson's rule on pairs of intervals; exact for cubic pieces at even nodes)
.shide.cumint <- function(f, dx) {
  N <- length(f)
  i0 <- seq(1, N - 2, by = 2)
  whole <- (dx / 3) * (f[i0] + 4 * f[i0 + 1] + f[i0 + 2])
  even  <- c(0, cumsum(whole))
  half  <- (dx / 12) * (5 * f[i0] + 8 * f[i0 + 1] - f[i0 + 2])
  odd   <- pmin(pmax(even[-length(even)] + half, even[-length(even)]), even[-1])
  out <- numeric(N)
  out[seq(1, N, by = 2)] <- even
  out[seq(2, N, by = 2)] <- odd
  out
}

# The functions stored in a fitted object are built by the small factories below,
# so that they keep the spline and nothing else (in particular not the data).

# the spline: one natural cubic spline per segment [lo, hi], zero elsewhere
.shide.spline.fun <- function(spl, lo, hi) {
  force(spl); force(lo); force(hi)
  function(t, deriv = 0L) {
    t <- as.numeric(t)
    out <- numeric(length(t))
    out[is.na(t)] <- NA_real_
    s.id <- findInterval(t, lo)
    ok <- !is.na(s.id) & s.id >= 1L
    ok[ok] <- t[ok] <= hi[s.id[ok]]
    for (s in unique(s.id[ok])) {
      id <- ok & s.id == s
      out[id] <- spl[[s]](t[id], deriv = deriv)
    }
    out
  }
}

# the corrected estimate  scl * max(spline - xi, 0)  and its derivatives
.shide.density.fun <- function(f.raw, xi, scl) {
  force(f.raw); force(xi); force(scl)
  function(t, deriv = 0L) {
    v <- f.raw(t)
    if (deriv == 0L) return(scl * pmax(v - xi, 0))
    scl * f.raw(t, deriv = deriv) * (v > xi)
  }
}

# distribution function: a cubic Hermite interpolant H[[s]] on every segment,
# constant between segments; offset[s + 1] is the mass up to the end of segment s
.shide.cdf.fun <- function(H, lo, hi, offset) {
  force(H); force(lo); force(hi); force(offset)
  function(q) {
    q <- as.numeric(q)
    out <- numeric(length(q))
    out[is.na(q)] <- NA_real_
    s.id <- findInterval(q, lo)
    ok <- !is.na(s.id) & s.id >= 1L
    out[ok] <- offset[s.id[ok] + 1]
    ins <- ok
    ins[ok] <- q[ok] <= hi[s.id[ok]]
    for (s in unique(s.id[ins])) {
      id <- ins & s.id == s
      out[id] <- H[[s]](q[id])
    }
    pmin(pmax(out, 0), 1)
  }
}

# quantile function: bracket the quantile between two nodes of the tabulated
# distribution function, then Newton steps that are kept inside the bracket
.shide.quantile.fun <- function(cdf, f, node.x, node.F, tol) {
  force(cdf); force(f); force(node.x); force(node.F); force(tol)
  function(p) {
    p <- as.numeric(p)
    if (any(p < 0 | p > 1, na.rm = TRUE)) stop("probabilities must lie in [0, 1]")
    out <- rep(NA_real_, length(p))
    ok <- !is.na(p)
    out[ok & p <= 0] <- node.x[max(which(node.F <= 0))]
    out[ok & p >= 1] <- node.x[min(which(node.F >= 1))]
    id <- which(ok & p > 0 & p < 1)
    if (length(id) == 0) return(out)
    pp <- p[id]
    i <- pmin(pmax(findInterval(pp, node.F, left.open = TRUE), 1L), length(node.F) - 1L)
    a <- node.x[i]
    b <- node.x[i + 1]
    z <- a + (b - a) * ifelse(node.F[i + 1] > node.F[i], (pp - node.F[i]) / (node.F[i + 1] - node.F[i]), 0)
    for (it in 1:50) {
      Fz <- cdf(z)
      below <- Fz < pp
      a <- ifelse(below, z, a)
      b <- ifelse(below, b, z)
      d <- f(z)
      znew <- ifelse(d > 0, z - (Fz - pp) / d, (a + b) / 2)
      bad <- !is.finite(znew) | znew < a | znew > b
      znew[bad] <- (a[bad] + b[bad]) / 2
      done <- max(abs(znew - z)) < tol
      z <- znew
      if (done) break
    }
    out[id] <- z
    out
  }
}

# ------------------------------------------------------------------------------
# shide(): the SHIDE density estimate.
#
# Arguments
#   x        numeric vector of observations.
#   lower,   known bounds of the support; -Inf and Inf (the default) for a
#   upper    variable on the real line.  One finite bound: the noise is added
#            on the logarithmic scale.  Two finite bounds: on the logit scale.
#            All observations must lie strictly inside (lower, upper).
#   m        number of pseudo-observations per data point.  m = Inf (default)
#            gives SHIDE_infinity, the closed-form limit: no simulation, and
#            smaller mean integrated squared error than any finite m.  A finite
#            m gives the simulated version (set a seed to reproduce it).
#   k        order of the uniform-sum kernel, an integer from 1 to 6 (default 3).
#   h        half-width of the noise, on the transformed scale when the support
#            is bounded.  Chosen from `bw` when NULL.
#   theta    bin width on the original scale.  When NULL,
#              theta = tau * h                           on the real line,
#              theta = tau * h * quantile(v(x), alpha)   on bounded support,
#            where v(x) = x - lower (one bound) or
#            (x - lower)(upper - x) / (upper - lower) (two bounds).
#   bw       "SJ" (Sheather-Jones, default), "NR" (normal reference), or a
#            positive number: a bandwidth for the Gaussian kernel, which is
#            converted to h by shide.cfac().  For a bounded support the
#            bandwidth refers to the transformed data.  Ignored if h is given.
#   tau      ratio of the bin width to h (default 2 / k).
#   alpha    quantile of the local scales used on bounded support (default 0.25).
#   pad      number of empty bins added on each side of the occupied bins
#            (default 30, which makes the result equal to the cardinal-spline
#            interpolant to machine precision).
#   correct  if TRUE (default) the spline, which can be slightly negative in
#            the tails, is shifted down, truncated at zero and thus made a
#            density that integrates to one; this never increases the
#            integrated squared error.  (The integral is computed by Simpson's
#            rule on a fine grid, so that the estimate integrates to one up to
#            an error that is typically below 1e-5.)
#   n.grid   number of points of the evaluation grid stored in the result.
#
# Value: an object of class "shide", a list with components
#   x, y        an evaluation grid and the estimate on it (as for density())
#   f           the density estimate, a function: f(t), or f(t, deriv = 1) and
#               f(t, deriv = 2) for its first two derivatives
#   f.raw       the spline before the correction (integrates to one, linear in
#               the bin heights)
#   cdf         the distribution function of the estimate, a function
#   quantile    its quantile function
#   mean, sd    mean and standard deviation of the estimated distribution
#   n, m, k     sample size, number of pseudo-observations, kernel order
#   h, theta    half-width and bin width;  bw, cfac: the Gaussian-kernel
#               bandwidth and the conversion factor used (NA if h was given)
#   knots,      bin midpoints and bin heights: the estimate (before correction)
#   heights     is the natural cubic spline through these points
#   segments    the same, by segment (several segments arise with heavy tails)
#   nknots, nsegments, xi, scale (constants of the correction), lower, upper,
#   transform, correct, data.name, call
# ------------------------------------------------------------------------------
shide <- function(x, lower = -Inf, upper = Inf, m = Inf, k = 3, h = NULL, theta = NULL,
                  bw = "SJ", tau = 2 / k, alpha = 0.25, pad = 30L, correct = TRUE,
                  n.grid = 512L) {
  cl <- match.call()
  dname <- paste(deparse(substitute(x)), collapse = "")
  if (nchar(dname) > 40) dname <- paste0(substr(dname, 1, 37), "...")

  ## ---- checks -----------------------------------------------------------------
  x <- as.numeric(x)
  if (any(!is.finite(x))) {
    warning(sum(!is.finite(x)), " missing or infinite value(s) removed")
    x <- x[is.finite(x)]
  }
  n <- length(x)
  if (n < 2 || min(x) == max(x)) stop("need at least two distinct observations")
  .check.k(k)
  if (length(lower) != 1 || length(upper) != 1 || is.na(lower) || is.na(upper) || lower >= upper)
    stop("'lower' and 'upper' must be single numbers with lower < upper")
  if (any(x <= lower) || any(x >= upper))
    stop("all observations must lie strictly inside (lower, upper); ",
         "an observation on the boundary has to be moved inside first")
  if (!(identical(m, Inf) || (is.finite(m) && m >= 1 && m == round(m))))
    stop("m must be a positive integer or Inf")
  if (!is.null(h) && !(is.numeric(h) && length(h) == 1 && is.finite(h) && h > 0))
    stop("h must be a positive number")
  if (!is.null(theta) && !(is.numeric(theta) && length(theta) == 1 && is.finite(theta) && theta > 0))
    stop("theta must be a positive number")
  if (!(tau > 0) || !(alpha > 0 && alpha < 1)) stop("need tau > 0 and 0 < alpha < 1")
  pad <- as.integer(pad)
  if (pad < 2L) stop("pad must be at least 2")

  ## ---- upper bound only: estimate the density of upper - x on (0, Inf) ------------
  if (!is.finite(lower) && is.finite(upper)) {
    fit <- shide(upper - x, lower = 0, upper = Inf, m = m, k = k, h = h, theta = theta,
                 bw = bw, tau = tau, alpha = alpha, pad = pad, correct = correct,
                 n.grid = n.grid)
    return(.shide.reflect(fit, upper, cl, dname))
  }

  ## ---- step 1: transformation and smoothing parameters -----------------------------
  tr <- .shide.transform(lower, upper)
  bounded <- tr$type != "identity"
  y <- sort(tr$T(x))                                   # data on the scale of the noise
  b.gauss <- NA_real_
  cfac <- NA_real_
  if (is.null(h)) {
    if (is.numeric(bw)) {
      if (length(bw) != 1 || !is.finite(bw) || bw <= 0) stop("a numeric 'bw' must be a positive number")
      b.gauss <- bw
    } else {
      b.gauss <- bw.gauss(y, match.arg(bw, c("SJ", "NR")))
    }
    cfac <- shide.cfac(k, if (bounded) 0 else tau, m)
    h <- cfac * b.gauss
  }
  if (is.null(theta))
    theta <- if (bounded) tau * h * quantile(tr$v(x), alpha, names = FALSE) else tau * h

  ## ---- step 2: the grid.  Bin j is [origin + j theta, origin + (j + 1) theta) ---------
  origin <- if (bounded) lower else 0
  jmin <- if (bounded) 0 else -Inf
  jmax <- Inf
  if (tr$type == "logit") {                            # a whole number of bins on [lower, upper]
    B <- max(4L, round((upper - lower) / theta))
    theta <- (upper - lower) / B
    jmax <- B - 1
  }
  if (is.finite(m)) {                                  # simulate and count the pseudo-data
    xp <- tr$Tinv(rep(y, each = m) + h * rkern(n * m, k))
    jj <- pmin(pmax(floor((xp - origin) / theta), jmin), jmax)
    tb <- table(jj)
    occ <- as.numeric(names(tb))
    cnt <- as.numeric(tb)
    seg <- .shide.merge(occ, occ, 2 * pad)
  } else {                                             # bins reached by the kernel of each observation
    j0 <- pmax(floor((tr$Tinv(y - h) - origin) / theta), jmin)
    j1 <- pmin(floor((tr$Tinv(y + h) - origin) / theta), jmax)
    seg <- .shide.merge(j0, j1, 2 * pad)
  }

  ## ---- steps 3 and 4: bin heights, and a natural cubic spline on every padded segment --
  S <- length(seg$start)
  segs <- vector("list", S)
  for (s in seq_len(S)) {
    a <- max(seg$start[s] - pad, jmin)
    b <- min(seg$end[s] + pad, jmax)
    js <- a:b
    if (is.finite(m)) {                                # heights of the histogram of the pseudo-data
      p <- numeric(length(js))
      id <- occ >= a & occ <= b
      p[occ[id] - a + 1] <- cnt[id] / (n * m * theta)
    } else {                                           # expected heights: bin averages of the kernel estimate
      e <- origin + theta * (a:(b + 1))                # bin edges
      te <- suppressWarnings(tr$T(e))
      if (bounded) {
        te[e <= lower] <- -Inf
        if (is.finite(upper)) te[e >= upper] <- Inf
      }
      p <- diff(.shide.Sfun(te, y, h, k)) / (n * theta)
    }
    mids <- origin + theta * (js + 0.5)
    segs[[s]] <- list(lo = origin + theta * a, hi = origin + theta * (b + 1), knots = mids,
                      heights = p, spl = splinefun(mids, p, method = "natural"))
  }
  lo <- vapply(segs, function(z) z$lo, 0)
  hi <- vapply(segs, function(z) z$hi, 0)

  ## the spline (zero outside the padded segments)
  f.raw <- .shide.spline.fun(lapply(segs, function(z) z$spl), lo, hi)

  ## ---- step 5: truncate at zero and renormalize --------------------------------------
  ## nodes theta / 8 apart: Simpson's rule is exact on every cubic piece
  gx <- lapply(segs, function(z) seq(z$lo, z$hi, length.out = 8 * length(z$knots) + 1))
  gw <- unlist(lapply(gx, function(z) .simpson(length(z), theta / 8)))
  node.x <- unlist(gx)
  gf <- f.raw(node.x)
  xi <- 0
  scl <- 1
  if (correct) {
    mass <- function(z) sum(gw * pmax(gf - z, 0))
    mass0 <- mass(0)
    if (mass0 > 1 + 1e-10) {
      xi <- uniroot(function(z) mass(z) - 1, c(0, max(gf)), tol = 1e-12)$root
    } else if (mass0 > 0) {
      scl <- 1 / mass0
    }
  }
  f <- if (correct) .shide.density.fun(f.raw, xi, scl) else f.raw

  ## ---- distribution function, quantile function, mean and standard deviation ---------
  cdf <- qfun <- function(...) stop("available only for an estimate computed with correct = TRUE")
  mu <- sigma <- NA_real_
  if (correct) {
    fc <- scl * pmax(gf - xi, 0)
    len <- lengths(gx)
    first <- cumsum(c(1, len[-S]))
    cum <- vector("list", S)
    offset <- numeric(S + 1)
    for (s in seq_len(S)) {
      id <- first[s]:(first[s] + len[s] - 1)
      cum[[s]] <- offset[s] + .shide.cumint(fc[id], theta / 8)
      offset[s + 1] <- cum[[s]][len[s]]
    }
    total <- offset[S + 1]
    H <- lapply(seq_len(S), function(s) {              # monotone cubic Hermite interpolant
      id <- first[s]:(first[s] + len[s] - 1)
      Fs <- cum[[s]] / total
      slope <- diff(Fs) / (theta / 8)
      splinefunH(gx[[s]], Fs, m = pmin(fc[id] / total, 3 * pmin(c(Inf, slope), c(slope, Inf))))
    })
    cdf <- .shide.cdf.fun(H, lo, hi, offset / total)
    qfun <- .shide.quantile.fun(cdf, f, node.x, unlist(cum) / total, 1e-12 * theta)
    mu <- sum(gw * node.x * fc) / total
    sigma <- sqrt(sum(gw * (node.x - mu)^2 * fc) / total)
  }

  ## ---- evaluation grid: the occupied bins and three more on each side -----------------
  r <- range(unlist(lapply(segs, function(z) z$knots[z$heights > 0]))) + c(-3, 3) * theta
  if (is.finite(lower)) r[1] <- max(r[1], lower)
  if (is.finite(upper)) r[2] <- min(r[2], upper)
  xg <- seq(r[1], r[2], length.out = n.grid)

  structure(list(x = xg, y = f(xg), f = f, f.raw = f.raw, cdf = cdf, quantile = qfun,
                 mean = mu, sd = sigma,
                 n = n, m = m, k = k, h = h, theta = theta, bw = b.gauss, cfac = cfac,
                 lower = lower, upper = upper, transform = tr$type,
                 knots = unlist(lapply(segs, function(z) z$knots)),
                 heights = unlist(lapply(segs, function(z) z$heights)),
                 segments = lapply(segs, function(z) z[c("lo", "hi", "knots", "heights")]),
                 nknots = sum(vapply(segs, function(z) length(z$knots), 0L)), nsegments = S,
                 xi = xi, scale = scl, correct = correct, data.name = dname, call = cl),
            class = "shide")
}

# a fit to upper - x on (0, Inf), mapped back to x on (-Inf, upper)
.shide.reflect <- function(fit, upper, cl, dname) {
  flip <- function(g) { force(g); function(t, deriv = 0L) (-1)^deriv * g(upper - t, deriv = deriv) }
  G <- fit$cdf
  Q <- fit$quantile
  fit$f        <- flip(fit$f)
  fit$f.raw    <- flip(fit$f.raw)
  fit$cdf      <- function(q) 1 - G(upper - q)
  fit$quantile <- function(p) upper - Q(1 - p)
  fit$mean <- upper - fit$mean
  fit$x <- rev(upper - fit$x)
  fit$y <- rev(fit$y)
  fit$knots <- rev(upper - fit$knots)
  fit$heights <- rev(fit$heights)
  fit$segments <- rev(lapply(fit$segments, function(z)
    list(lo = upper - z$hi, hi = upper - z$lo, knots = rev(upper - z$knots), heights = rev(z$heights))))
  fit$lower <- -Inf
  fit$upper <- upper
  fit$data.name <- dname
  fit$call <- cl
  fit
}


# ==============================================================================
# 6. WORKING WITH A FITTED OBJECT
# ==============================================================================

print.shide <- function(x, digits = 4, ...) {
  version <- if (is.finite(x$m)) sprintf("simulated, m = %d", x$m) else "closed form, m = Inf"
  cat(sprintf("\nSHIDE density estimate (%s)\n\n", version))
  cat(sprintf("  Data: %s, n = %d;  support: (%s, %s)\n", x$data.name, x$n,
              format(x$lower, digits = digits), format(x$upper, digits = digits)))
  scale <- switch(x$transform, identity = "", log = " on the log scale", logit = " on the logit scale")
  cat(sprintf("  Kernel order k = %d;  half-width h = %s%s", x$k, format(x$h, digits = digits), scale))
  if (is.finite(x$bw))
    cat(sprintf("  (Gaussian bandwidth %s x %s)", format(x$bw, digits = digits), format(x$cfac, digits = digits)))
  cat(sprintf("\n  Bin width theta = %s;  cubic spline with %d knots in %d segment%s\n",
              format(x$theta, digits = digits), x$nknots, x$nsegments, if (x$nsegments > 1) "s" else ""))
  if (!x$correct) {
    cat("  No correction: the spline integrates to one but may be slightly negative\n\n")
  } else if (x$xi > 0) {
    cat(sprintf("  Corrected to a density: shifted down by %s and truncated at zero\n\n", format(x$xi, digits = 2)))
  } else {
    cat(sprintf("  Corrected to a density: truncated at zero and rescaled by %s\n\n", format(x$scale, digits = 6)))
  }
  invisible(x)
}

# summary(): mean, standard deviation and quantiles of the estimated distribution
summary.shide <- function(object, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), ...) {
  if (!object$correct) stop("available only for an estimate computed with correct = TRUE")
  out <- c(object$mean, object$sd, object$quantile(probs))
  names(out) <- c("mean", "sd", paste0(format(100 * probs, trim = TRUE), "%"))
  out
}

# plot(): the estimate over the occupied bins, or over xlim if it is given
plot.shide <- function(x, xlim = NULL, n = 512, add = FALSE, xlab = x$data.name, ylab = "Density",
                       main = "SHIDE density estimate", ...) {
  if (is.null(xlim)) xlim <- range(x$x)
  t <- seq(xlim[1], xlim[2], length.out = n)
  if (add) lines(t, x$f(t), ...) else plot(t, x$f(t), type = "l", xlab = xlab, ylab = ylab, main = main, ...)
  invisible(list(x = t, y = x$f(t)))
}

# lines(): add the estimate to the current plot, over the visible range
lines.shide <- function(x, n = 512, ...) {
  u <- par("usr")[1:2]
  if (par("xlog")) u <- 10^u
  t <- seq(u[1], u[2], length.out = n)
  lines(t, x$f(t), ...)
  invisible(list(x = t, y = x$f(t)))
}

# predict(): the estimate (deriv = 0) or its derivatives (deriv = 1, 2) at newdata
predict.shide <- function(object, newdata, deriv = 0L, ...) object$f(newdata, deriv = deriv)

# quantile(): quantiles of the estimated distribution
quantile.shide <- function(x, probs = seq(0, 1, 0.25), names = TRUE, ...) {
  q <- x$quantile(probs)
  if (names) names(q) <- paste0(format(100 * probs, trim = TRUE), "%")
  q
}

# density, distribution function, quantile function and random numbers of a fit,
# in the style of dnorm(), pnorm(), qnorm() and rnorm()
dshide <- function(x, fit) fit$f(x)
pshide <- function(q, fit) fit$cdf(q)
qshide <- function(p, fit) fit$quantile(p)
rshide <- function(n, fit) fit$quantile(runif(n))


# ==============================================================================
# 7. THE EFFECTIVE KERNEL
# ==============================================================================
# On the real line SHIDE_infinity is a kernel-type estimate with an explicit form,
#
#     f(x) = (1 / n) sum_i omega(x; X_i),
#     omega(x; y) = sum_r K_{h,theta}(b_r - y) L((x - b_r) / theta),
#
# where the b_r are the bin midpoints, K_{h,theta}(b_r - y) is the probability
# that y plus noise falls in bin r, divided by theta, and L is the cardinal
# cubic spline.  shide.kernel() returns the matrix of omega(x_a; y_b), for bins
# [j theta, (j + 1) theta) as used by shide(); the default bin width is
# theta = 2 h / k.  Hence, for a fit on the real line,
#     rowMeans(shide.kernel(t, x, fit$h, fit$theta, fit$k))  equals  fit$f.raw(t).

shide.kernel <- function(x, y, h, theta = 2 * h / k, k = 3) {
  out <- matrix(0, length(x), length(y))
  for (b in seq_along(y)) {
    j <- floor((y[b] - h) / theta):floor((y[b] + h) / theta)       # bins met by the kernel at y
    w <- diff(pkern((theta * c(j, max(j) + 1) - y[b]) / h, k)) / theta
    out[, b] <- cardinal.spline(outer(x, theta * (j + 0.5), "-") / theta) %*% w
  }
  out
}


# ==============================================================================
# 8. REFERENCE ESTIMATORS (for comparisons; Gaussian kernel, evaluated exactly)
# ==============================================================================
# Each function returns the estimate as a function of t.

# kernel estimate with the Gaussian kernel and bandwidth bw
kde.gauss <- function(x, bw = bw.gauss(x)) {
  force(bw)
  function(t) {
    out <- numeric(length(t))
    blk <- max(1, floor(4e6 / length(x)))
    for (a in seq(1, length(t), by = blk)) {
      id <- a:min(length(t), a + blk - 1)
      out[id] <- colMeans(dnorm(outer(x, t[id], "-"), sd = bw))
    }
    out
  }
}

# the same estimate, set to zero outside the support (no boundary correction)
kde.trunc <- function(x, lower = -Inf, upper = Inf, bw = bw.gauss(x)) {
  f <- kde.gauss(x, bw)
  function(t) ifelse(t >= lower & t <= upper, f(t), 0)
}

# Sheather-Jones bandwidth of the sample reflected at the finite bounds,
# rescaled to the original sample size
bw.reflect <- function(x, lower = -Inf, upper = Inf) {
  xa <- x
  q <- 1
  if (is.finite(lower)) { xa <- c(xa, 2 * lower - x); q <- q + 1 }
  if (is.finite(upper)) { xa <- c(xa, 2 * upper - x); q <- q + 1 }
  bw.gauss(xa, "SJ") * q^(1 / 5)
}

# reflection estimate: the kernel estimate folded back at the finite bounds
kde.reflect <- function(x, lower = -Inf, upper = Inf, bw = bw.reflect(x, lower, upper)) {
  f <- kde.gauss(x, bw)
  function(t) {
    v <- f(t)
    if (is.finite(lower)) v <- v + f(2 * lower - t)
    if (is.finite(upper)) v <- v + f(2 * upper - t)
    ifelse(t >= lower & t <= upper, v, 0)
  }
}

# transformation estimate: a kernel estimate of log(x - lower), or of the logit
# of (x - lower) / (upper - lower), transformed back to the original scale
kde.transf <- function(x, lower = -Inf, upper = Inf, bw = NULL) {
  if (!is.finite(lower)) stop("kde.transf() needs a finite lower bound")
  tr <- .shide.transform(lower, upper)
  y <- tr$T(x)
  f <- kde.gauss(y, if (is.null(bw)) bw.gauss(y) else bw)
  function(t) {
    out <- numeric(length(t))
    ok <- t > lower & t < upper
    out[ok] <- f(tr$T(t[ok])) / tr$v(t[ok])
    out
  }
}


# ==============================================================================
# 9. ACCURACY
# ==============================================================================
# compute_ise(): integrated squared error  int (fhat - f)^2  between two
# densities given as functions, by Simpson's rule.
#   Real line:       on [from, to], which must be given.
#   Bounded support: on an equally spaced grid on the transformed scale, which
#                    resolves any spike at a boundary; with one finite bound
#                    the upper limit `to` must be given.

compute_ise <- function(fhat, f, lower = -Inf, upper = Inf, from = NULL, to = NULL, n.grid = 6001) {
  if (n.grid %% 2 == 0) n.grid <- n.grid + 1
  if (!is.finite(lower) && !is.finite(upper)) {
    if (is.null(from) || is.null(to)) stop("give 'from' and 'to' for a density on the real line")
    t <- seq(from, to, length.out = n.grid)
    w <- .simpson(n.grid, t[2] - t[1])
  } else {
    if (!is.finite(lower)) stop("for an upper bound only, apply compute_ise() to upper - x")
    if (!is.finite(upper) && is.null(to)) stop("give the upper limit 'to'")
    tr <- .shide.transform(lower, upper)
    s <- seq(-30, if (is.finite(upper)) 30 else log(to - lower), length.out = n.grid)
    t <- tr$Tinv(s)
    w <- .simpson(n.grid, s[2] - s[1]) * tr$v(t)
  }
  sum(w * (fhat(t) - f(t))^2)
}


# ==============================================================================
# 10. TEST DENSITIES
# ==============================================================================

# mixture of two normal densities, pi N(mu1, sd1^2) + (1 - pi) N(mu2, sd2^2)
rmixnorm2 <- function(n, pi = 0.35, mu1 = -1, sd1 = 1, mu2 = 1, sd2 = 2)
  ifelse(runif(n) < pi, rnorm(n, mu1, sd1), rnorm(n, mu2, sd2))
dmixnorm2 <- function(x, pi = 0.35, mu1 = -1, sd1 = 1, mu2 = 1, sd2 = 2, log = FALSE) {
  f <- pi * dnorm(x, mu1, sd1) + (1 - pi) * dnorm(x, mu2, sd2)
  if (log) log(f) else f
}
pmixnorm2 <- function(q, pi = 0.35, mu1 = -1, sd1 = 1, mu2 = 1, sd2 = 2)
  pi * pnorm(q, mu1, sd1) + (1 - pi) * pnorm(q, mu2, sd2)

# normal distribution N(mean, sd^2) truncated to (lower, upper)
rtnorm <- function(n, mean = 0, sd = 1, lower = -Inf, upper = Inf) {
  pl <- pnorm((lower - mean) / sd)
  pu <- pnorm((upper - mean) / sd)
  mean + sd * qnorm(pl + runif(n) * (pu - pl))
}
dtnorm <- function(x, mean = 0, sd = 1, lower = -Inf, upper = Inf) {
  pl <- pnorm((lower - mean) / sd)
  pu <- pnorm((upper - mean) / sd)
  ifelse(x > lower & x < upper, dnorm(x, mean, sd) / (pu - pl), 0)
}


# ==============================================================================
# 11. NAMES KEPT FROM VERSION 1
# ==============================================================================
# predict.SHIDE(): the estimate at new x values, returned as list(x, y), which
# can be passed to lines().  New code can use predict(fit, x.new) or fit$f(x.new).

predict.SHIDE <- function(x.new, fit.shide) list(x = x.new, y = fit.shide$f(x.new))


#
