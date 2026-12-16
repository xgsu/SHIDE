# SHIDE

This repository provides the official R implementation of **SHIDE** (Simulation and Histogram
Interpolation for Density Estimation) and of its closed-form limit **SHIDE<sub>∞</sub>**, as
described in

> N. Tenkorang, K. A. Ohene-Obeng and X. Su (2025). *Kernel Density Estimation and Convolution
> Revisited.* arXiv:2510.19960 [stat.ME]. <https://arxiv.org/abs/2510.19960>

SHIDE reads a kernel density estimate as the density of an observation plus independent noise,
and takes this reading literally: every observation is perturbed *m* times with noise from a
polynomial kernel on a bounded interval, the pseudo-data are collected in a histogram, and the
histogram heights are interpolated by a cubic spline. The simulation can be integrated out.
Given the data, the expected height of a bin is the average of the kernel estimate over the bin,
which is available in closed form. Interpolating the expected heights gives SHIDE<sub>∞</sub>,
the default of `shide()`: it is deterministic, cheaper to compute, and more accurate than SHIDE
with any finite *m*. For a positive or bounded variable the noise is added on the logarithmic or
logit scale and the histogram is formed on the original scale.

## Quick start

Download `Functions-SHIDE.R`. Only base R is required.

```r
source("Functions-SHIDE.R")

x   <- rexp(300)                   # a positive variable
fit <- shide(x, lower = 0)         # SHIDE-infinity on (0, Inf); shide(x) for the real line,
fit                                #   shide(x, lower = a, upper = b) for an interval

plot(fit)                          # the estimate
fit$f(c(0, 0.5, 1))                # density at new points (a cubic spline)
fit$cdf(1)                         # distribution function
quantile(fit, c(0.25, 0.5, 0.75))  # quantiles
rshide(10, fit)                    # random numbers from the estimate
```

A step-by-step guide with figures is in [SHIDE-tutorial.md](SHIDE-tutorial.md), and short
examples are in [example.R](example.R).

## What SHIDE offers

### No boundary problems

For a density that is positive at the boundary, the ordinary kernel estimate is biased (at the
boundary it is about half of what it should be), and the transformation kernel estimate is
unstable next to the boundary. SHIDE<sub>∞</sub> is neither. The figure shows the three
estimates over 200 samples of size 200 from the exponential density: the mean estimate, the band
between the 10% and 90% points, and the true density (dashed).

![Three estimates of the exponential density near the boundary](SHIDE-tutorial_files/figure-gfm/boundary-bands-1.png)

### A closed form instead of a simulation

SHIDE<sub>∞</sub> gives the same answer every time, and its mean integrated squared error is
smaller than that of the simulated version for every *m* (by about 8% for *m* = 10 and 70% for
*m* = 1).

### A spline, not a table of values

The estimate is a cubic spline with a moderate number of knots, whatever the sample size. It is nonnegative and integrates to one, and its distribution
function, quantiles and first two derivatives come with the fit.

### The accuracy of a kernel estimate on the real line

With the same bandwidth selector, the mean integrated squared error of SHIDE<sub>∞</sub> is a
few per cent below that of the Gaussian kernel estimate. No bandwidth selector of its own is needed: any bandwidth chosen for the
Gaussian kernel is converted by a known constant.

### Limitations

SHIDE is not the best method in every situation. On the real line its gain over the kernel
estimate is small. On a bounded support the transformation kernel estimate is better when the
transformation makes the density nearly normal (the lognormal density), reflection is better
when the density is flat at the boundary, and the choice of the bin width is not yet automatic.
The tutorial shows these cases as well.

### Real data

The figure shows SHIDE<sub>∞</sub> and the kernel estimate, with the same bandwidth selector,
for three data sets that come with R: a variable far from any boundary, a positive variable with
many values near zero, and a percentage with most of its mass near 0 and 100.

![Three real data sets](SHIDE-tutorial_files/figure-gfm/real-data-figure-1.png)

## Files

| File | Content |
|---|---|
| `Functions-SHIDE.R` | The functions: `shide()` and its methods, the kernels, the bandwidth rule, reference estimators for comparisons, and a few test densities. Base R only. |
| `example.R` | Nine short examples: real line, the fitted object, closed form versus simulation, positive and bounded variables, heavy tails, options, real data. |
| `SHIDE-tutorial.md` | A step-by-step guide with figures: how SHIDE<sub>∞</sub> is computed, why the simulation is not needed, comparisons with kernel estimates, real data, options and limitations. |
| `SHIDE-tutorial.Rmd` | The R Markdown source of the guide; knitting takes one to two minutes. |
| `SHIDE-tutorial.html` | The same guide as a single web page, for reading in a browser. |
| `SHIDE-tutorial_files/` | The figures of the guide. |
| `R01-Simulation.R` | The simulation study of the article (real line and bounded support). The competitors use the packages `KernSmooth` and `logspline`. |
| `LICENSE` | GNU General Public License, version 3. |

## Main arguments of `shide()`

| Argument | Meaning | Default |
|---|---|---|
| `x` | the observations | |
| `lower`, `upper` | known bounds of the support | `-Inf`, `Inf` |
| `m` | pseudo-observations per data point; `Inf` gives the closed form | `Inf` |
| `k` | order of the uniform-sum kernel of the noise (1 to 6) | `3` |
| `bw` | `"SJ"`, `"NR"`, or a bandwidth for the Gaussian kernel, which is converted to the half-width `h` of the noise | `"SJ"` |
| `h`, `theta` | half-width of the noise and bin width, to set them directly | from `bw` |
| `alpha` | controls the bin width on a bounded support | `0.25` |
| `correct` | truncate the spline at zero and renormalize it | `TRUE` |

## Reproducing the simulation study

With the settings at the top of `R01-Simulation.R` (1000 and 500 replications, sample sizes 50,
200 and 1000) the script reproduces the two simulation tables of the article, for the real line
and for bounded support. This takes about an hour and a half on one core; the header of the
script explains how to run a shorter version.

## Changes from the first version

The code was rewritten for the revised article. Users of the first version should note the
following.

- `shide()` now computes SHIDE<sub>∞</sub> by default (`m = Inf`). A finite `m` gives the
  simulated version.
- The bounds are called `lower` and `upper` (formerly `LB` and `UB`).
- The bin width is tied to the half-width of the noise; the number of classes of the histogram
  is no longer an argument.
- The half-width is obtained from a bandwidth for the Gaussian kernel (argument `bw`). The rule
  based on nearest-neighbour spacings (`method.bound`, `bound()`, `bound.opt()`) has been
  withdrawn, because it is not asymptotically equivalent to the optimal bandwidth.
- Negative values of the spline are removed by a shift and truncation (`correct = TRUE`), not by
  interpolating square roots.
- The result is an object of class `"shide"` with `print()`, `plot()`, `lines()`, `predict()`,
  `quantile()` and `summary()` methods. `predict.SHIDE()` and `rNoise()` are kept under their
  old names; `compute_mise()` is replaced by `compute_ise()`.
- The packages `tidyverse`, `data.table`, `truncnorm` and `pracma` are no longer needed.

## Citation

```bibtex
@misc{tenkorang2025kerneldensityestimationconvolution,
      title={Kernel Density Estimation and Convolution Revisited},
      author={Nicholas Tenkorang and Kwesi Appau Ohene-Obeng and Xiaogang Su},
      year={2025},
      eprint={2510.19960},
      archivePrefix={arXiv},
      primaryClass={stat.ME},
      url={https://arxiv.org/abs/2510.19960},
}
```

## License

GNU General Public License, version 3; see `LICENSE`.
