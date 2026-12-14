# b616

**b616** is an R package for numerical linear algebra, statistical modeling,
integration and simulation. You can use its functions individually or combine
them to build a model. For example, you can construct a spline basis, choose
a smoothing penalty by cross-validation and inspect the fitted curve.

The package is written in R. It uses `stats`, which ships with R, and
`splines` for reference checks in the test suite.

## Installation

From the directory containing the source archive, run the following in R.

```r
install.packages("b616_0.5.0.tar.gz", repos = NULL, type = "source")
```

To install from a local checkout, run `R CMD INSTALL .` in a terminal from
the package directory containing `DESCRIPTION`.

## Quick start

Estimate the probability that a standard normal variable falls between
zero and one. Pass the density function to `gauss_integrate()` and compare
the result with the normal cumulative distribution function.

```r
library(b616)

area <- gauss_integrate(dnorm, 0, 1, n = 16)
c(quadrature = area$estimate, reference = pnorm(1) - pnorm(0))
# quadrature  reference
#  0.3413447  0.3413447
```

## Fit a penalized spline

The example below uses the `cars` data included with R. It models stopping
distance as a smooth function of speed. The basis and curvature penalty
must use the same knots and boundaries.

```r
library(b616)

x <- cars$speed
y <- cars$dist
knots <- c(8, 12, 16, 20)
X <- bspline_basis(x, knots, range(x))
D <- curvature_factor(knots, range(x))

model <- tune_penalty(X, y, D, grid = 10^seq(-3, 5, by = 0.5),
                      criterion = "gcv")
model$estimate
head(model$diagnostics$scores)

fit <- model$diagnostics$fit
i <- order(x)
plot(x, y, xlab = "Speed (mph)", ylab = "Stopping distance (ft)")
lines(x[i], fit$diagnostics$fitted[i], col = "steelblue", lwd = 2)
```

`model$estimate` is the penalty that minimizes generalized cross-validation
over the supplied grid. The selected fit contains the coefficients in
`fit$estimate` and the fitted values, residuals and leverages in
`fit$diagnostics`.

## Find a function

| Task | Functions |
| --- | --- |
| Factor a matrix or solve a least squares problem | `factor_qr()`, `solve_qr()`, `qr_fit()` |
| Find roots or minimize a function | `bisect_root()`, `solve_root()`, `minimize_fn()` |
| Smooth data or estimate a density | `bspline_basis()`, `tune_penalty()`, `local_fit()`, `kernel_density()` |
| Explore or classify observations | `pca_fit()`, `kmeans_fit()`, `regression_tree()`, `svm_linear()` |
| Integrate a function | `quad_integrate()`, `gauss_integrate()`, `importance_integral()` |
| Fit a mixture model by EM | `mixture_weights()`, `gaussian_em()` |
| Estimate uncertainty or simulate draws | `bootstrap()`, `jackknife()`, `mh_sample()`, `gibbs_sample()` |

## Results and help

Many functions return a `b616_result` object. Print it for a summary,
check `status` for the stopping condition and inspect `diagnostics` for
method-specific details. The unit of `n_eval` depends on the method. For
example, `gauss_integrate()` counts evaluation points and `tune_penalty()`
counts candidate penalties.

Lower-level functions return objects you can reuse directly.
For example, `factor_qr(X)` returns a factorization that `solve_qr()`
can apply to several responses with the same design matrix.

Run `help(package = "b616")` for the function index or `?tune_penalty`
for arguments, return values and examples.

## License

All rights reserved. See [LICENSE](LICENSE) for details.
