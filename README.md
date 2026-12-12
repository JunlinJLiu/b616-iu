# b616

An R package for the Indiana University PBHL-B 616 statistical computing group project. Start with floating-point accuracy, use one QR fit for regression and spline smoothing, then compare deterministic and simulation-based estimates of an integral.

## Calculation functions for contributors

The package owns its numerical algorithms. It uses R's vector arithmetic, elementary functions, reductions, interval lookup and matrix products. The standard stats and splines packages supply independent checks and example data generators. A caller can pass any matching IID sampler to the Monte Carlo methods.

| Calculation | Entry point | Example use |
| --- | --- | --- |
| Factor and solve a dense design | `factor_qr(X)`, `solve_qr(factor, Y)` | Fit several response columns with one decomposition. |
| Build a spline basis | `bspline_basis(x, knots, boundary, compact = TRUE)` | Return the active columns and weights per observation. |
| Regression and smoothing scores | `qr_fit(X, y, D, lambda)` | Fit ordinary or penalized least squares and compute leverage, LOOCV and GCV. |
| Numerical reduction | `sample_variance(x)`, `log_sum_exp(x)`, `normalize_log_weights(x)` | Compare stable variance estimators, combine log likelihoods or normalize proposal weights. |
| Bracketed root and deterministic integration | `bisect_root(f, lower, upper)`, `quad_integrate(f, lower, upper)` | Solve a continuous score equation or integrate on a finite interval. |
| Streaming simulation | `mc_expect(draw, f)`, `importance_integral(f, draw, density)` | Bound the draw batch size and estimate Monte Carlo uncertainty. |

```r
library(b616)
x <- seq(0, 1, length.out = 40)
B <- bspline_basis(x, c(.25, .5, .75), boundary = c(0, 1))
F <- factor_qr(B)
coefs <- solve_qr(F, cbind(sine = sin(2*pi*x), cosine = cos(2*pi*x)))
dim(coefs)  # seven coefficients by two responses
```

The package is a foundation for the [20-chapter plan](development/PLAN.md). The plan identifies implemented functionality and the next course modules that can reuse it.

## Start with the early chapters

After installation, run `source("development/early-chapters.R")` from the package directory. Its HW1 variance experiment gives 2.5 by centering and 0 by raw-moment subtraction on the same five observations. Its HW2 example constructs a cubic B-spline basis, fits a sequence of second-difference penalties and prints effective degrees of freedom, LOOCV and GCV side by side. See [the development plan](development/PLAN.md) for the full 20-chapter map and the proposed work for Chapters 8-12.

## Integration and simulation

Homework 4 integrates `x * sin(x)` over `[0, pi]` by quadrature. Homework 5 estimates the same integral by importance sampling. Its exact value, pi, gives both methods a reference.

```r
library(b616)
f <- function(x) x * sin(x)
q <- quad_integrate(f, 0, pi, method = "romberg")
set.seed(616)
s <- importance_integral(f, function(n) runif(n, 0, pi),
                         function(x) rep(1 / pi, length(x)), n = 20000)
c(exact = pi, quadrature = q$estimate, importance = s$estimate)
q$diagnostics
s$diagnostics$mc_se
```

The quadrature indicator tracks the change under refinement. The Monte Carlo SE estimates run-to-run variation over IID samples. Each help page documents its assumptions, parameters and return fields.

## Install and check

The project ZIP contains the editable `b616/` directory, the checked source tarball, and a PDF function reference. After extraction, set your R working directory to the folder containing the tarball and run:

```r
install.packages("b616_0.3.0.tar.gz", repos = NULL, type = "source")
```

With R on PATH, run these commands from the **parent** of the extracted `b616/` directory. The numerical runtime uses base R. Generated help pages and exports are included.

```text
R CMD build b616
R CMD check b616_0.3.0.tar.gz
R CMD INSTALL b616_0.3.0.tar.gz
```

Use `R CMD check --no-manual b616_0.3.0.tar.gz` on machines without LaTeX. From inside the package, an RStudio user can run `install.packages(".", repos = NULL, type = "source")`. Then load the package and run the example above. For the new methods, open `?sample_variance` and `?qr_fit`.

## Work as a group

| File | Use |
| --- | --- |
| [Development plan](development/PLAN.md) | Pick an independent workstream, its inputs and its acceptance test. |
| [Numerical design](development/DESIGN.md) | Find the formulas, stopping rules, parameter choices, complexity and toolchain. |
| [Development log](development/DEVLOG.md) | Read design decisions and verified results, then append a decision for each material change. |
| [Kernel benchmark](development/kernel-benchmark.R) | Compare block solves with repeated QR and the compiled reference, then measure compact spline storage. |
| [Integration and MC benchmark](development/benchmark.R) | Reproduce work counts, compare a full-vector baseline, and record local timings. |

`R/` contains the interfaces and kernels, `tests/` holds installed-package reference checks, and `man/` contains generated help. Group development notes travel in the source checkout and project ZIP. The R installation tarball contains the runtime package, help and tests.
