# b616

Statistical computing methods for Indiana University PBHL-B 616. Version 0.5.0 has 66 exported functions. The package runs with R and its bundled stats package. Reference tests also use splines. No compiler or downloaded data are needed for the examples or package checks.

## Install

From the directory containing the release archive, run the following in a fresh R session.

```r
install.packages("b616_0.5.0.tar.gz", repos = NULL, type = "source")
library(b616)
packageVersion("b616")
```

For an editable checkout, run `install.packages(".", repos = NULL, type = "source")` from the directory containing DESCRIPTION. Restart an existing R session before loading a newly installed version.

## Lecture 5 linear SVM

For slides 43-51 use a free threshold and supply features without an intercept column.
The original default remains the through-origin model.

```r
X <- matrix(1:4)
y <- c(-1,-1,1,1)
fit <- svm_linear(X, y, cost=10, margin="soft")
stopifnot(fit$status=="converged")
score <- drop(X %*% fit$estimate) - fit$diagnostics$b
fit$diagnostics$slack
svm_linear(X, y, margin="hard")
```

The lecture uses the sum of hinge losses. The multiplier is cost.
See [the notes audit](development/notes-audit/REPORT.zh.md) for coverage and outstanding differences.

## Clustering in 0.4.1

The signatures and return values are unchanged. The implementation uses R matrix operations and a cache of nearest neighbors. The example below shows one Lloyd fit and the first two average-linkage merges.

```r
x <- rbind(c(0, 1), c(1, 0), c(4, 5), c(5, 4))
fit <- kmeans_fit(x, x[c(1, 3), ])
stopifnot(fit$status == "converged")
fit$estimate
fit$diagnostics$withinss
tree <- agglomerate(as.matrix(dist(x)), linkage = "average")
head(cbind(tree$merge, height = tree$height), 2)
```

Use explicit centers for reproducible comparisons. Lloyd still converges to a local solution. The new assignment step falls back to direct distances for near ties or empty groups. Hierarchical clustering still needs a dense distance matrix. See the [design notes](development/DESIGN.md) for the cost and numerical safeguards.

## Choose a penalty, then inspect the fit

The example below uses a second-difference penalty. For the integrated
squared curvature on lecture 3 slide 25 use curvature_factor with the
same interior and boundary knots as the cubic bspline_basis design.
The selected smoothing parameters will differ.

```r
library(b616)
x <- seq(0, 1, length.out = 41)
y <- sin(2*pi*x) + .15*cos(31*x)
X <- bspline_basis(x, c(.25, .5, .75), c(0, 1))
D <- diff(diag(ncol(X)), differences = 2)
grid <- c(0, .01, .1, 1, 10)
a <- tune_penalty(X, y, D, grid)
b <- tune_penalty(X, y, D, grid, "loocv")
a$diagnostics$scores
c(gcv = a$estimate, loocv = b$estimate)
fit <- a$diagnostics$fit
head(cbind(x, y, fitted = fit$diagnostics$fitted))
```

The minimum is 0.01 under GCV and 0 under LOOCV. Knots, predictor units and penalty stay fixed across the grid. GCV uses the average leverage, while leave-one-out CV uses each observation's leverage. See `?tune_penalty` for rank and missing-score behavior.

## Compare estimates of the same integral

```r
f <- function(x) x*sin(x)
nested <- quad_integrate(f, 0, pi, "romberg")
gauss <- gauss_integrate(f, 0, pi)
set.seed(616)
mc <- importance_integral(f, function(n) pi*rbeta(n,3,2),
                          function(x) 12*x^2*(pi-x)/pi^4, n = 20000)
c(exact = pi, nested = nested$estimate, gaussian = gauss$estimate, mc = mc$estimate)
c(change = nested$diagnostics$error_indicator, mc_se = mc$diagnostics$mc_se)
```

The first diagnostic measures change between grid refinements. The second estimates sampling variability for independent draws. For dependent draws use `chain_summary()` and check the sensitivity to batch length.

## Find a method

| Question | Start with |
| --- | --- |
| Is this calculation sensitive to perturbations? | `binomial_tail`, `sample_variance`, `matrix_condition`, `pseudo_inverse` |
| How do I reuse a fit or basis? | `factor_qr`, `solve_qr`, `bspline_basis`, `qr_fit`, `reml_grid` |
| How do I estimate local structure? | `local_fit`, `kernel_density`, `regression_tree`, `tree_ensemble`, `adaboost` |
| How do I represent or classify observations? | `pca_fit`, `classical_mds`, `kmeans_fit`, `agglomerate`, `svm_linear` |
| How do I solve or minimize an equation? | `solve_root`, `bracket_root`, `solve_system`, `minimize_fn`, `gee_logit` |
| How do I fit latent-variable models? | `logit_em`, `poisson_em`, `gaussian_em`, `censored_em` |
| How do I quantify uncertainty? | `bootstrap`, `jackknife`, `mc_expect`, `control_mc`, `chain_summary` |
| How do I simulate or optimize with noise? | `rejection_sample`, `mh_sample`, `gibbs_sample`, `slice_sample`, `anneal`, `stochastic_approx` |

A statistical result provides `method`, `estimate`, `status`, `n_eval` and `diagnostics`. Check status before relying on the estimate. The help page names the work unit. Matrix factors, bases and reduction primitives return reusable R objects.

## Reproduce the checks

From the parent of the editable b616 directory, with R on PATH, run

```text
R CMD build b616
R CMD check b616_0.4.1.tar.gz
R CMD INSTALL b616_0.4.1.tar.gz
```

Use `--no-manual` on a machine without a working TeX installation. The source tarball includes help and installed-package tests. The editable tree also includes the following project documentation and scripts.

- [Chapter map and test references](development/PLAN.md)
- [Architecture, equations and numerical limits](development/DESIGN.md)
- [Decisions and measured results](development/DEVLOG.md)
- [Course demonstration](development/course-demo.R) and [spline timing comparison](development/tuning-benchmark.R)
- [Optional HW4 and HW5 comparisons](development/homework.R) using the original local course data

For course development only. The team contact in DESCRIPTION is a placeholder. The group has yet to choose a public license.
