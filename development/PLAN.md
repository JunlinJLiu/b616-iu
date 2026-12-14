# Chapter map and verification guide

## Lecture map for 0.5.0

Use notes-audit/methods.csv and pages.csv for the primary course map. The 0.4.1 guide below is historical. The linear SVM statement there applies to the default origin path. The two new modes estimate an unpenalized threshold. Open items appear in notes-audit/REPORT.zh.md.

This map follows the 20 chapters of the reconstructed B616 study guide. It describes the scope of version 0.4.1 at the method level. Lecture numbers and assignment numbers follow a different sequence.

| Ch. | Callable methods or demonstration | Independent evidence in tests/ unless specified |
| --- | --- | --- |
| 1 | Cost, error and reproducibility | Run development/course-demo.R, benchmark.R and kernel-benchmark.R. |
| 2 | `sample_variance`, `binomial_tail`, `log_sum_exp`, `normalize_log_weights` | foundations.R checks cancellation, matrix.R compares tails to pbinom, kernels.R covers extreme weights. |
| 3 | `factor_lu`, `factor_cholesky`, `matrix_condition`, `pseudo_inverse`, `factor_qr`, `solve_qr` | matrix.R checks reconstruction and the HW1 perturbations. kernels.R covers blocked solves and extreme units. |
| 4 | `qr_fit` | foundations.R compares coefficients and leverage to lm and hatvalues. |
| 5 | `truncated_basis`, `natural_basis`, `bspline_basis` | smoothing.R checks the natural spline space. kernels.R checks compact reconstruction, endpoints and repeated knots. |
| 6 | `qr_fit` with a contrast penalty | foundations.R compares the augmented fit and a small direct smoother matrix. |
| 7 | `tune_penalty`, `reml_grid` | tuning.R compares full fits, scaled correlated columns, singular designs and separate GCV and LOOCV minima. selection.R checks a direct covariance calculation. |
| 8 | `local_fit`, `kernel_density` | smoothing.R checks affine reproduction, deletion fits and a normal kernel sum. |
| 9 | `regression_tree`, `tree_ensemble`, `adaboost` | smoothing.R checks exhaustive splits, pruning, OOB MSE and residual boosting. selection.R checks weighted stumps. |
| 10 | `pca_fit`, `classical_mds`, `kmeans_fit`, `agglomerate`, `svm_linear` | learning.R checks reconstruction, prcomp, Lloyd iterations, linkage heights and the unit-margin solution. clustering.R tests explicit and seeded starts, ties, empty groups, offsets, budgets and a literal pairwise reference for all three linkages. |
| 11 | `fixed_point`, `bisect_root`, `solve_root`, `bracket_root`, `solve_system` | kernels.R checks machine resolution. optimization.R, search.R and equations.R cover acceleration, interpolation, derivatives and failure exits. |
| 12 | `golden_min`, `simplex_min`, `minimize_fn`, `dogleg_step`, `solve_root` for Fisher scoring and `gee_logit` | optimization.R checks the HW3 quadratic and four-cell MLE. search.R checks the Rosenbrock minimum. equations.R checks the trust region and cluster sandwich matrix. |
| 13 | `quad_integrate`, `gauss_rule`, `gauss_integrate`, `laplace_integral` | quadrature.R checks node reuse and aliasing. em.R checks moments. search.R checks the normal integral. |
| 14 | `logit_em`, `poisson_em`, `gaussian_em`, `censored_em` | em.R checks likelihood paths, independent integration, boundary estimates, missing information and censoring. |
| 15 | `bootstrap`, `jackknife` | resampling.R checks seeded replicates, basic and percentile intervals, BCa call counts and analytic jackknife SE. |
| 16 | `lcg_uniform`, `inverse_sample`, `rejection_sample`, `mc_expect` | resampling.R checks generator states, inverse draws, an envelope violation and a partial sample. monte-carlo.R checks the streaming mean and SE. |
| 17 | `antithetic_mc`, `control_mc`, `importance_integral`, `importance_resample` | resampling.R checks exact cancellation and mass concentrated at one particle. monte-carlo.R checks importance contributions. |
| 18 | `mh_sample`, `gibbs_sample`, `slice_sample`, `chain_summary` | mcmc.R checks Gaussian and beta-prime moments, an asymmetric proposal, slice limits and batch means. |
| 19 | `anneal`, `stochastic_approx`, `poisson_em(draws = ...)` | selection.R checks a known minimum and a noisy gradient. em.R compares MCEM with an analytic MLE. |
| 20 | End-to-end comparisons | Run development/course-demo.R and development/homework.R from the package directory after installation. |

## Boundaries

The functions cover representative methods across all chapters. Matrix calculus, error proofs, model identifiability and convergence arguments remain mathematical material in the course guide. Use R's own random-number stream for general simulation. The teaching LCG exposes its state. Spectral calculations use base R's LAPACK routines.

The SVM is linear, with any intercept penalized. Tree inputs are numeric. Logistic GEE uses working independence. The dogleg routine computes one positive-definite trust-region step. REML uses one common random-coefficient variance. Gauss-Hermite EM assumes a standard normal subject intercept. The Poisson-exponential model has one mean parameter. These boundaries matter when comparing with a general-purpose modeling library.

## Extension checklist

1. Choose an estimand, a work unit and an independent reference. Decide which assumptions the interface can validate.
2. Add one family file or extend a related family. Share a numerical kernel when two methods require the same calculation.
3. Document shapes, stopping statuses, cost and examples in roxygen comments. Regenerate help and exports with `roxygen2::roxygenise(".")`.
4. Cover a reference answer, a difficult input, an invalid input and each relevant budget exit in an installed-package test script. Seed stochastic comparisons.
5. Record the design decision and benchmark evidence. Check a newly built tarball and run the relevant example against the installed namespace.
