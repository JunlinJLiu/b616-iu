# Group development plan

## First deliverable

The installable scaffold now includes numerical stability, QR regression and spline smoothing alongside quadrature and Monte Carlo. A contributor should be able to add a method without changing another family's code. The common contract has five fields. Method-specific parameters and diagnostics stay in the family that owns them.

| Order | Workstream and owner role | Dependency | Acceptance evidence |
| --- | --- | --- | --- |
| 1, baseline delivered | Integration lead maintains DESCRIPTION, exports, common input checks and result printing. | None | Build the source tarball, check the installed API, and reproduce the README example. |
| 2, early chapters delivered | Foundations contributor owns variance comparison and QR fitting for ordinary and penalized models. | Result contract | Analytic variance, agreement with lm, and leave-one-out predictions checked by deletion fits. |
| 2, baseline delivered | Quadrature contributor owns fixed-interval deterministic integration. | Result contract | All three rules recover an analytic integral. Point counts prove that each dyadic node is evaluated once. A tight budget reports exhaustion. |
| 2, baseline delivered | Simulation contributor owns IID expectations and ordinary importance sampling. | Result contract | A fixed stream matches the full-vector mean and SE, including a short final batch. Largest requested batch stays bounded. |
| 3, proposed next | Optimization contributor implements a scalar Newton or Fisher scoring solver from HW3. | Result contract only | Document objective, derivative convention, tolerance on step and score, maximum iterations, singular curvature and nonconvergence. Test against a quadratic with known optimum and a likelihood checked with stats::optimize. |
| 3, proposed next | Independent reviewer adds either a smoother from HW2 or bootstrap inference from the bootstrap lecture. | Own reference example | For a smoother, compare a local-constant fit and leave-one-out score with direct refits. For a bootstrap, compare replicates and SE with a small seeded full reference. |
| 4, integration review | Group checks packaging and demonstrates two methods on the same B616 example. | Chosen family passes its oracle tests | Fresh install, documented defaults, printed work counts, one measured comparison, and an entry in the decision log. |

Choose owners at the group meeting. Stages 2 and 3 allow parallel work. The number of methods for submission depends on the instructor's rubric.

## Chapter coverage and group priorities

Chapter numbers here follow the 20-chapter study guide in `B616_重构版/00_大纲.md`. The lecture decks and homework use a separate numbering scheme. Each row names specific deliverables so coverage of a chapter can be checked method by method.

| Ch. | Topic | Available in 0.3.0 or next implementation and verification |
| --- | --- | --- |
| 1 | Algorithms, cost, error, reproducibility | Worked examples, seeded reference tests, evaluation counts, and benchmarks. Compare cost, precision and memory for one estimand. |
| 2 | Floating-point error and stability | Implemented centered and raw-moment sample variance. HW1 also suggests a vectorized binomial-tail extension checked against `pbinom`. |
| 3 | Matrix factorizations and conditioning | Implemented column-pivoted Householder QR, a reusable factor, and block triangular solves. Next matrix assignment: implement SVD-based condition diagnostics and test on the perturbed 2-by-2 HW1 system. LU, Cholesky and generalized inverses are further topics. |
| 4 | Least squares, projections and leverage | Implemented QR coefficients, fitted values, residuals and leverage. Tests compare with `lm` and `hatvalues`. Matrix differentiation remains a derivation in the guide. |
| 5 | Bases and splines | Implemented clamped Cox-de Boor bases with dense or active-column storage. Tests compare repeated knots and boundary behavior with an independent basis. |
| 6 | Penalization and smoother matrices | Implemented a generic quadratic penalty via augmented QR, plus effective degrees of freedom. The example supplies a second-difference coefficient penalty. |
| 7 | LOOCV, GCV and REML | Implemented fixed-design LOOCV and GCV. The example compares a lambda grid. Tests verify analytic LOOCV against explicit deletion fits. REML is an extension. |
| 8 | Local polynomial regression and density estimation | Proposed smoothing branch: local-linear regression with explicit kernel and bandwidth. Require exact reproduction of affine data, including boundaries. KDE can follow. |
| 9 | Trees and ensembles | Proposed learning branch: implement a squared-error regression stump, verify the chosen split by exhaustive enumeration, then add bootstrap aggregation and out-of-bag error. |
| 10 | Clustering, PCA/MDS and SVM | Proposed matrix branch: centered SVD/PCA first. Check reconstruction and explained variance against `prcomp`; k-means, MDS and SVM can be separate contributions. |
| 11 | Root finding | Implemented bracketed bisection with evaluation counts, a location-error bound and floating-point stopping. Next add safeguarded Newton and reuse the sign-changing bracket on derivative failure. |
| 12 | Optimization, MLE and GEE | Proposed optimization branch: scalar Newton/Fisher scoring from HW3. Test a known quadratic optimum and compare a fitted likelihood with `optimize`. |
| 13 | Numerical integration | Implemented trapezoid, Simpson and Romberg; Gaussian quadrature is a possible extension. |
| 14 | EM | Log-sum-exp and normalized log weights are implemented for an E-step. Next implement a model with a closed-form M-step and check likelihood monotonicity and convergence. |
| 15 | Bootstrap | Proposed inference branch: seeded nonparametric standard error, verified against an explicit resampling loop. |
| 16 | Random generation and MC integration | Implemented IID expectation estimation and MC SE with a caller-provided generator. Rejection sampling is an extension. |
| 17 | Variance reduction and importance sampling | Implemented ordinary importance sampling. A control-variate estimator could be checked on a synthetic case with known expectation. |
| 18 | MCMC | Proposed sampler branch: Gibbs sampling with analytic posterior moments and dependence-aware diagnostics. |
| 19 | Simulation-based optimization and MCEM | Proposed capstone after likelihood and sampling modules: compare an MCEM procedure with exact EM on the same small model. |
| 20 | Synthesis | Two runnable comparisons link numerical algorithms to reference answers. A final group report can compare accuracy, conditioning, cost and uncertainty. |

Start the group demonstration with the variance experiment, then fit an ordinary regression, reuse its QR core for the penalized spline, and select a smoothing strength by LOOCV. One contributor can take Chapter 8 while another builds the Chapter 11-12 solver. Chapters 9 and 10 can proceed independently if the group chooses machine learning as its focus.

## Build in-house, one module at a time

Reuse the kernel interfaces in the README. A high-level statistical method should own its updates, objective and diagnostics. Use base R arithmetic, indexing and matrix multiplication in production; established statistical routines can serve as independent test or benchmark references. Low-level functions return numeric objects, matrices or reusable factors. Iterative estimators return `b616_result` with work and stopping diagnostics. The development log records numerical choices and benchmark changes.

## Add one method

1. Pick an estimand and a course example with a known answer or independent R reference. Assign one implementer and one reviewer.
2. Create a family file, for example `R/optimization.R`, and its matching `tests/optimization.R`. A public function accepts named controls, checks inputs, and returns `new_result(method, estimate, status, n_eval, diagnostics)`. Define the work unit, stopping status and evidence of precision in the help page.
3. Start with a legible reference implementation. Profile a real workload before adding native code or a dependency. Put a numerical primitive in a shared file when more than one family uses it.
4. Write roxygen2 comments with examples and `@export`. Run `roxygen2::roxygenise(".")` at the package root. Commit both the source comments and generated NAMESPACE/man files.
5. Cover the oracle, a difficult input, invalid input, and any exit caused by a budget. Count work or compare memory use on a realistic case. For stochastic methods, test the exact same stream as the reference whenever possible.
6. Update DESIGN.md with the method, tools, defaults and assumptions. Append a dated decision, alternatives, evidence and review trigger to DEVLOG.md. Build, check, and have a teammate rerun the example from the installed tarball.
