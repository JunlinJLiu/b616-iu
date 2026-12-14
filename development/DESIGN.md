# Architecture and numerical design

## Additions in 0.5.0

SVM uses zero-sum signed dual transfers with no Gram cache. Scores use the lecture minus sign for the threshold. Linear corrections reuse a factor. Cubic curvature is passed as a contrast to the existing augmented solver. Optional forest diagnostics compute pair frequencies in quadratic storage and consume permutation draws after training. The finite-value check avoids an extra negated logical vector. See notes-audit/modules.csv for direct calls and REPORT.zh.md for conventions and measurements. The earlier design below describes the baseline.

## Package boundaries

| Layer | Owner surface | Contract and reason |
| --- | --- | --- |
| Core examples | `sample_variance()`, `qr_fit()`, `bisect_root()`, `quad_integrate()`, `mc_expect()`, `importance_integral()` | Explicit method arguments, vectorized scalar-observation callbacks, and one result schema. Named functions give each contributor a small reviewable surface. |
| Calculation kernels | `factor_qr()`, `solve_qr()`, `bspline_basis()`, `log_sum_exp()`, `normalize_log_weights()` | Reusable factors, numeric arrays and probability vectors can be composed directly. |
| Deterministic core | `R/quadrature.R` | A single dyadic trapezoid recurrence feeds three estimation rules. One integrand call handles all new points at each level. |
| Stochastic core | `mc_reduce()` in `R/monte-carlo.R` | The public wrapper defines one observation's contribution. The reducer handles draws, batch limits, centered moments, and the MC SE. |
| Shared boundary | `R/contracts.R` | Reject nonfinite inputs, shape or length mismatch and nonfinite arithmetic. A callback must explicitly return one value per point, including constant functions. |
| Common output | `R/result.R` | S3 list with `method`, `estimate`, `status`, `n_eval`, `diagnostics`. Users access fields with ordinary R indexing. Families document the work unit. |
| Verification | `tests/` and `development/benchmark.R` | Tests run through installed exports via R CMD check. The benchmark measures work and timing independently of pass/fail thresholds on clock time. |

The QR estimator restores design-column names. Other results may contain prediction vectors, coordinates or a retained chain. Printing shows matrix dimensions and long vector lengths. Inspect status before trusting an estimate. Root solvers count calls to the scalar function separately from derivative evaluations. EM methods count updates. Samplers report budget completion or a shortfall.

Invalid inputs raise errors before iteration where possible. A typed rank failure permits an explicit fallback in penalty tuning. Other errors propagate to the caller. Numerical singularity of a Newton system is a solver status. An unidentifiable QR coefficient vector is an error.

## Early chapters: stability, linear algebra and smoothing

**Sample variance, Chapters 1-2.** For n finite observations, divide the centered sum of squares by n - 1. Centering is the default because the HW1 example combines a large location with a small spread. The implementation rescales deviations before squaring and removes the residual mean on that scale. This handles the case in which the exact mean rounds to a neighboring representable number. The alternative `raw_moment` computes the textbook difference of raw moments so students can observe cancellation. Both take O(n) time. R's vectorized centered method uses O(n) scratch storage.

**QR and the smoother, Chapters 3-7.** With design X and contrast matrix D, minimize `sum((y-Xb)^2) + lambda * sum((Db)^2)`. Factor the design stacked over `sqrt(lambda) * D` with the package's pivoted Householder algorithm. The corresponding response is y stacked over zeroes. With zero penalty the same path fits ordinary least squares. The first n rows of the thin Q give smoother leverage by row sums of squares. EDF is their sum. No n-by-n smoother matrix is built. For n data rows, r active penalty rows and p columns this costs O((n+r)p^2) time and O((n+r)p) storage.

| Control | Choice and effect |
| --- | --- |
| X and y | The caller supplies a finite numeric design matrix, including any desired intercept, and a scalar response per row. Coefficients follow design-column order. |
| D and lambda | Default lambda = 0 gives ordinary least squares. For a positive lambda, rows of D specify contrasts. Penalty scaling depends on column units and sample size because the loss uses residual **sum** of squares. |
| Rank tolerance | The default 1e-7 is a relative residual norm threshold on columns scaled to unit length. Pivoting uses the largest remaining norm. Near the numerical rank boundary, this rule can differ from version 0.2.0. A rank-deficient augmented design raises an error. This implementation assumes an identifiable coefficient vector. |
| Fixed-design CV | LOOCV averages `(e_i/(1-h_i))^2`. GCV uses `mean(e^2)/(1-edf/n)^2`. A denominator at most sqrt(machine epsilon) yields NA for that score, including saturated fits. |
| Example basis | The in-house `bspline_basis` constructs cubic B-splines with fixed interior knots at 0.25, 0.5, 0.75 and boundaries 0, 1. A full basis supplies its own intercept space. Equally spaced interior knots make adjacent coefficient differences a convenient roughness penalty. |
| Example tuning | `diff(diag(p), differences=2)` penalizes changes in adjacent coefficient slopes. Lambda values 0, 0.01, 0.1, 1 and 10 show an unpenalized endpoint and orders of magnitude of smoothing. Use fixed knots, boundary knots, penalty and lambda when checking the LOOCV shortcut by refits. |

The spline example implements a penalized regression spline with a coefficient-difference penalty. For a roughness matrix P, supply a contrast D satisfying crossprod(D) = P. The separate REML interface takes fixed and random designs.

## Reusable computation kernels

| API and owner file | Algorithm and parameter decisions | Cost and verification |
| --- | --- | --- |
| `factor_qr`, `solve_qr` in `R/householder.R` | Normalize columns by max magnitude then Euclidean length to avoid norm overflow. Pivot by trailing norm, store each Householder reflector below its diagonal, and apply reflectors to a block of right-hand sides. Back-substitution undoes permutation and scale. The default rank tolerance is 1e-7. | For an m by p full-rank design, factorization O(mp²), factor storage O(mp), and each of k new responses O(mp + p²). Tests compare scaled designs, one-column cases, multiple responses and penalized wide designs with independent solves. |
| `bspline_basis` in `R/bspline.R` | Open clamped knot vector, right-continuous interior convention, included right boundary. Degree defaults to cubic. Vectorized span lookup precedes local Cox-de Boor updates. Repeated interior knots up to degree + 1 are supported. A positive-width boundary is required for constant evaluation points. | For n points, p basis columns and degree d, O(n log p + n(d+1)²) work for the compact basis; dense expansion costs O(np) initialization. Compact output stores d+1 weights and one starting index per row. Tested against independent degree 1-4 bases and a hand-computed piecewise-constant case. |
| `log_sum_exp`, `normalize_log_weights` in `R/log-weights.R` | Subtract the largest log contribution before exponentiation. Log totals exclude one maximum from the sum and use log1p to preserve small corrections. Normalization takes place on the shifted scale. Negative infinity is zero mass. | O(n) work and storage. Equal huge log weights retain equal normalized probabilities. Empty or all-zero mass has log total negative infinity and no probability normalization. |
| `bisect_root` in `R/bisection.R` | Check endpoint signs and store their function values. Each subsequent callback is a new midpoint. Tests check a sign change without multiplying function values. Stop at an exact zero, a bracket radius within max(abs_tol, rel_tol times absolute midpoint), the evaluation budget, or machine resolution. | O(1) storage. Both location tolerances default to 1e-8. The 100-midpoint budget gives reproducible work and can be increased for very wide brackets. Continuity is required for the radius guarantee. |

## Nested quadrature

For width `w = upper - lower`, initialize `T[0] = w * mean(f(endpoints))`. After doubling to `2^k` panels, evaluate the odd grid indices and compute

```
T[k] = T[k-1] / 2 + (w / 2) * mean(f(new midpoints))
S[k] = T[k] + (T[k] - T[k-1]) / 3
R[k,0] = T[k]
R[k,j] = R[k,j-1] + (R[k,j-1] - R[k-1,j-1]) / (4^j - 1)
```

Only the previous Romberg row and current row are needed. Trapezoidal refinement uses the endpoint average from the previous level implicitly. For a smooth function, trapezoid has leading error of order h squared, and Simpson has leading error of order h to the fourth power. Halving h explains the divisors 3 and 15. Romberg changes order with level and uses successive diagonal differences as a heuristic.

| Control | Initial choice | Numerical consequence |
| --- | --- | --- |
| `method` | Simpson | Fourth-order accuracy for sufficiently smooth integrands with one extrapolation. The trapezoid and Romberg settings expose the underlying approximation and higher-order extrapolation. |
| `abs_tol` | 1e-8 | Error indicator floor in integral units, useful for near-zero estimates. Choose a scale meaningful for the problem. |
| `rel_tol` | 1e-6 | Target about six relative decimal places when the relative term dominates. The larger of the two tolerances sets the stopping threshold. |
| `min_levels` | 4, allowed 1 to 20 | Require at least 16 panels by default. An earlier budget exit returns max_levels even when changes are small. |
| `max_levels` | 16, allowed 2 to 20 | Default cap of 65,537 distinct evaluations. The minimum permits two Simpson estimates; the upper guard caps the final grid at 1,048,577 points. |
| Bounds and callback | Finite endpoints, vectorized integrand | Reversed bounds preserve orientation. Equal bounds cost zero. Nonfinite values, overflow or collapsed grid points signal an error. |

At level k there have been exactly `2^k + 1` point evaluations in `k + 1` callback invocations for a nonzero interval. Vector storage is O(2^k) at the final refinement. Romberg uses O(k) extrapolation storage and O(k^2) scalar extrapolation operations cumulatively. The indicator can miss unresolved spikes or oscillations at the sample nodes. Use known breakpoints or problem-specific references in those cases. A budget exit returns the last estimate and indicator with status `max_levels`.

## Monte Carlo and ordinary importance sampling

For an IID stream X, the expectation module contributes `Y = f(X)`. For an ordinary integral, a proposal with normalized density q contributes `Y = f(X) / q(X)`. The caller supplies matching sampling and density functions. Support coverage, independence and a finite second moment are mathematical assumptions that cannot be established from one run. Self-normalized weights and dependent MCMC draws require different variance formulas.

For variance, batches share a fixed origin and use the same scaled centered reduction as sample_variance. Each batch contributes a population variance; merging the normalized quantities avoids forming an unrepresentably large sum of squares. With N = n_A + n_B, use

```
delta = mean_B - mean_A
N = n_A + n_B
mean = mean_A + delta * n_B / N
a = n_A / N; b = n_B / N
V = a * V_A + b * V_B + (sqrt(a * b) * delta)^2
sample_variance = V * (N / (N - 1))
MC_SE = sqrt(sample_variance) / sqrt(N)
```

The reported mean is accumulated independently on the original scale. Ordinary blocks use a vector reduction. Blocks with a wide dynamic range or severe cancellation retain a compensated low term; cross-block merges carry that term forward. The work is O(n), live observation storage is O(min(n, batch_size)), and the returned summary takes O(1) space. Callback code can allocate extra memory. Unrepresentable second moments raise an error.

| Control | Initial choice | Numerical consequence |
| --- | --- | --- |
| `n` | 10,000, integer from 2 through R's maximum integer | Fixes the simulation budget before sampling. At 10,000 draws the nominal MC SE is sample SD / 100. Increase n about fourfold to halve SE for a fixed proposal. |
| `batch_size` | 1,024, positive integer | Bounds the number of draws per callback, including the short last batch. Larger batches reduce R callback overhead when memory permits. |
| `f` in `mc_expect` | identity | Directly estimates the sample mean. A vectorized transformation gives the expectation of the transformed draws. |
| RNG | Caller controls `set.seed()`; demonstration seed 616 | Standard R RNG state advances normally. Identical streams reproduce the result up to reduction roundoff. Custom batch-sensitive generators can change streams when batch size changes. |
| Proposal | Explicit `draw` and `density` | Keeps support and the normalized density visible. Positive sampled density is checked. Inspect the MC SE and proposal tails when interpreting precision. |

Status `budget_complete` means all requested draws were consumed. It makes no assertion about the achieved SE. A quadrature error indicator and an MC SE answer different questions.

## Factorization and range

Outside the peak-magnitude interval [1e-140, 1e140], divide each nonzero response column by its own peak before applying reflectors. Back substitution combines response and design scales. A second multiplication order handles ratios outside ordinary floating-point range. An unrepresentable coefficient raises an error. For extreme responses a verified exact single-column representation prevents projection roundoff from turning into an infinite validation score. A genuinely unrepresentable squared score can be infinite.

LU exchanges active rows and completed multipliers. Cholesky computes each diagonal from the positive remainder of the pivot. Both take cubic time on square matrices. The condition diagnostic normalizes by the largest entry before SVD. It computes induced one and infinity norms using the corresponding inverse and a spectral norm ratio from singular values. The truncated inverse omits singular values at or below tol times the largest. A square design without full numerical rank has infinite reported condition numbers.

For a binomial cutoff k, the lower event includes k and the upper event starts at k+1. Sum a vector of log masses on the side away from the mean, then use log1p or expm1 for a requested complement. This handles deterministic probabilities, empty tails and log probabilities below ordinary floating-point range. Direct summation suits homework-scale trial counts.

## Penalty selection

Rotate y once using the QR of the standardized and pivoted X. Partition the result into z, the leading p coordinates, and an orthogonal remainder r. Apply the same scaling and permutation to D. Each candidate factors the triangular R stacked on the scaled penalty. U contains the top p rows of the resulting thin Q.

```text
edf = sum(U^2)
rss = sum(r^2) + sum((z - U %*% crossprod(U, z))^2)
gcv = (rss / n) / (1 - edf/n)^2
```

For L grid values and O(p) contrasts the search costs O(np² + Lp³). Refit once to recover coefficients, fitted values, residuals and leverage. LOOCV needs individual diagonal entries and follows the full path. Wide or singular X can become identifiable with a positive penalty. The full path leaves absent scores for invalid candidates and rejects an entirely unusable grid. The first finite minimum wins. Recompute the factor when design, row ordering, weights, folds or knots change.

For REML, X represents fixed effects and Z represents isotropic random effects. Lambda is residual variance divided by random-effect variance. Apply orthogonal residual contrasts from QR(X) to y and Z. A thin SVD of the transformed Z yields singular values d and left coordinates u of the transformed response. On these directions the contrast covariance in residual-variance units has eigenvalues v = 1 + d²/lambda. Other directions have eigenvalue one. For m = n - p contrasts, divide the weighted residual sum of squares by m to estimate the residual variance. Minimize m times its logarithm plus sum(log(v)). The final augmented fit penalizes only Z coefficients. This parametrization requires a common random-effect variance and positive candidate ratios.

## Smoothing and prediction

Natural cubic columns use differences of divided truncated powers so curvature vanishes beyond the outer knots. A change of basis preserves fitted space but changes coefficient interpretation.

Local fits center predictors at the evaluation point and divide by bandwidth. A local linear fit requires a resolvable weighted centered second moment. The weights reproduce affine responses at either boundary. With fixed bandwidth the diagonal gives the deletion formula. Empty compact-support neighborhoods return partial status and missing values. KDE divides the sample average kernel by bandwidth. Both use O(n) scratch space per evaluation point.

Trees sort features at each node, scan cumulative sums of centered responses and consider only valid gaps between distinct values. Bottom-up pruning compares the sum of leaf SSE plus one cost per leaf against the parent's cost. A zero-one response gives the same split ordering as binary Gini impurity. Each bootstrap tree updates out-of-bag sums only for absent observations. Rows without coverage retain missing predictions and are omitted from OOB MSE. Set mtry below the feature count for random feature subsets. Squared-loss boosting starts at the mean and fits residuals sequentially. AdaBoost sorts each predictor once, searches both stump orientations using exponential weights and stops when no classifier beats half error.

The linear SVM minimizes half the squared coefficient norm plus cost times total hinge loss. Cyclic dual updates clip each multiplier to [0, cost] and update the coefficient vector by one scaled row. The primal-dual gap supplies the stopping test. Each sweep costs O(np). A constant column incurs the same penalty as other columns.

## Geometry and clustering

PCA centers columns and uses thin right singular vectors. Explained fractions use all singular values in the denominator. Signs may differ between implementations. Check reconstruction and explained variance. Classical MDS diagonalizes minus one half the double-centered squared dissimilarities. Insufficient positive axes raise an error. ### Lloyd assignment

For a point x and center c, maximize x·c − ||c||²/2. This follows from expanding ||x−c||² and dropping the term ||x||² shared by all centers. The calculation translates points and centers by the first row of X to reduce cancellation when features have a large common offset. A matrix product scores all pairs. Recompute means from the original rows in original order, restore the numeric group order after grouping, and report within-cluster SSE in original units.

A score gap within 64 times machine epsilon times p times the squared maximum translated coordinate triggers a full direct assignment for that iteration. This is a conservative heuristic. The same fallback applies at extreme scales, for empty groups, or when n × k exceeds four million scores. In an empty group, reassign the first worst represented point whose current group has more than one member. The first minimizing center wins ties. The returned iteration count includes the final assignment check. The method does O(nkp) work per iteration, with O(np + nk) working space on the matrix path. The score threshold limits a single dense table to about 32 MB. Temporary allocations and the input can require more memory.

### Agglomeration

For a symmetric matrix, scan each pair once in the strict lower triangle. A column stores its closest eligible row and distance. The leftmost minimum column and its first minimum row reproduce the original column-major order, including tied distances. After merging row a with column b, keep a and retire b. Update distances with minimum, maximum or the observation-count weighted mean. Refresh the union column and any column that pointed to a or b. For the rest, only a new pair involving a could improve the saved distance. Restrict the cached candidate rows to indices larger than the column. This prevents symmetric duplicates from invalidating an entire cache on a matrix of equal distances.

Use a full matrix scan for slightly asymmetric inputs accepted by isSymmetric. For extreme values, interpolate the weighted mean between the two distances to avoid overflow in the products. The cache avoids shrinking and recopying the matrix. Worst-case time remains O(n³) and storage is O(n²). The number of rescans depends on the sequence of merges.

## Equations and optimization

Fixed-point iteration can apply the Aitken delta-squared correction when successive differences are distinguishable. Bracketed interpolation keeps actual endpoint signs separate from the Illinois weights. The Brent-style path uses inverse quadratic interpolation with distinct residuals, a secant proposal otherwise, and bisection for unsafe proposals. A bracket-width test controls location. The derivative solver checks both the score and a step or bracket criterion. Newton uses the score derivative. Fisher scoring adds score divided by positive expected information. An unusable slope or out-of-bracket proposal triggers a midpoint.

The vector solver uses QR on the Jacobian and backtracks until the equation residual decreases. Logistic GEE groups subject scores after a working-independence solve. Solving the information system for each cluster score gives influence columns whose outer products yield the sandwich covariance. Separation and few independent clusters can make inference unreliable even when score residuals are small.

Golden-section search reuses one interior evaluation. Nelder-Mead reflects, expands, contracts or shrinks a simplex. Differentiable minimization uses Armijo backtracking. BFGS requires positive curvature for its rank-two update. The dogleg step traverses the steepest-descent segment then the line to the Newton solution. It assumes a positive definite Hessian. The caller chooses a new radius after accepting or rejecting a trial.

## Gaussian integration and latent variables

The symmetric Jacobi matrix has off-diagonals j/sqrt(4j²-1) for Legendre integration and sqrt(j) for a standard normal expectation. Eigenvalues give nodes. Legendre weights use squared first eigenvector entries times two. For the normal rule, reciprocal sums of squared orthonormal Hermite polynomials preserve small tail weights. The dense eigensolve costs O(k³) for order k and is reused throughout one logistic EM run. Laplace uses the supplied mode and positive local curvature for a whole-line integral.

Logistic EM evaluates the joint log probability of one subject's trials at every normal node. Subtract each subject's maximum before normalization. A bracketed scalar score solve updates the common slope. The homework script checks against independent adaptive integration. Gaussian mixture EM normalizes component densities and enforces a minimum component SD. Check posterior mass, likelihood and multiple initializations for collapse and local solutions. Each right-censored exponential observation contributes time plus the current mean to the expected complete time.

In HW5, S is the count sum and theta the exponential mean. Conditional latent rates have gamma shapes y_i + 1 and common scale theta/(1+theta). The exact update is (1+S/n) times that scale. A single gamma draw of shape B(S+n) gives the sum over B replicated E-steps, avoiding an n by B array. MCEM likelihood can decrease and the stopping rule is a fixed budget. At an interior MLE observed information is n divided by theta(1+theta). This follows by subtracting the conditional variance of the complete score from expected complete information.

## Resampling and simulation

Bootstrap replicates resample indices or invoke a parametric generator. The SE is the replicate SD. Percentile intervals use empirical type-7 quantiles. Basic intervals reflect endpoints about the observed statistic. BCa computes a normal bias correction with half weight for ties and a skewness correction from delete-one estimates. Jackknife bias is (n-1) times the difference between the average deletion estimate and the original. Choose independent resampling units.

Use the Park-Miller stream for state-transition exercises. Inverse transformation requires open-interval uniforms. Rejection sampling compares log uniforms to log acceptance ratios, checks sampled envelope violations and counts rejections. Antithetic uncertainty uses independent pairs. A control variate subtracts a fixed or fitted multiple of its centered observation. Importance resampling reports 1/sum(w²) for normalized weights to measure weight concentration.

Metropolis-Hastings uses a reverse-to-forward proposal correction. Gibbs updates coordinates sequentially. Slice sampling steps out on both sides and shrinks the bracket, aborting on exhaustion. Complete nonoverlapping batches estimate long-run variance by batch length times the variance of batch means. Divide by retained length for squared MC SE. Effective sample size is retained length times marginal variance divided by long-run variance. A zero batch variance leaves precision unresolved. Inspect trace behavior, multiple initial values and sensitivity to the default square-root batch length.

Annealing tracks the best visited value while accepting uphill moves with a temperature-dependent probability. Stochastic approximation uses gain divided by iteration raised to a power in (0.5,1] and returns a second-half average. Budget completion does not certify global optimality.

## Development tools

| Tool or framework | Role and rationale |
| --- | --- |
| Base R | Vector arithmetic and callbacks, reductions, elementary functions, interval lookup, matrix products and S3 dispatch. Calculation kernels implement the statistical algorithms. The stats package supplies distribution functions, random draws and empirical quantiles. Tests use stats and splines as independent references. Base R spectral decompositions supply singular values, principal directions and quadrature nodes. Standard R installs can build and execute the methods without an external compiler. |
| roxygen2, 7.3.2 used for generation | One source for parameters, examples and exports. Generated files are included, making roxygen2 a contributor tool only. |
| R CMD build / INSTALL / check | Exercise the installed namespace, documentation cross-checks, public examples, reference tests and PDF manual on the release tarball. |
| Base R test scripts and system.time | Direct checks against exact functions or a shared stream; benchmark work counts, maximum requested draws and per-call elapsed time. |
| Markdown and Git-compatible source tree | Per-family code and tests support independent branches. Make one reviewable change per method and regenerate the shared NAMESPACE at integration. |
| Context7 remote MCP, Codex OAuth | Project-level documentation lookup is configured in `.codex/config.toml`. Open the trusted project in Codex, reload, and authenticate the server. Package build, check and runtime are independent of this developer tool. |

### References

Course mappings and file references are in [the development plan](PLAN.md). R's package layout, namespace, documentation and check conventions follow [Writing R Extensions](https://cran.r-project.org/doc/manuals/r-release/R-exts.html). Context7 configuration and sign-in follow the [setup guide](https://context7.com/get-started.md) and [Codex client guide](https://context7.com/docs/clients/codex).
