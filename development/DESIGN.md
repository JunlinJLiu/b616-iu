# Architecture and numerical design

## Package boundaries

| Layer | Owner surface | Contract and reason |
| --- | --- | --- |
| Public methods | `sample_variance()`, `qr_fit()`, `bisect_root()`, `quad_integrate()`, `mc_expect()`, `importance_integral()` | Explicit method arguments, vectorized scalar-observation callbacks, and one result schema. Named functions give each contributor a small reviewable surface. |
| Calculation kernels | `factor_qr()`, `solve_qr()`, `bspline_basis()`, `log_sum_exp()`, `normalize_log_weights()` | Reusable factors, numeric arrays and probability vectors can be composed directly. |
| Deterministic core | `R/quadrature.R` | A single dyadic trapezoid recurrence feeds three estimation rules. One integrand call handles all new points at each level. |
| Stochastic core | `mc_reduce()` in `R/monte-carlo.R` | The public wrapper defines one observation's contribution. The reducer handles draws, batch limits, centered moments, and the MC SE. |
| Shared boundary | `R/contracts.R` | Reject nonfinite inputs, shape or length mismatch and nonfinite arithmetic. A callback must explicitly return one value per point, including constant functions. |
| Common output | `R/result.R` | S3 list with `method`, `estimate`, `status`, `n_eval`, `diagnostics`. Users access fields with ordinary R indexing. Families document the work unit. |
| Verification | `tests/` and `development/benchmark.R` | Tests run through installed exports via R CMD check. The benchmark measures work and timing independently of pass/fail thresholds on clock time. |

The QR estimator returns coefficients in design-column order, preserving available column names. The other fitted estimators return scalars; primitive functions return native shapes. A future multivariate method should document estimate shape, naming, and a compatible print method if needed. Optimization methods can add gradient counts and convergence codes to diagnostics. A Gibbs sampler needs a dependence-aware SE or effective sample size calculation of its own.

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

The spline example implements a penalized regression spline with a coefficient-difference penalty. A classical smoothing spline with an integrated squared derivative and a REML smoothing criterion would require additional methods.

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

## Development tools

| Tool or framework | Role and rationale |
| --- | --- |
| Base R | Vector arithmetic and callbacks, reductions, elementary functions, interval lookup, matrix products and S3 dispatch. Calculation kernels implement the statistical algorithms. Stats and splines are suggested for independent references and example inputs. Standard R installs can build and execute the methods without an external compiler. |
| roxygen2, 7.3.2 used for generation | One source for parameters, examples and exports. Generated files are included, making roxygen2 a contributor tool only. |
| R CMD build / INSTALL / check | Exercise the installed namespace, documentation cross-checks, public examples, reference tests and PDF manual on the release tarball. |
| Base R test scripts and system.time | Direct checks against exact functions or a shared stream; benchmark work counts, maximum requested draws and per-call elapsed time. |
| Markdown and Git-compatible source tree | Per-family code and tests support independent branches. Make one reviewable change per method and regenerate the shared NAMESPACE at integration. |
| Context7 remote MCP, Codex OAuth | Project-level documentation lookup is configured in `.codex/config.toml`. Open the trusted project in Codex, reload, and authenticate the server. Package build, check and runtime are independent of this developer tool. |

### References

Course mappings and file references are in [the development plan](PLAN.md). R's package layout, namespace, documentation and check conventions follow [Writing R Extensions](https://cran.r-project.org/doc/manuals/r-release/R-exts.html). Context7 configuration and sign-in follow the [setup guide](https://context7.com/get-started.md) and [Codex client guide](https://context7.com/docs/clients/codex).
