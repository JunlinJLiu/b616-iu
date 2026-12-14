# Development decision log

## 2026-12-13 | 0.5.0 | Course audit

Started from clean master 47dd026. Added lecture SVM modes, linear solves, curvature factors, annealing, fixed-component EM, table shuffling and lag-window ESS. Extended resampling, optimization, trees, kernels and Gibbs sampling. See notes-audit/REPORT.zh.md for choices, remaining issues and paired measurements. All 18 test files passed R CMD check --no-manual. Run svm-oracle.R and lecture-examples.R separately against the installed package.

## 2026-12-10 | Initial scaffold | 0.1.0

The project folder was empty at inspection. Course anchors were taken from the neighboring HW2 through HW5 R Markdown files and lecture inventory. The narrow first milestone gives the group two implementations on which to test the contributor contract.

| Decision | Rationale and alternative considered | Revisit when |
| --- | --- | --- |
| Use the working name b616 and group maintainer metadata. | A valid installable package needs metadata from the outset. The cre email is the placeholder b616@example.invalid, and the source carries a development-only license notice. | Record real authors, a working maintainer address, and a team-approved license before distribution outside the course. |
| Start with quadrature and IID Monte Carlo. | HW4 and HW5 give a common integral with an analytic answer and two distinct sources of numerical error. An initial catalog of disconnected functions would give weaker evidence of extensibility. | Add the next independent family when it has a course example, oracle and owner. |
| Use direct exports plus a small S3 result. | Each family controls its own inputs, checks and diagnostics. A registry, R6 classes and a universal options object would add shared edits for every contribution. | Reassess when a real caller needs discovery or dispatch across method families. |
| Reuse dyadic nodes and centered batch moments. | Full-grid recomputation repeats integrand work. Full-vector simulation requires storage proportional to the draw budget. Centered merges also avoid cancellation from raw second moments. | Reprofile for expensive integrands, very small batches, extreme scales or vector-valued observations. |
| Keep the first core in vectorized R. | Benchmarks separate the integrand work saved from R callback overhead. This version is usable with the Windows course setup and no compiler. | Add a compiled kernel only for an observed bottleneck, retaining an R reference and equivalence tests. |
| Use roxygen2 for contributors, base tests for checks. | Source comments generate the help and exports. A clean install needs only R and bundled stats. | Add new development dependencies when they simplify a concrete test or workflow. |
| Keep Context7 project-scoped in the handoff. | The Codex global settings were outside this session's writable area, and npm's offline cache lacked ctx7. A trusted-project OAuth endpoint and a lookup instruction are included. | After reload and OAuth sign-in, resolve next.js and query its docs to verify the live server. |

## Verification record

Environment: Windows x64, R 4.4.1, b616 0.1.0, roxygen2 7.3.2. The tarball built and installed into a clean project-local test library. The public examples and both test scripts run against the installed namespace. Tests cover analytic answers, exhausted budgets, malformed callbacks, floating-point grid collapse, work counts, seeded reference moments, short batches and density checks.

For the README example, the exact integral is pi. Romberg used 33 points and returned 3.141593. Uniform-proposal importance sampling with seed 616 and 20,000 draws returned 3.149382 with MC SE 0.013965.

| Benchmark workload | Streaming or nested core | Full reference | Evidence |
| --- | ---: | ---: | --- |
| Trapezoid on exp(x), [0, 1], depth 14 | 16,385 points | 32,782 points | Estimates agree within 1e-13. |
| Time per quadrature call | 1.2 ms | 2.0 ms | Median of five timed blocks of 25 calls on this machine. |
| 250,000 IID uniform draws, squared | 1,024 maximum requested per call | 250,000 in one call | Mean 0.3334553 and SE 0.0005964477 match within the benchmark tolerance. |
| Time per MC call | 10.4 ms | 3.6 ms | Batching bounds observation storage and costs time on this inexpensive transform. |

The draw-request count is a structural memory proxy. It does not measure peak process memory or memory allocated inside a user's callback. Rerun `Rscript --vanilla development/benchmark.R` from the package root with b616 installed to record timings on a teammate's machine.

`R CMD check --no-manual b616_0.1.0.tar.gz` finished with `Status: OK`. This offline run could not reach the remote package indexes. The local TeX installation lacks the default Inconsolata font and the makeindex program. The manual rendered separately to four pages with `R_RD4PDF=lm,hyper` and `R CMD Rd2pdf --no-index --no-preview b616`. The default indexed PDF-manual check requires the missing TeX components.

## 2026-12-10 | Earlier chapters | 0.2.0

The 0.1.0 roadmap started at HW2 and its first implemented numerical family came from Chapter 13 of the reconstructed study guide. HW1 explicitly requests competing variance calculations, ill-conditioning and matrix factorizations. The revised roadmap maps all 20 chapters and uses Chapters 2-7 as the first implementation sequence.

| Decision | Rationale and verification | Review trigger |
| --- | --- | --- |
| Export centered and raw-moment variance in one interface. | On offsets -2 through 2 around 1e9, the centered and reference estimates are 2.5; the raw estimate rounds to 0 under R 4.4.1. A second test exercises a mean between representable doubles. | Extend to weighted or streaming variance when the project has a use case and an independent oracle. |
| Reuse one augmented QR for OLS and penalized fits. | A single factorization gives coefficients, leverages and EDF. The public regression result agrees with `lm` and `hatvalues`. | Reassess the dense representation for large sparse spline bases. |
| Compare tuning parameters by fixed-design LOOCV and GCV. | On a 24-row penalized spline, analytic LOOCV agreed with 24 separate deletion fits within test tolerance (1e-10). GCV and leverages also agree with a small explicit smoother matrix. | Add separate logic for fold-dependent knot selection, REML or adaptive weighting. |
| Use bundled cubic B-splines for the first example. | This isolates the effect of the penalty and gives a reference for a future student implementation of Cox-de Boor recursion. The demo EDF falls from 7.00 to 2.80 across the chosen grid. | Add a basis implementation when a contributor owns its endpoint and knot-multiplicity tests. |

The 0.2.0 source tarball installed on Windows with R 4.4.1. All three installed-package test scripts, public examples and help checks passed with `R CMD check --no-manual` reporting `Status: OK`. The six-page PDF reference rendered separately using the same local TeX settings as 0.1.0.

## 2026-12-10 | In-house calculation kernels | 0.3.0

The group chose to implement its statistical algorithms in-house. Source inspection of 0.2.0 identified three delegated calculations: fitting with lm.fit, generating a B-spline basis with splines::bs, and calculating a batch variance with stats::var. Version 0.3.0 replaces all three and exposes lower-level functions for new methods. Base R supplies arithmetic, array operations, interval lookup and matrix multiplication. Example samplers, test oracles and benchmark references can use bundled R packages.

| Design decision | Rationale and verification |
| --- | --- |
| Pack Householder reflectors and the triangular factor together | The same factor works for vector and matrix responses. Column normalization and pivoting handle very different units. The 1e-7 rank tolerance now applies after normalization, so borderline rank decisions can change from 0.2.0. Across 120 seeded full-rank designs, fitted values differed from the compiled reference by at most 4.6e-15. |
| Store only active spline weights on request | Each degree-d row uses d+1 adjacent columns. The compact representation preserves endpoints and repeated interior knots. Dense output remains convenient for the QR fit. |
| Merge population variances and retain low-order terms in difficult sums | Scaling avoids an overflowing sum of squares when the variance itself is finite. The mean accumulator uses original contributions; tests with 1e140, -1e140 and 1 give 1/3 across three batch sizes and two orderings. |
| Implement shifted log totals and normalization | These primitives support later EM likelihoods and responsibilities. Tests cover tiny relative corrections, equal enormous log weights, zero mass and invalid inputs. |
| Implement bounded bisection | A root solver can reuse evaluated endpoints. Exact roots, exhausted budgets and adjacent floating-point endpoints have explicit outcomes and work counts. Newton and Fisher scoring are subsequent course modules. |

### Efficiency measurements

Windows x64, R 4.4.1. The reproducible kernel benchmark uses five timed blocks after warm-up; times below are per call on this machine.

| Workload | In-house result | Comparison |
| --- | ---: | ---: |
| One 600 x 12 design, 16 responses, coefficients only | 3.3 ms for one factorization and block solve | 26.7 ms for 16 separate in-house fits; 0.3 ms for compiled lm.fit on the block |
| 12,000 cubic spline evaluations, 80 interior knots | 432,760 bytes compact | 8,064,216 bytes dense; object sizes exclude temporary storage |
| 250,000 IID draws, squared, in batches of 1,024 | 28.8 ms; mean 0.3334553, MC SE 0.0005964477 | 4.0 ms for a whole-vector reference holding all draws at once |

R CMD build and fresh installation succeeded. R CMD check --no-manual reported Status: OK across examples and four test scripts. The nine-page PDF manual rendered separately. Regression, basis construction, variance, MC and log weights also ran with only b616, base and compiler namespaces loaded. Revisit native code if a real course workload makes one of these kernels a bottleneck.

## 2026-12-12 | 0.4.0 | Course implementation and verification

**Decision.** Retain the 0.3.0 public interfaces and add 49 exports. Use R 4.4.1 with stats for standard random variates, quantiles and probabilities. The 4.4.1 help for svd, eigen, sample.int, Random, GammaDist and quantile informed the spectral shapes, integer-index sampling, gamma rate versus scale convention and type-7 intervals. Documentation was regenerated with roxygen2 7.3.2. The team contact and private license remain provisional.

**Numerical changes.** The audit's four-period sine-squared integral originally stopped near zero after five points. Require four refinement levels before convergence by default and retain a configurable budget. All three rules recover 0.5. Higher frequencies can still alias a dyadic grid. The QR path independently scales extreme right-hand sides, including a response of 1e308 on two identical unit rows. Both fitted values equal 1e308 and the exact-fit residual and validation scores are zero. A true coefficient beyond double range still raises an error.

**Fixed-design tuning.** The 41 by 7 spline example selects lambda 0.01 under GCV and zero under LOOCV. With 2,000 rows, 24 columns and 21 penalties, the selected value is 0.0001. The maximum EDF difference was 3.56e-15 and the maximum GCV difference was 3.82e-17. Two local timing runs on Windows x64 recorded 410 and 420 ms for full fits versus 40 and 50 ms for the reduced search including its final refit. Each timing is a median of five blocks after warm-up. Small timings are resolution-limited. Rebenchmark when changing grid size, penalty shape, linear algebra backend or hardware.

**Course comparisons.** HW3 gives 0.6268215 with 36 bisection, 7 Newton and 12 Fisher score evaluations including endpoints. On the local HW4 data, 19 EM updates give 1.023232, matching the independently integrated marginal fit to six decimals. On HW5, 20 exact updates give 1.910000. The 100-update MCEM run with seed 616 and 5,000 simulated replicates per update gives 1.911737. The original homework data stay outside the package.

**Checks.** A fresh R 4.4.1 installation passed the self-contained course demonstration, homework comparisons and timing scripts. The built source passed R CMD check including installed examples, 15 test scripts and the PDF manual. Repository indexes were unavailable during dependency lookup. All required R packages were already installed. The local TeX installation used available fonts and a temporary alphabetical index generator because makeindex was unavailable. No changes to system packages were required.

## 2026-12-13 | 0.4.1 | Clustering in Lecture 5 and study guide chapter 10

**Scope.** Keep the 60 exported names, inputs, stopping status and result types. Lloyd uses translated matrix scores guarded by direct arithmetic. Hierarchical clustering caches the first lower-triangle minimum in each column. The test file clustering.R includes a literal member-pair reference independent of the update recurrence. The R 4.4.1 help for crossprod, max.col, which.min and rowsum documents the product, tie and group order used here. No new runtime dependencies.

**Installed comparisons.** On the seeded 600 × 5 Lloyd problem with four supplied centers, medians over 51 calls fell from 7.99 to 1.93 ms in session A and 8.27 to 2.01 ms in B. Average linkage on 120 rows with distances supplied went from 7.49 to 2.60 ms and from 7.53 to 2.71 ms. Labels, centers, objectives, stopping counts, merge order and heights matched 0.4.0 for the corresponding tests. Additional checks include a 1e12 shift, tied dissimilarities and an extreme representable distance. The stats implementations remained faster on the standard examples.

**Revisit** the rounding guard if changing the matrix backend, and the cache if profiling large or heavily tied datasets. For comparisons between installed versions run development/clustering-benchmark.R with B616_LIB040 pointing to the previous installation and 0.4.1 first on R_LIBS. Pass A or B on the command line from an empty results directory. The optional benchmark uses microbenchmark.

## Future entries

Append the date, version, author or reviewer, course anchor, decision, alternatives, default values, oracle or measured result, and a condition that would justify revisiting the choice.
