library(b616)

for (rule in c("trapezoid", "simpson", "romberg")) {
  points <- numeric()
  batches <- integer()
  tracked <- function(x) {
    points <<- c(points, x)
    batches <<- c(batches, length(x))
    exp(x)
  }
  ans <- quad_integrate(tracked, 0, 1, method = rule)
  stopifnot(inherits(ans, "b616_result"), ans$status == "converged",
            abs(ans$estimate - expm1(1)) < 2e-6,
            length(points) == ans$n_eval, !anyDuplicated(points),
            ans$n_eval == 2^ans$diagnostics$levels + 1,
            length(batches) == ans$diagnostics$levels + 1,
            ans$diagnostics$error_indicator <= ans$diagnostics$threshold)
  rev <- quad_integrate(exp, 1, 0, method = rule)
  stopifnot(isTRUE(all.equal(rev$estimate, -ans$estimate)))
}

zero <- quad_integrate(function(x) stop("must skip callback"), 2, 2)
stopifnot(zero$n_eval == 0, zero$estimate == 0)
cubic <- quad_integrate(function(x) x^3, -1, 2)
stopifnot(abs(cubic$estimate - 15/4) < 1e-14, cubic$n_eval == 17)
near_zero <- quad_integrate(sin, -1, 1, rel_tol = 0)
stopifnot(abs(near_zero$estimate) < 1e-14)
limited <- quad_integrate(exp, 0, 1, "trapezoid", 1e-15, 0, 2L)
stopifnot(limited$status == "max_levels", limited$n_eval == 5,
          limited$diagnostics$error_indicator > limited$diagnostics$threshold)
stopifnot(inherits(try(quad_integrate(function(x) 1, 0, 1), silent = TRUE), "try-error"),
          inherits(try(quad_integrate(log, 0, 1), silent = TRUE), "try-error"),
          inherits(try(quad_integrate(sin, 0, 1, abs_tol = 0, rel_tol = 0),
                       silent = TRUE), "try-error"),
          inherits(try(quad_integrate(sin, 0, 1, max_levels = 2.5),
                       silent = TRUE), "try-error"),
          inherits(try(quad_integrate(identity, 1, 1 + .Machine$double.eps),
                       silent = TRUE), "try-error"))
for (rule in c("trapezoid", "simpson", "romberg")) {
  wave <- function(x) sin(4 * pi * x)^2
  a <- quad_integrate(wave, 0, 1, rule)
  stopifnot(a$status == "converged", abs(a$estimate - .5) < 1e-6,
            a$n_eval == 2^a$diagnostics$levels + 1,
            quad_integrate(wave, 0, 1, rule, max_levels=2)$status == "max_levels")
}
