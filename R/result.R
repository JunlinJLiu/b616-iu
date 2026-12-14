#' Statistical computation result
#'
#' Each method returns a list of class \code{b616_result}. Inspect named
#' fields directly to compare estimates or extract method-specific diagnostics.
#' @param x A result from a b616 method.
#' @param ... Additional arguments accepted by the print generic.
#' @return The print method returns \code{x} invisibly.
#' @details Every result has \code{method}, \code{estimate}, \code{status},
#' \code{n_eval}, and \code{diagnostics}. Work is measured in integrand
#' points, sampled observations, or input data rows. Deterministic stopping and stochastic
#' precision have separate diagnostics documented by their methods.
#' @examples
#' ans <- quad_integrate(sin, 0, pi)
#' print(ans)
#' ans$diagnostics
#' @export
print.b616_result <- function(x, ...) {
  cat(x$method, " | ", x$status, "\n", sep = "")
  value <- x$estimate
  brief <- if (is.matrix(value)) paste(dim(value), collapse = " x ") else
    if (length(value) > 8L) paste(length(value), "values") else format(value)
  cat("Estimate:", brief, "  Evaluations:", format(x$n_eval), "\n")
  invisible(x)
}

new_result <- function(method, estimate, status, n_eval, diagnostics) {
  structure(list(method = method, estimate = unname(estimate), status = status,
                 n_eval = n_eval, diagnostics = diagnostics), class = "b616_result")
}
