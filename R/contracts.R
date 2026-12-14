# Shared numerical boundary. Method-specific assumptions live with the method.
is_real_vector <- function(x) {
  (is.double(x) || is.integer(x)) && is.null(dim(x)) && !is.object(x)
}

check_scalar <- function(x, name) {
  if (!is_real_vector(x) || length(x) != 1L || !is.finite(x)) {
    stop(name, " must be a finite numeric scalar.", call. = FALSE)
  }
}

check_count <- function(x, name, minimum = 1L, maximum = .Machine$integer.max) {
  check_scalar(x, name)
  if (x < minimum || x > maximum || x != floor(x)) {
    stop(name, " must be a whole number from ", minimum, " to ", maximum,
         ".", call. = FALSE)
  }
  as.integer(x)
}

check_function <- function(f, name) {
  if (!is.function(f)) stop(name, " must be a function.", call. = FALSE)
}

checked_values <- function(x, n, name) {
  if (!is_real_vector(x) || length(x) != n || any(!is.finite(x))) {
    stop(name, " must return one finite numeric value per point.", call. = FALSE)
  }
  as.double(x)
}

finite_arithmetic <- function(x, context) {
  if (any(!is.finite(x))) {
    stop("Numerical overflow in ", context, ". Rescale the problem.", call. = FALSE)
  }
  x
}

check_vector <- function(x, name, minimum = 1L) {
  if (!is_real_vector(x) || length(x) < minimum || any(!is.finite(x)))
    stop(name, " must be a finite numeric vector of length >= ", minimum, ".", call. = FALSE)
}

positive <- function(x, name) {
  check_scalar(x, name)
  if (x <= 0) stop(name, " must be positive.", call. = FALSE)
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
}

check_matrix <- function(X, square = FALSE) {
  if (!valid_design(X) || (square && nrow(X) != ncol(X)))
    stop("Expected a finite ", if (square) "square ", "numeric matrix.", call. = FALSE)
}
