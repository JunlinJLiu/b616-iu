#' Binary AdaBoost using weighted classification stumps
#'
#' @param X Finite numeric predictors.
#' @param y Response labels -1 or 1.
#' @param newdata Evaluation matrix with the same feature order.
#' @param rounds Maximum number of stumps.
#' @return A b616_result containing predicted labels, number of stumps,
#'   their errors and coefficients, and prediction margins. Positive ties
#'   are resolved as +1. Status is perfect, no_edge or budget_complete.
#' @details Each round searches all distinct cuts in both directions,
#'   including constant classifiers. A perfect split ends the search.
#' @examples
#' adaboost(matrix(1:6), c(-1,-1,1,1,-1,-1))
#' @export
adaboost <- function(X, y, newdata = X, rounds = 50L) {
  check_matrix(X)
  check_matrix(newdata)
  n <- nrow(X)
  y <- checked_values(y,n,"y")
  if (!all(y %in% c(-1,1)) || ncol(X) != ncol(newdata))
    stop("Check class labels and feature count.", call. = FALSE)
  rounds <- check_count(rounds,"rounds")
  orderings <- lapply(seq_len(ncol(X)), function(j) {
    ix <- order(X[,j])
    list(ix = ix, k = which(!duplicated(X[ix,j],fromLast = TRUE)))
  })
  logw <- numeric(n)
  margin <- numeric(nrow(newdata))
  errors <- alpha <- numeric(rounds)
  steps <- 0L
  status <- "budget_complete"
  for (i in seq_len(rounds)) {
    w <- normalize_log_weights(logw)
    best <- Inf
    for (j in seq_along(orderings)) {
      ix <- orderings[[j]]$ix
      k <- orderings[[j]]$k
      # Left label +1 has error equal to positive mass minus signed left mass.
      err <- sum(w[y > 0])-cumsum(w[ix]*y[ix])[k]
      h <- which.min(pmin(err,1-err))
      if (min(err[h],1-err[h]) < best) {
        best <- min(err[h],1-err[h])
        feature <- j
        left <- if (err[h] < .5) 1 else -1
        split <- k[h]
        cut <- if (split == n) Inf else {
          a <- X[ix[split],j]
          b <- X[ix[split+1L],j]
          mid <- a/2+b/2
          if (mid >= b) a else mid
        }
      }
    }
    predict_one <- function(A) ifelse(A[,feature] <= cut,left,-left)
    fitted <- predict_one(X)
    error <- sum(w[fitted != y])
    if (error >= .5-1e-14) {
      status <- "no_edge"
      break
    }
    steps <- i
    errors[i] <- error
    alpha[i] <- if (error == 0) 1+sum(alpha) else .5*(log1p(-error)-log(error))
    margin <- margin+alpha[i]*predict_one(newdata)
    if (error == 0) {
      status <- "perfect"
      break
    }
    logw <- logw-alpha[i]*y*fitted
  }
  new_result("adaboost",ifelse(margin >= 0,1,-1),status,steps,
             list(errors = errors[seq_len(steps)], alpha = alpha[seq_len(steps)],
                  margin = margin))
}
