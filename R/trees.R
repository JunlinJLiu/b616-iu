#' Regression trees, out-of-bag ensembles and gradient boosting
#'
#' @param X Finite numeric predictor matrix.
#' @param y One finite response per row.
#' @param newdata Numeric matrix with the same feature order.
#' @param depth Maximum split depth. One gives a stump.
#' @param min_leaf Minimum observations per child.
#' @param mtry Number of features sampled per node. Use all features for bagging.
#' @param penalty Nonnegative cost per leaf for bottom-up pruning in SSE units.
#' @param trees Positive number of trees.
#' @param method Bootstrap averaging or squared-loss gradient boosting.
#' @param rate Boosting learning rate in (0,1].
#' @return A b616_result of predictions. A single fit reports training rows
#'   and the fitted tree. An ensemble reports tree count, training predictions,
#'   and, for bagging, out-of-bag counts, predictions and MSE on covered rows.
#' @details Split scores use cumulative sums on centered responses. Tied
#'   values stay together. For zero-one labels this split minimizes weighted
#'   Gini impurity and the leaf means estimate class probabilities.
#'   An internal node stores its feature and threshold.
#'   Left branches use <=. Set a seed for feature sampling or bagging.
#' @examples
#' X <- cbind(x = 1:10)
#' y <- rep(c(0,3), each = 5)
#' regression_tree(X, y)
#' set.seed(616)
#' tree_ensemble(X, y, trees = 10)
#' @export
regression_tree <- function(X, y, newdata = X, depth = 1L, min_leaf = 1L,
                            mtry = ncol(X), penalty = 0) {
  check_matrix(X)
  check_matrix(newdata)
  if (ncol(newdata) != ncol(X)) stop("Feature count mismatch.", call. = FALSE)
  y <- checked_values(y, nrow(X), "y")
  depth <- check_count(depth, "depth", 0L, 50L)
  min_leaf <- check_count(min_leaf, "min_leaf")
  p <- ncol(X)
  mtry <- check_count(mtry, "mtry", 1L, p)
  check_scalar(penalty, "penalty")
  if (penalty < 0) stop("Negative penalty.", call. = FALSE)
  grow <- function(ix, level) {
    n <- length(ix)
    value <- mean(y[ix])
    z <- y[ix]-value
    leaf <- list(value = value, cost = sum(z^2)+penalty, n = n)
    if (!level || n < 2*min_leaf || all(z == 0)) return(leaf)
    features <- if (p == mtry) seq_len(p) else sample.int(p,mtry)
    best <- 0
    for (j in features) {
      ord <- order(X[ix,j])
      x <- X[ix[ord],j]
      k <- which(x[-n] < x[-1L])
      k <- k[k >= min_leaf & n-k >= min_leaf]
      if (!length(k)) next
      u <- cumsum(z[ord])[k]
      gain <- finite_arithmetic(u^2/k+(sum(z)-u)^2/(n-k), "split gain")
      h <- which.max(gain)
      if (gain[h] > best) {
        best <- gain[h]
        feature <- j
        a <- x[k[h]]
        b <- x[k[h]+1L]
        cut <- a/2+b/2
        if (cut >= b || cut < a) cut <- a
      }
    }
    if (best <= 0) return(leaf)
    lt <- X[ix,feature] <= cut
    left <- grow(ix[lt], level-1L)
    right <- grow(ix[!lt], level-1L)
    cost <- left$cost+right$cost
    if (cost >= leaf$cost) return(leaf)
    list(feature = feature, threshold = cut, left = left, right = right,
         cost = cost, n = n, value = value)
  }
  tree <- grow(seq_len(nrow(X)), depth)
  new_result("tree", tree_predict(tree,newdata), "complete", nrow(X), list(tree = tree))
}

tree_predict <- function(tree, X) {
  prediction <- numeric(nrow(X))
  visit <- function(node, ix) {
    if (!length(ix)) return(invisible(NULL))
    if (is.null(node$feature)) {
      prediction[ix] <<- node$value
    } else {
      left <- X[ix,node$feature] <= node$threshold
      visit(node$left, ix[left])
      visit(node$right, ix[!left])
    }
  }
  visit(tree,seq_len(nrow(X)))
  prediction
}

#' @rdname regression_tree
#' @export
tree_ensemble <- function(X, y, newdata = X, trees = 100L, depth = 3L,
                          min_leaf = 1L, mtry = ncol(X), penalty = 0,
                          method = c("bagging","boosting"), rate = .1) {
  method <- match.arg(method)
  check_matrix(X)
  check_matrix(newdata)
  n <- nrow(X)
  y <- checked_values(y, n, "y")
  trees <- check_count(trees, "trees")
  positive(rate, "rate")
  if (rate > 1 || ncol(X) != ncol(newdata)) stop("Check features and rate.", call. = FALSE)
  bag <- method == "bagging"
  initial <- if (bag) 0 else mean(y)
  train <- rep(initial,n)
  pred <- rep(initial,nrow(newdata))
  count <- oob <- numeric(n)
  for (b in seq_len(trees)) {
    ix <- if (bag) sample.int(n,n,TRUE) else seq_len(n)
    target <- if (bag) y[ix] else y-train
    r <- regression_tree(X[ix,,drop=FALSE], target, X, depth, min_leaf, mtry, penalty)
    z <- tree_predict(r$diagnostics$tree, newdata)
    if (bag) {
      absent <- tabulate(ix,nbins=n) == 0L
      oob[absent] <- oob[absent]+r$estimate[absent]
      count <- count+absent
      train <- train+(r$estimate-train)/b
      pred <- pred+(z-pred)/b
    } else {
      train <- train+rate*r$estimate
      pred <- pred+rate*z
    }
  }
  d <- list(fitted = train)
  if (bag) {
    ok <- count > 0
    d$oob_count <- count
    d$oob <- ifelse(ok,oob/count,NA_real_)
    d$oob_mse <- if (any(ok)) mean_square(y[ok]-d$oob[ok]) else NA_real_
  }
  new_result(method, pred, "budget_complete", trees, d)
}
