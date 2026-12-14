#' Low-dimensional coordinates and clustering
#'
#' @param X Numeric matrix with observations in rows.
#' @param components Number of coordinates to retain.
#' @param distances Symmetric nonnegative dissimilarity matrix with zero diagonal.
#' @param centers Explicit initial center matrix, or a positive number of
#'   distinct observed rows to sample as initial centers.
#' @param max_iter Maximum complete assignment and mean updates.
#' @param linkage Single, complete or average distance between clusters.
#' @return PCA and classical MDS give b616_result objects with coordinates,
#'   observation counts and spectral diagnostics. PCA returns center, loadings
#'   and explained fractions. MDS returns all eigenvalues. K-means gives labels,
#'   iteration count, centers and within-cluster sum of squares. Agglomeration
#'   returns a list with merge indices (negative for leaves), heights and linkage.
#' @details PCA centers columns. MDS retains positive eigenvalues. Lloyd updates
#'   use first-minimum ties and repair empty groups with the worst represented
#'   observation from a nonsingleton group. Check status before interpreting labels.
#'
#'   For \code{kmeans_fit}, a matrix product scores the centers relative to
#'   the first observation. Direct squared distances handle close scores,
#'   empty groups, extreme scales and score tables over four million entries.
#'   Each iteration costs \eqn{O(nkp)} for n points, k centers and p features.
#'
#'   For \code{agglomerate}, average linkage weights each cluster by its
#'   observation count. Exactly symmetric inputs use cached minima below
#'   the diagonal. Ties use the first minimum in column order. Nearly
#'   symmetric inputs accepted by \code{isSymmetric} use a full scan.
#'   Worst-case time is \eqn{O(n^3)} with \eqn{O(n^2)} storage.
#' @examples
#' X <- rbind(c(0, 1), c(1, 0), c(4, 5), c(5, 4))
#' D <- as.matrix(stats::dist(X))
#' pca_fit(X)
#' classical_mds(D)
#' kmeans_fit(X, X[c(1,3), ])
#' agglomerate(D)
#' @export
pca_fit <- function(X, components = min(nrow(X)-1L,ncol(X))) {
  check_matrix(X)
  k <- check_count(components, "components", 1, min(nrow(X)-1L,ncol(X)))
  center <- colMeans(X)
  A <- sweep(X,2,center,"-")
  f <- svd(A, nu = 0, nv = k)
  if (f$d[1] == 0) stop("No variation.", call. = FALSE)
  v <- (f$d/f$d[1])^2
  new_result("pca", A %*% f$v, "complete", nrow(A),
             list(center = center, loadings = f$v, explained = v[seq_len(k)]/sum(v),
                  singular_values = f$d))
}

check_dist <- function(d) {
  check_matrix(d, TRUE)
  exact <- all(d == t(d))
  if (nrow(d) < 2 || (!exact && !isSymmetric(unname(d))) || any(d < 0) || any(diag(d) != 0))
    stop("Expected symmetric distances with zero diagonal.", call. = FALSE)
  invisible(exact)
}

#' @rdname pca_fit
#' @export
classical_mds <- function(distances, components = 2L) {
  check_dist(distances)
  n <- nrow(distances)
  k <- check_count(components, "components", 1, n-1L)
  s <- finite_arithmetic(distances^2, "squared distances")
  B <- sweep(s-rowMeans(s), 2, colMeans(s), "-") + mean(s)
  f <- eigen(-B/2,symmetric = TRUE)
  if (f$values[k] <= max(abs(f$values))*n*.Machine$double.eps)
    stop("Insufficient positive eigenvalues.", call. = FALSE)
  Z <- sweep(f$vectors[,seq_len(k),drop=FALSE],2,sqrt(f$values[seq_len(k)]),"*")
  new_result("classical_mds", Z, "complete", n, list(eigenvalues = f$values))
}

#' @rdname pca_fit
#' @export
kmeans_fit <- function(X, centers, max_iter = 100L) {
  check_matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  max_iter <- check_count(max_iter, "max_iter")
  if (is_real_vector(centers)) {
    rows <- unique(X)
    k <- check_count(centers,"centers",1,nrow(rows))
    centers <- rows[sample.int(nrow(rows),k),,drop=FALSE]
  } else {
    check_matrix(centers)
    k <- nrow(centers)
    # Distinct first coordinates suffice to prove that k rows are distinct.
    if (k > n || ncol(centers) != p ||
        (anyDuplicated(X[seq_len(k),1L]) && nrow(unique(X)) < k))
      stop("Invalid initial centers.", call. = FALSE)
  }
  storage.mode(X) <- storage.mode(centers) <- "double"
  labels <- integer(n)
  status <- "max_iter"
  # Center only the assignment calculation. Keep the original units and
  # the original summation order for the means and returned objective.
  origin <- X[1L,]
  use_scores <- as.double(n)*k <= 4e6
  if (use_scores) {
    xt <- t(unname(X)) - origin
    xscale <- max(abs(xt))
    limit <- sqrt(.Machine$double.xmax/(8*p))
    index <- seq_len(n)
  }
  for (i in seq_len(max_iter)) {
    direct <- !use_scores
    if (use_scores) {
      ct <- t(unname(centers)) - origin
      magnitude <- max(xscale,abs(ct))
      direct <- magnitude > limit || magnitude < sqrt(.Machine$double.xmin)
    }
    if (!direct) {
      # ||x||^2 is constant across centers. Each column of the product
      # contains all k dot products for one observation.
      scores <- t(crossprod(ct,xt) - colSums(ct*ct)/2)
      group <- max.col(scores,ties.method="first")
      counts <- tabulate(group,nbins=k)
      best <- scores[index+n*(group-1L)]
      tol <- 64*.Machine$double.eps*p*magnitude^2
      direct <- any(counts == 0L) || sum(scores >= best - tol) > n
    }
    if (direct) {
      # Near ties and empty groups require the original squared distances.
      loss <- rep(Inf,n)
      group <- integer(n)
      for (j in seq_len(k)) {
        d <- finite_arithmetic(rowSums(sweep(X,2,centers[j,],"-")^2), "distance")
        hit <- d < loss
        group[hit] <- j
        loss[hit] <- d[hit]
      }
      counts <- tabulate(group,nbins=k)
      for (j in which(counts == 0L)) {
        ix <- which.max(ifelse(counts[group] > 1L, loss, -Inf))
        counts[group[ix]] <- counts[group[ix]]-1L
        group[ix] <- j
        counts[j] <- 1L
      }
    }
    if (identical(group,labels)) {
      status <- "converged"
      break
    }
    labels <- group
    totals <- rowsum(X,labels,reorder=FALSE)
    order_id <- match(seq_len(k),as.integer(rownames(totals)))
    centers <- totals[order_id,,drop=FALSE]/counts
  }
  new_result("kmeans",labels,status,i,list(centers = centers,
    withinss = sum((X-centers[labels,,drop=FALSE])^2)))
}

#' @rdname pca_fit
#' @export
agglomerate <- function(distances, linkage = c("average","single","complete")) {
  linkage <- match.arg(linkage)
  symmetric <- check_dist(distances)
  n <- nrow(distances)
  code <- -seq_len(n)
  size <- rep(1,n)
  height <- numeric(n-1L)
  merge <- matrix(0L,n-1L,2L)
  large <- linkage == "average" && max(distances) > .Machine$double.xmax/(2*n)
  d <- unname(distances)
  storage.mode(d) <- "double"
  diag(d) <- Inf
  if (symmetric) {
    # Use each pair once, in the same order as which.min(d). The first
    # minimum of a symmetric matrix is always below the diagonal.
    lower <- d
    lower[upper.tri(lower,diag=TRUE)] <- Inf
    nearest <- max.col(-t(lower),ties.method="first")
    low <- lower[cbind(nearest,seq_len(n))]
    nearest[n] <- 0L
    lower <- NULL
  }
  for (i in seq_len(n-1L)) {
    if (symmetric) {
      b <- which.min(low)
      a <- nearest[b]
    } else {
      # isSymmetric() also accepts tiny discrepancies. Preserve both sides
      # in this case, including the original orientation of the first merge.
      pos <- which.min(d)-1
      a <- pos %% n + 1
      b <- pos %/% n + 1
    }
    height[i] <- d[a,b]
    merge[i,1L] <- code[a]
    merge[i,2L] <- code[b]
    if (i == n-1L) break
    da <- d[a,]
    db <- d[b,]
    total <- size[a]+size[b]
    if (large) {
      # A weighted sum can overflow even when its mean is representable.
      active <- is.finite(da) & is.finite(db)
      values <- rep(Inf,n)
      values[active] <- da[active]+(db[active]-da[active])*(size[b]/total)
    } else {
      values <- switch(linkage, single = pmin(da,db), complete = pmax(da,db),
                       average = (size[a]*da+size[b]*db)/total)
    }
    # Reuse a for the merged cluster. Retire b without shrinking d.
    values[a] <- values[b] <- Inf
    d[a,] <- values
    d[,a] <- values
    d[b,] <- Inf
    d[,b] <- Inf
    code[a] <- i
    size[a] <- total
    if (!symmetric) next
    low[b] <- Inf
    nearest[b] <- 0L
    # A column loses its previous minimum only if it pointed to a or b.
    # Otherwise the only new candidate below the diagonal is row a.
    refresh <- nearest == a | nearest == b
    refresh[a] <- a < n
    values[a:n] <- Inf
    better <- values < low | (values == low & a < nearest)
    nearest[better] <- a
    low[better] <- values[better]
    for (j in which(refresh)) {
      h <- j + which.min(d[(j+1L):n,j])
      nearest[j] <- h
      low[j] <- d[h,j]
    }
  }
  list(merge = merge, height = height, linkage = linkage)
}

#' Linear support vector classification with optional free threshold
#'
#' @param X Numeric design. For soft or hard margins omit the constant column.
#' @param y Labels coded -1 and 1.
#' @param cost Positive multiplier of summed hinge losses (lecture lambda). Ignored for hard margins.
#' @param tol Relative primal-dual gap tolerance.
#' @param max_iter Maximum sweeps of at most n coordinate or pair updates.
#' @param margin Default origin preserves the original through-zero model.
#'   Soft and hard fit an unpenalized threshold b.
#' @return A b616_result with coefficient vector, sweep count, dual weights,
#'   training scores, objective and gap. Status is converged or max_iter.
#'   Soft and hard fits also return b, slack, dual, updates and margin in diagnostics.
#'   Score new rows with X times estimate minus b. Hard fits minimize half
#'   the squared norm subject to unit signed margins. An infinite objective
#'   indicates no feasible separator found. Budget exhaustion alone cannot
#'   prove infeasibility. Origin penalizes every supplied column.
#'   Free thresholds use paired dual updates preserving sum(alpha*y)=0.
#'   Each pair costs O(n p) without storing a Gram matrix.
#' @examples
#' svm_linear(matrix(c(-2,-1,1,2)), c(-1,-1,1,1))
#' svm_linear(matrix(1:4), c(-1,-1,1,1), margin = "hard")
#' @export
svm_linear <- function(X, y, cost = 1, tol = 1e-6, max_iter = 1000L,
            margin = c("origin", "soft", "hard")) {
  margin <- match.arg(margin)
  check_matrix(X)
  n <- nrow(X)
  y <- checked_values(y,n,"y")
  if (!all(y %in% c(-1,1)) || length(unique(y)) < 2L)
    stop("Supply both classes -1 and 1.", call. = FALSE)
  positive(cost,"cost")
  positive(tol,"tol")
  max_iter <- check_count(max_iter,"max_iter")
  if (margin != "origin") return(svm_pairs(X,y,cost,tol,max_iter,margin == "hard"))
  Z <- X*y
  norm2 <- finite_arithmetic(rowSums(Z^2),"squared row norms")
  alpha <- numeric(n)
  w <- numeric(ncol(X))
  status <- "max_iter"
  for (k in seq_len(max_iter)) {
    for (i in seq_len(n)) {
      a <- if (norm2[i] == 0) cost else
        min(cost, max(0,alpha[i] + (1-sum(w*Z[i,]))/norm2[i]))
      w <- w+(a-alpha[i])*Z[i,]
      alpha[i] <- a
    }
    scores <- drop(X %*% w)
    primal <- sum(w^2)/2 + cost*sum(pmax(0,1-y*scores))
    gap <- primal - (sum(alpha)-sum(w^2)/2)
    if (gap <= tol*max(1,primal)) {
      status <- "converged"
      break
    }
  }
  new_result("linear_svm",w,status,k,list(alpha=alpha,scores=scores,objective=primal,gap=gap))
}
