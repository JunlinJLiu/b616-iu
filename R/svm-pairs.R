# Signed dual variables beta = y*alpha have zero sum. A transfer
# beta[i] += step, beta[j] -= step preserves this constraint.
svm_pairs <- function(X, y, cost, tol, max_iter, hard) {
  n <- nrow(X)
  pos <- y == 1
  origin <- as.double(X[1,])
  A <- finite_arithmetic(sweep(X, 2, origin, "-"), "centered design")
  if (hard && nrow(unique(A)) < nrow(unique(cbind(A,y))))
    stop("Opposite labels at the same point preclude a hard margin.", call. = FALSE)
  cap <- if (hard) Inf else cost
  lower <- ifelse(pos, 0, -cap)
  upper <- ifelse(pos, cap, 0)
  beta <- numeric(n)
  w <- numeric(ncol(X))
  status <- "max_iter"
  updates <- 0
  for (k in seq_len(max_iter)) {
    for (pair in seq_len(n)) {
      r <- finite_arithmetic(y - drop(A %*% w), "SVM residual")
      i <- which.max(replace(r, beta >= upper, -Inf))
      j <- which.min(replace(r, beta <= lower, Inf))
      rise <- r[i] - r[j]
      if (rise <= 0) break
      delta <- A[i,] - A[j,]
      curvature <- finite_arithmetic(sum(delta^2), "SVM curvature")
      bound <- min(upper[i]-beta[i], beta[j]-lower[j])
      if (curvature == 0 && any(delta != 0))
        stop("SVM curvature underflow. Rescale the design.", call. = FALSE)
      if (curvature == 0 && !is.finite(bound))
        stop("Opposite labels at the same point preclude a hard margin.", call. = FALSE)
      step <- if (curvature == 0) bound else min(bound, rise/curvature)
      beta[i] <- min(upper[i], beta[i]+step)
      beta[j] <- max(lower[j], beta[j]-step)
      w <- w + step*delta
      updates <- updates+1
    }
    # Refresh from the dual to avoid incremental drift.
    w <- finite_arithmetic(drop(crossprod(A,beta)), "dual coefficients")
    alpha <- beta*y
    dual <- finite_arithmetic(sum(alpha)-sum(w^2)/2, "dual objective")
    raw <- drop(A %*% w)
    coef <- w
    if (hard) {
      # Make the current separating direction primal feasible before
      # measuring the gap. Keep the dual unscaled.
      left <- max(raw[!pos])
      right <- min(raw[pos])
      scale <- if (right > left) 2/(right-left) else 1
      coef <- w*scale
      offset <- (left/2+right/2)*scale
    } else {
      # Minimize hinge loss in b. Its slope starts at -n_negative
      # and increases by one at each knot x'w-y.
      m <- sum(!pos)
      knots <- sort(raw-y, partial=c(m,m+1L))
      offset <- knots[m]/2 + knots[m+1L]/2
    }
    b <- finite_arithmetic(offset+sum(origin*coef), "SVM threshold")
    scores <- finite_arithmetic(drop(A %*% coef)-offset, "SVM scores")
    slack <- pmax(0,1-y*scores)
    primal <- finite_arithmetic(sum(coef^2)/2 + if (hard) 0 else cost*sum(slack),
                                "SVM objective")
    feasible <- !hard || max(slack) <= min(tol,1e-7)
    if (!feasible) primal <- Inf
    gap <- primal-dual
    if (feasible && abs(gap) <= tol*max(1,primal) &&
        abs(sum(beta)) <= tol*max(1,sum(alpha))) {
      status <- "converged"
      break
    }
  }
  new_result("linear_svm",coef,status,k,list(alpha=alpha,scores=scores,
    objective=primal,gap=gap,b=b,slack=slack,dual=dual,updates=updates,
    margin=if (hard) "hard" else "soft"))
}

