library(b616)

x <- 1e9 + c(-2, -1, 0, 1, 2)
v <- sample_variance(x)
stopifnot(all.equal(v$estimate, 2.5), all.equal(v$estimate, var(x)),
          all.equal(sample_variance(2^53 + c(0, 2))$estimate, 2),
          abs(sample_variance(x, "raw_moment")$estimate - 2.5) > 1,
          sample_variance(rep(1e200, 3))$estimate == 0,
          all.equal(sample_variance(1:5, "raw_moment")$estimate, var(1:5)),
          inherits(try(sample_variance(1), silent = TRUE), "try-error"))

x <- seq(-1, 1, length.out = 24)
X <- cbind(intercept = 1, x = x, squared = x^2)
y <- sin(3*x) + 0.7*x^2
plain <- qr_fit(X, y)
ref <- lm(y ~ x + I(x^2))
close_to <- function(a, b) isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-10))
stopifnot(close_to(plain$estimate, coef(ref)), identical(names(plain$estimate), colnames(X)),
          close_to(plain$diagnostics$leverage, hatvalues(ref)),
          close_to(plain$diagnostics$edf, 3),
          close_to(qr_fit(2*X, y)$diagnostics$fitted, fitted(ref)))

B <- splines::bs(x, knots = c(-0.4, 0.3), Boundary.knots = c(-1, 1), intercept = TRUE)
D <- diff(diag(ncol(B)), differences = 2)
lambda <- 0.7
fit <- qr_fit(B, y, D, lambda)
# Direct equations on a small, well-conditioned example serve as an oracle.
A <- crossprod(B) + lambda * crossprod(D)
coeff <- solve(A, crossprod(B, y))
S <- B %*% solve(A, t(B))
stopifnot(close_to(fit$estimate, drop(coeff)), close_to(fit$diagnostics$leverage, diag(S)),
          close_to(fit$diagnostics$edf, sum(diag(S))),
          close_to(fit$diagnostics$gcv, mean((y - S %*% y)^2)/(1 - sum(diag(S))/length(y))^2))
deleted <- vapply(seq_along(y), function(i) {
  other <- qr_fit(B[-i, , drop = FALSE], y[-i], D, lambda)
  y[i] - sum(B[i, ] * other$estimate)
}, numeric(1))
stopifnot(close_to(fit$diagnostics$loocv, mean(deleted^2)))
saturated <- qr_fit(diag(3), 1:3)
stopifnot(is.na(saturated$diagnostics$loocv), is.na(saturated$diagnostics$gcv),
          inherits(try(qr_fit(cbind(x,x), y), silent = TRUE), "try-error"),
          inherits(try(qr_fit(X, y, lambda = 1), silent = TRUE), "try-error"),
          inherits(try(qr_fit(X, y, D = diag(2)), silent = TRUE), "try-error"))
