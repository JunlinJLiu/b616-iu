# From the extracted project, install b616 before running this example.
library(b616)
x <- 1e9 + c(-2, -1, 0, 1, 2)
print(c(centered = sample_variance(x)$estimate,
        raw_moment = sample_variance(x, "raw_moment")$estimate,
        reference = stats::var(x)))

# A deterministic example with fixed knots and a fixed design across deletions.
x <- seq(0, 1, length.out = 41)
y <- sin(2*pi*x) + 0.15*cos(31*x)
B <- bspline_basis(x, knots = c(0.25, 0.5, 0.75), degree = 3,
                   boundary = c(0, 1))
D <- diff(diag(ncol(B)), differences = 2)
grid <- c(0, 0.01, 0.1, 1, 10)
scores <- t(vapply(grid, function(lambda) {
  d <- qr_fit(B, y, D, lambda)$diagnostics
  c(edf = d$edf, loocv = d$loocv, gcv = d$gcv)
}, numeric(3)))
print(data.frame(lambda = grid, scores), row.names = FALSE)
cat("Smallest LOOCV on this grid:", grid[which.min(scores[, "loocv"])], "\n")
