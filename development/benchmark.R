# Run against the installed package: Rscript --vanilla development/benchmark.R
library(b616)

# Rebuilding the whole trapezoid grid is an independent pedagogical baseline.
full_grids <- function(f, depth) {
  for (level in 0:depth) {
    panels <- 2^level
    y <- f(seq(0, 1, length.out = panels + 1))
    estimate <- (sum(y) - (y[1] + y[length(y)]) / 2) / panels
  }
  estimate
}
depth <- 14L
profile_grid <- function(nested) {
  points <- 0
  f <- function(x) {
    points <<- points + length(x)
    exp(x)
  }
  value <- if (nested) {
    quad_integrate(f, 0, 1, "trapezoid", 1e-16, 0, depth)$estimate
  } else {
    full_grids(f, depth)
  }
  c(value = value, points = points)
}
nested <- profile_grid(TRUE)
full <- profile_grid(FALSE)
stopifnot(abs(nested["value"] - full["value"]) < 1e-13,
          nested["points"] == 2^depth + 1, full["points"] == 2^(depth + 1) + depth)

# Identical stream and transform; count the largest draw request as a memory proxy.
mc_case <- function(batched) {
  set.seed(616)
  n <- 250000L
  largest <- 0L
  draw <- function(k) {
    largest <<- max(largest, k)
    stats::runif(k)
  }
  if (batched) {
    ans <- mc_expect(draw, function(x) x^2, n, 1024L)
    out <- c(mean = ans$estimate, se = ans$diagnostics$mc_se)
  } else {
    y <- draw(n)^2
    out <- c(mean = mean(y), se = stats::sd(y)/sqrt(n))
  }
  c(out, largest_request = largest)
}
stream <- mc_case(TRUE)
whole <- mc_case(FALSE)
stopifnot(isTRUE(all.equal(unname(stream[1:2]), unname(whole[1:2]), tolerance = 1e-12)),
          stream[3] == 1024, whole[3] == 250000)
median_ms <- function(fun, repetitions = 5L, calls = 25L) {
  fun()
  block_ms <- replicate(repetitions, {
    duration <- system.time(for (i in seq_len(calls)) fun(), gcFirst = FALSE)
    unname(duration["elapsed"]) * 1000 / calls
  })
  median(block_ms)
}
print(rbind(nested = nested, full = full))
print(rbind(batched = stream, full = whole))
print(c(nested_ms = median_ms(function() profile_grid(TRUE)),
        full_grid_ms = median_ms(function() profile_grid(FALSE)),
        batched_mc_ms = median_ms(function() mc_case(TRUE)),
        full_mc_ms = median_ms(function() mc_case(FALSE))))
print(sessionInfo())
