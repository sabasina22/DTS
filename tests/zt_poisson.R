# The zero-truncated Poisson sampler against its exact probabilities, by a
# chi-square test for each lambda. The sampler uses shifted Poisson rejection
# below lambda = 1 and rejects zeros from there on, so the grid covers both sides.

library(DTS)

n <- 200000
min_expected <- 10
family_wise_error <- 1e-3
lambdas <- c(0.001, 0.01, 0.1, 0.5, 0.999, 1, 1.5, 2, 5, 20, 100)

p_value <- function(draws, lambda) {
  expected <- length(draws) * dpois(1:400, lambda) / -expm1(-lambda)
  # Values with a small expected count share one cell.
  own_cell <- expected >= min_expected
  observed <- tabulate(draws, 400)
  observed <- c(observed[own_cell], length(draws) - sum(observed[own_cell]))
  expected <- c(expected[own_cell], length(draws) - sum(expected[own_cell]))
  last <- length(expected)
  if (expected[last] < min_expected) {
    observed <- c(observed[seq_len(last - 2)], sum(observed[c(last - 1, last)]))
    expected <- c(expected[seq_len(last - 2)], sum(expected[c(last - 1, last)]))
  }
  pchisq(sum((observed - expected)^2 / expected), length(expected) - 1,
         lower.tail = FALSE)
}

set.seed(1)
p <- vapply(lambdas, function(lambda) {
  draws <- DTS:::zt_poisson_cpp(rep(lambda, n))
  stopifnot(draws >= 1, draws == floor(draws))
  p_value(draws, lambda)
}, numeric(1))
stopifnot(all(p > family_wise_error / length(lambdas)))

# The test must be able to fail: 1 + Poisson(lambda) is a different distribution.
stopifnot(p_value(1 + rpois(n, 0.5), 0.5) < 1e-10)

# As lambda goes to 0 the distribution becomes a point mass at 1.
stopifnot(DTS:::zt_poisson_cpp(rep(c(1e-12, 1e-300), each = 1000)) == 1)
