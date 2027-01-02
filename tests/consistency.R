# Consistency of rdts() with ddts() over a grid of parameters.
#
# The two share only the Levy mass: ddts() runs a recursion on coefficients
# computed in C++, while rdts() simulates a compound Poisson sum by rejection
# from the tempering function. Each grid point draws a sample and compares it
# with the pmf by a chi-square goodness-of-fit test.

library(DTS)

# ddts() is compared value by value on 0:max_x, and everything above max_x is one
# cell. max_x must stay below 173, where the "discrete-truncated-stable" pmf
# becomes NaN.
max_x <- 60
min_expected <- 10
family_wise_error <- 1e-3

# The values of eta keep a visible share of the mass on 0:max_x. eta = 0.05 also
# gives small Poisson rates, where zero-truncated Poisson draws use
# shifted Poisson rejection instead of rejecting zeros.
alphas <- c(0.1, 0.5, 0.9)
grid <- list(
  "discrete-stable" = list(
    tp = list(numeric()), eta = c(0.05, 0.2, 0.5), n = 20000
  ),
  "discrete-truncated-stable" = list(
    tp = list(0.3, 1, 5), eta = c(0.05, 1, 5), n = 20000
  ),
  "discrete-pRDTS" = list(
    tp = list(c(0.5, 1), c(1.2, 0.5), c(2, 3)), eta = c(0.05, 1, 5), n = 20000
  ),
  # Algorithm F1 is used for a = 0.05, F2 for a = 1 and 5, and either one for
  # a = 0.2, depending on alpha.
  "poisson-tweedie" = list(
    tp = list(0.05, 0.2, 1, 5), eta = c(0.05, 1, 5), n = 20000
  ),
  "exp-tempering" = list(
    tp = list(0.2, 1, 10), eta = c(0.05, 1, 5), n = 20000
  ),
  # beta must exceed alpha here and for "Pareto-tempering".
  "beta-prime-tempering" = list(
    tp = list(c(2, 1), c(5, 0.5), c(2, 1, 0.5), c(1.5, 3, 5)),
    eta = c(0.05, 1, 5), n = 20000
  ),
  # Smaller, because every proposal needs a numerical integral.
  "Pareto-tempering" = list(
    tp = list(1.5, 5), eta = c(0.05, 1), n = 3000
  )
)

# Merge neighbouring cells, left to right, until each expects min_expected draws.
merge_cells <- function(expected) {
  cell <- integer(length(expected))
  current <- 1L
  total <- 0
  for (i in seq_along(expected)) {
    cell[i] <- current
    total <- total + expected[i]
    if (total >= min_expected) {
      current <- current + 1L
      total <- 0
    }
  }
  # The cells left over at the end may expect too few draws to stand alone.
  pmin(cell, max(1L, current - 1L))
}

compare <- function(seed, n, alpha, eta, tp, tf, c, zt) {
  call <- sprintf(
    "set.seed(%d); rdts(%d, %g, %g, %s, \"%s\", c = %g, zt = %s)",
    seed, n, alpha, eta, deparse(tp), tf, c, zt
  )
  result <- function(problem = "", statistic = 0, df = 0) {
    data.frame(call = call, problem = problem, statistic = statistic, df = df)
  }

  set.seed(seed)
  sampled <- tryCatch(
    list(draws = rdts(n, alpha, eta, tp, tf, c = c, zt = zt),
         pmf = ddts(0:max_x, alpha, eta, tp, tf, zt = zt)),
    error = function(e) conditionMessage(e)
  )
  if (is.character(sampled)) {
    return(result(paste("error:", sampled)))
  }
  draws <- sampled$draws
  pmf <- sampled$pmf

  if (length(draws) != n || !all(is.finite(draws)) ||
      any(draws < zt | draws != floor(draws))) {
    return(result("draws are not n integers in the support"))
  }
  # The tolerances allow for rounding: "discrete-truncated-stable" subtracts
  # nearly equal numbers in the far tail, and gives values near -1e-16.
  if (!all(is.finite(pmf)) || any(pmf < -1e-12) || sum(pmf) > 1 + 1e-6) {
    return(result("pmf is not a set of probabilities"))
  }

  expected <- n * c(pmf, max(0, 1 - sum(pmf)))
  observed <- tabulate(pmin(draws, max_x + 1) + 1, nbins = max_x + 2)
  cell <- merge_cells(expected)
  expected <- tapply(expected, cell, sum)
  observed <- tapply(observed, cell, sum)
  if (length(expected) < 2) {
    return(result("only one cell, so nothing was compared"))
  }
  result(statistic = sum((observed - expected)^2 / expected),
         df = length(expected) - 1)
}

results <- list()
check <- function(...) {
  # A seed for each comparison, so that a failure can be reproduced on its own.
  seed <- length(results) + 1L
  results[[seed]] <<- compare(seed, ...)
}

for (tf in names(grid)) {
  family <- grid[[tf]]
  for (tp in family$tp) for (alpha in alphas) for (eta in family$eta) {
    for (zt in c(FALSE, TRUE)) {
      check(family$n, alpha, eta, tp, tf, c = 1, zt = zt)
    }
  }
  # Any upper bound on the tempering function is a valid c: it changes the
  # rejection rate, but not the distribution.
  check(family$n, 0.5, family$eta[2], family$tp[[1]], tf, c = 1.5, zt = FALSE)
}

results <- do.call(rbind, results)
results$p_value <- pchisq(results$statistic, results$df, lower.tail = FALSE)

# Each comparison alone (Bonferroni), then all of them together, which detects
# an error too small to show at any one grid point.
failed <- results$problem != "" |
  results$p_value < family_wise_error / nrow(results)
if (any(failed)) {
  bad <- results[failed, ]
  # Printed here because stop() truncates long messages.
  cat(paste0(bad$call, "\n    ",
             ifelse(bad$problem != "", bad$problem,
                    sprintf("chi-square = %.1f on %d df, p = %.2g",
                            bad$statistic, as.integer(bad$df), bad$p_value)),
             "\n"), sep = "")
  stop(sum(failed), " of ", nrow(results),
       " comparisons of rdts() with ddts() failed")
}
overall <- pchisq(sum(results$statistic), sum(results$df), lower.tail = FALSE)
if (overall < family_wise_error) {
  stop(sprintf("rdts() and ddts() disagree over the whole grid, p = %.2g",
               overall))
}
cat(nrow(results), "comparisons of rdts() with ddts() passed; smallest p =",
    format(min(results$p_value), digits = 2), "and overall p =",
    format(overall, digits = 2), "\n")
