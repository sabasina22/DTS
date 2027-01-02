# Goodness-of-fit tools for random samples of counts. Used by
# tests/goodness_of_fit.R and by the "simulation-checks" vignette.
#
# x is a sample, and p holds the exact probabilities of 0, 1, ..., length(p) - 1.
# Larger values share one tail cell, so heavy tails need no special treatment.

# Randomized probability integral transform. A count has jumps in its
# distribution function F, so F(x) is not uniform. Spreading each x uniformly
# over the jump from F(x - 1) to F(x) gives exactly U(0, 1) values when the
# sample follows p, and the usual tests for continuous data become valid.
gof_uniform <- function(x, p) {
  cdf <- c(0, pmin(cumsum(p), 1), 1)
  cell <- pmin(x, length(p)) + 1
  cdf[cell] + runif(length(x)) * (cdf[cell + 1] - cdf[cell])
}

# Limiting distribution of the Cramer-von Mises statistic for U(0, 1) data
# (Anderson and Darling, 1952), upper tail.
cvm_p_value <- function(w) {
  j <- 0:20
  y <- (4 * j + 1)^2 / (16 * w)
  terms <- exp(lgamma(j + 0.5) - lgamma(0.5) - lgamma(j + 1) - 2 * y) *
    sqrt(4 * j + 1) * besselK(y, 0.25, expon.scaled = TRUE)
  min(1, max(0, 1 - sum(terms) / (pi * sqrt(w))))
}

# Chi-square test, merging neighbouring cells until each expects 10 draws.
chi_square_p_value <- function(x, p) {
  expected <- length(x) * c(p, max(0, 1 - sum(p)))
  observed <- tabulate(pmin(x, length(p)) + 1, length(p) + 1)
  cell <- integer(length(expected))
  current <- 1
  total <- 0
  for (i in seq_along(expected)) {
    cell[i] <- current
    total <- total + expected[i]
    if (total >= 10) {
      current <- current + 1
      total <- 0
    }
  }
  cell <- pmin(cell, max(1, current - 1))
  expected <- rowsum(expected, cell)
  observed <- rowsum(observed, cell)
  if (length(expected) < 2) return(NA_real_)
  pchisq(sum((observed - expected)^2 / expected), length(expected) - 1,
         lower.tail = FALSE)
}

# p-values of all tests. pgf is the exact generating function s -> E[s^X].
gof_tests <- function(x, p, pgf) {
  n <- length(x)
  u <- gof_uniform(x, p)
  sorted <- sort(u)
  w <- 1 / (12 * n) + sum((sorted - (2 * seq_len(n) - 1) / (2 * n))^2)

  # Number of draws beyond a point that about 1% of them should exceed
  beyond <- pmax(0, 1 - cumsum(p))
  cut <- if (any(beyond <= 0.01)) which(beyond <= 0.01)[1] else length(p)
  tail_p <- if (beyond[cut] > 1e-12) {
    binom.test(sum(x > cut - 1), n, beyond[cut])$p.value
  } else NA_real_

  # s^X is bounded, so its mean is easy to test even when E[X] is infinite.
  s <- 0.5
  z_pgf <- (mean(s^x) - pgf(s)) / sqrt((pgf(s^2) - pgf(s)^2) / n)

  # Consecutive draws should be uncorrelated.
  z_lag <- sqrt(n) * cor(u[-1], u[-n])

  c(chi_square = chi_square_p_value(x, p),
    kolmogorov_smirnov = suppressWarnings(ks.test(u, "punif")$p.value),
    cramer_von_mises = cvm_p_value(w),
    tail = tail_p,
    generating_function = 2 * pnorm(-abs(z_pgf)),
    independence = 2 * pnorm(-abs(z_lag)))
}

# Generating function of a DTS distribution, by numerical integration. It does
# not use the package's formulas, so it checks ddts() as well as rdts():
#   E[s^X] = exp(-eta A(1 - s)),
#   A(r) = integral of (1 - e^{-r x}) q(x) x^{-1 - alpha} over x > 0.
# When q(x) = E[e^{-x S}], this is
#   A(r) = Gamma(1 - alpha) / alpha E[(S + r)^alpha - S^alpha].
dts_pgf <- function(alpha, eta, tp, tf, zt = FALSE) {
  int <- function(f, lower, upper) {
    integrate(f, lower, upper, rel.tol = 1e-9, subdivisions = 1000)$value
  }
  over_x <- function(q, upper = Inf) function(r) {
    # Substituting x = y^(1 / (1 - alpha)) removes the singularity at 0.
    b <- 1 / (1 - alpha)
    f <- function(x) -expm1(-r * x) * q(x) * x^(-1 - alpha)
    near <- min(1, upper)
    g <- function(y) b * -expm1(-r * y^b) / y^b * q(y^b)
    int(g, 0, near^(1 / b)) + if (upper > 1) int(f, 1, upper) else 0
  }
  over_s <- function(mean_of) function(r) {
    gamma(1 - alpha) / alpha * mean_of(function(s) (s + r)^alpha - s^alpha)
  }
  beta_prime <- function(beta, rho, scale) over_s(function(h) {
    # S = scale * t / (1 - t) with t ~ Beta(rho, beta), through its quantiles
    int(function(v) {
      t <- qbeta(v, rho, beta)
      h(scale * t / qbeta(v, beta, rho, lower.tail = FALSE))
    }, 0, 1)
  })
  A <- switch(tf,
    "discrete-stable" = function(r) gamma(1 - alpha) / alpha * r^alpha,
    "discrete-truncated-stable" = over_x(function(x) 1, tp[1]),
    "discrete-pRDTS" = over_x(function(x) exp(-tp[2] * x^tp[1])),
    "poisson-tweedie" = over_s(function(h) h(tp[1])),
    "exp-tempering" = over_s(function(h) {
      int(function(v) h(qexp(v, tp[1])), 0, 1)
    }),
    "beta-prime-tempering" =
      beta_prime(tp[1], tp[2], if (length(tp) > 2) tp[3] else 1),
    "Pareto-tempering" = beta_prime(tp[1], 1, 1))
  rate <- eta * A(1)
  function(s) {
    g <- exp(-eta * A(1 - s))
    if (zt) (g - exp(-rate)) / -expm1(-rate) else g
  }
}

ztp_pgf <- function(lambda) function(s) expm1(lambda * s) / expm1(lambda)

# Observed frequencies (bars) against exact probabilities (points).
plot_pmf <- function(x, p, main = "", upto = 12) {
  k <- 0:min(upto, length(p) - 1)
  observed <- tabulate(x + 1, length(k)) / length(x)
  at <- barplot(observed, names.arg = k, col = "grey80", border = NA,
                ylim = c(0, 1.1 * max(observed, p[k + 1])), main = main)
  points(at, p[k + 1], pch = 19, cex = 0.7, col = "steelblue")
}

# Sample quantiles against exact quantiles, on a log scale for 1 + count. The
# grey segments are pointwise 99% limits for an order statistic of the sample.
plot_qq <- function(x, p, main = "") {
  cdf <- cumsum(p)
  n <- length(x)
  prob <- unique(c(seq(0.005, 0.995, by = 0.005), 1 - 10^-seq(2, log10(n / 5), 0.1)))
  i <- pmin(n, ceiling(n * prob))
  quantile_of <- function(u) findInterval(u, cdf, left.open = TRUE)
  low <- quantile_of(qbeta(0.005, i, n + 1 - i))
  high <- quantile_of(qbeta(0.995, i, n + 1 - i))
  exact <- quantile_of(prob)
  keep <- high < length(p)
  limits <- 1 + c(0, max(high[keep], sort(x)[i][keep]))
  plot(limits, limits, type = "n", log = "xy", main = main,
       xlab = "1 + exact quantile", ylab = "1 + sample quantile")
  segments(1 + exact[keep], 1 + low[keep], y1 = 1 + high[keep],
           col = "grey80", lwd = 4)
  abline(0, 1, col = "grey50")
  points(1 + exact[keep], 1 + sort(x)[i][keep], pch = 19, cex = 0.5,
         col = "steelblue")
}

# Normal QQ plot of the randomized quantile residuals (Dunn and Smyth, 1996),
# which are exactly N(0, 1) when the sample follows p. The band is the pointwise
# 99% limits.
plot_residual_qq <- function(x, p, main = "") {
  n <- length(x)
  i <- seq_len(n)
  z <- qnorm(ppoints(n))
  residual <- sort(qnorm(gof_uniform(x, p)))
  plot(z, residual, type = "n", main = main,
       xlab = "Normal quantile", ylab = "Residual")
  polygon(c(z, rev(z)), border = NA, col = "grey85",
          qnorm(c(qbeta(0.005, i, n + 1 - i), rev(qbeta(0.995, i, n + 1 - i)))))
  abline(0, 1, col = "grey50")
  points(z, residual, pch = 19, cex = 0.3,
         col = "steelblue")
}
