# Probabilities and estimation for the zero-truncated Poisson distribution.
# The sampler is tested in zt_poisson.R.

library(DTS)

k <- 1:400
for (lambda in c(1e-10, 0.01, 0.5, 0.999, 1, 1.5, 5, 50)) {
  p <- exp(k * log(lambda) - lgamma(k + 1) - lambda - log(-expm1(-lambda)))
  mu <- lambda / -expm1(-lambda)
  stopifnot(
    all.equal(dztp(k, lambda), p, tolerance = 1e-12),
    all.equal(exp(dztp(k, lambda, log = TRUE)), p, tolerance = 1e-12),
    all.equal(sum(k * dztp(k, lambda)), mu, tolerance = 1e-12),
    all.equal(pztp(k, lambda), cumsum(p), tolerance = 1e-12),
    # Small values keep their relative accuracy in both tails.
    abs(pztp(1, lambda) / p[1] - 1) < 1e-10,
    abs(pztp(1:5, lambda, lower.tail = FALSE) /
          vapply(1:5, function(i) sum(rev(p[k > i])), 0) - 1) < 1e-10
  )
}

# Outside the support, missing values, and recycling of lambda
stopifnot(
  identical(dztp(c(-1, 0), 2), c(0, 0)),
  identical(pztp(c(-1, 0, 0.5, Inf), 2), c(0, 0, 0, 1)),
  identical(pztp(c(-1, 0, 0.5, Inf), 2, lower.tail = FALSE), c(1, 1, 1, 0)),
  identical(pztp(2.7, 2), pztp(2, 2)),
  identical(is.na(c(dztp(NA_real_, 2), pztp(NA_real_, 2))), c(TRUE, TRUE)),
  identical(dztp(c(0, 1), c(1, 1, 2, 2)), c(0, dztp(1, 1), 0, dztp(1, 2))),
  identical(pztp(c(0, 1), c(1, 1, 2, 2)), c(0, pztp(1, 1), 0, pztp(1, 2))),
  identical(pztp(1, c(0.5, 2)), c(pztp(1, 0.5), pztp(1, 2)))
)

# Quantiles, by the definition: the smallest k with P(K <= k) >= p
probs <- c(0, 1e-12, 0.001, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999999)
for (lambda in c(1e-300, 1e-17, 1e-5, 0.3, 0.999, 1, 1.5, 7, 60)) {
  cdf <- pztp(k, lambda)
  tail <- pztp(k, lambda, lower.tail = FALSE)
  stopifnot(
    identical(qztp(probs, lambda), vapply(probs, function(p) k[cdf >= p][1] + 0, 0)),
    identical(qztp(probs[-1], lambda, lower.tail = FALSE),
              vapply(probs[-1], function(p) k[tail <= p][1] + 0, 0))
  )
  # Inverse of pztp() wherever neighbouring values can be told apart. Where the
  # probability rounds to 1, the quantile is Inf.
  distinct <- which(diff(c(0, cdf)) > 1e-13 & cdf < 1)
  distinct_tail <- which(tail > 1e-290 & tail < 1 - 1e-13)
  stopifnot(
    qztp(cdf[distinct], lambda) == distinct,
    qztp(tail[distinct_tail], lambda, lower.tail = FALSE) == distinct_tail
  )
}
stopifnot(
  identical(qztp(c(0, 1, NA), 2), c(1, Inf, NA)),
  identical(qztp(c(0, 1), 2, lower.tail = FALSE), c(Inf, 1)),
  identical(qztp(0.9, c(0.5, 20)), c(qztp(0.9, 0.5), qztp(0.9, 20))),
  length(qztp(numeric(), 1)) == 0,
  is.nan(suppressWarnings(qztp(c(-0.1, 1.1), 0.1)))
)

# The likelihood, and the direct estimate against an optimizer
set.seed(1)
for (lambda in c(0.05, 1.5, 30)) {
  x <- rztp(5000, lambda)
  fit <- fit_ztp(x)
  optimum <- optimize(eztp, c(1e-6, 100), smpl = x, tol = 1e-8)
  step <- 1e-3 * lambda
  information <- (eztp(fit[["lambda"]] + step, x) - 2 * fit[["nll"]] +
                    eztp(fit[["lambda"]] - step, x)) / step^2
  stopifnot(
    all.equal(eztp(lambda, x), -sum(log(dztp(x, lambda)))),
    all.equal(fit[["lambda"]], optimum$minimum, tolerance = 1e-4),
    all.equal(fit[["nll"]], optimum$objective),
    all.equal(fit[["se"]], 1 / sqrt(information), tolerance = 1e-3),
    abs(fit[["lambda"]] - lambda) < 4 * fit[["se"]]
  )
}

# Means near 1 and large means
nearly_one <- fit_ztp(c(rep(1, 99999), 2))
stopifnot(
  all.equal(nearly_one[["lambda"]], 2e-5, tolerance = 1e-4),
  all.equal(fit_ztp(c(900, 1100))[["lambda"]], 1000)
)
all_ones <- suppressWarnings(fit_ztp(c(1, 1, 1)))
stopifnot(all_ones[["lambda"]] == 0, is.na(all_ones[["se"]]))

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(dztp(1, 0)), fails(pztp(1, -1)), fails(qztp(0.5, 0)), fails(rztp(5, NA)), fails(rztp(-1, 1)),
  fails(eztp(1, c(0, 1, 2))), fails(fit_ztp(c(1, 1.5))), fails(fit_ztp(numeric())),
  fails(fit_ztp(c(1, NA))),
  length(rztp(0, 1)) == 0,
  eztp(0, 1:3) == 1e11, eztp(-1, 1:3) == 1e11
)
