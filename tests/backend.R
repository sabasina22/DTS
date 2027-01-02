library(DTS)

families <- list(
  "discrete-stable" = list(
    tp = numeric(),
    pmf = c(0.05866417, 0.08318362, 0.07977156, 0.06776088, 0.05571640, 0.04581355),
    cdf = c(0.05866417, 0.14184779, 0.22161935, 0.28938023, 0.34509664, 0.39091019),
    nll = 13.02969
  ),
  "discrete-truncated-stable" = list(
    tp = 0.8,
    pmf = c(0.28169522, 0.31718880, 0.21259006, 0.11025492, 0.04870141, 0.01920553),
    cdf = c(0.28169522, 0.59888400, 0.81147410, 0.92172900, 0.97043040, 0.98963590),
    nll = 7.316795
  ),
  "discrete-pRDTS" = list(
    tp = c(1.2, 0.5),
    # Computed independently with 30-digit arithmetic.
    pmf = c(0.23423401, 0.27391583, 0.20407131, 0.12725140, 0.07316448, 0.04044252),
    cdf = c(0.23423401, 0.50814984, 0.71222115, 0.83947255, 0.91263703, 0.95307955),
    nll = 7.692180
  ),
  "poisson-tweedie" = list(
    tp = 1,
    pmf = c(0.30891810, 0.30973714, 0.19399632, 0.10039604, 0.04762596, 0.02171554),
    cdf = c(0.30891810, 0.61865520, 0.81265160, 0.91304760, 0.96067360, 0.98238910),
    nll = 7.457290
  ),
  "exp-tempering" = list(
    tp = 1,
    pmf = c(0.24726695, 0.26572165, 0.18522373, 0.11182820, 0.06527649, 0.03870252),
    cdf = c(0.24726695, 0.51298860, 0.69821230, 0.81004050, 0.87531700, 0.91401950),
    nll = 7.924881
  ),
  "beta-prime-tempering" = list(
    tp = c(2, 1),
    pmf = c(0.21142104, 0.23982978, 0.17885466, 0.11667159, 0.07388841, 0.04744385),
    cdf = c(0.21142104, 0.45125080, 0.63010550, 0.74677710, 0.82066550, 0.86810930),
    nll = 8.279129
  ),
  "Pareto-tempering" = list(
    tp = 2,
    pmf = c(0.21142104, 0.23982978, 0.17885466, 0.11667159, 0.07388841, 0.04744385),
    cdf = c(0.21142104, 0.45125080, 0.63010550, 0.74677710, 0.82066550, 0.86810930),
    nll = 8.279129
  )
)

for (tf in names(families)) {
  expected <- families[[tf]]
  actual_pmf <- ddts(0:5, 0.5, 0.8, expected$tp, tf)
  actual_cdf <- pdts(0:5, 0.5, 0.8, expected$tp, tf)
  actual_zt_pmf <- ddts(0:5, 0.5, 0.8, expected$tp, tf, zt = TRUE)
  actual_zt_cdf <- pdts(0:5, 0.5, 0.8, expected$tp, tf, zt = TRUE)
  actual_nll <- edts(c(0.5, 0.8, expected$tp), c(0, 1, 1, 2, 3), tf)

  stopifnot(
    isTRUE(all.equal(actual_pmf, expected$pmf, tolerance = 1e-7)),
    isTRUE(all.equal(actual_cdf, expected$cdf, tolerance = 1e-7)),
    isTRUE(all.equal(actual_zt_pmf, c(0, expected$pmf[-1] / (1 - expected$pmf[1])),
                     tolerance = 1e-7)),
    isTRUE(all.equal(actual_zt_cdf, cumsum(actual_zt_pmf), tolerance = 1e-7)),
    isTRUE(all.equal(actual_nll, expected$nll, tolerance = 1e-6))
  )

  set.seed(123)
  draws <- rdts(8, 0.5, 0.8, expected$tp, tf)
  set.seed(123)
  truncated_draws <- rdts(8, 0.5, 0.8, expected$tp, tf, zt = TRUE)
  stopifnot(
    length(draws) == 8,
    all(draws >= 0),
    all(draws == as.integer(draws)),
    length(truncated_draws) == 8,
    all(truncated_draws > 0),
    all(truncated_draws == as.integer(truncated_draws))
  )
}

set.seed(42)
n <- 20000L
for (a in c(0.5, 2, 5)) {
  draws <- rdts(n, 0.5, 0.8, tp = a, tf = "poisson-tweedie", zt = TRUE)
  probabilities <- ddts(1:4, 0.5, 0.8, tp = a, tf = "poisson-tweedie", zt = TRUE)
  frequencies <- tabulate(draws, nbins = length(probabilities)) / n
  stopifnot(all(abs(frequencies - probabilities) < 0.015))
}

# Beta-prime tempering with a scale: tp = c(beta, rho, scale), q(x) = q_1(scale x).
bp <- "beta-prime-tempering"
stopifnot(
  identical(ddts(0:20, 0.5, 0.8, c(2, 1), bp), ddts(0:20, 0.5, 0.8, c(2, 1, 1), bp)),
  identical(pdts(0:20, 0.5, 0.8, c(2, 1), bp), pdts(0:20, 0.5, 0.8, c(2, 1, 1), bp)),
  identical(edts(c(0.5, 0.8, 2, 1), c(0, 1, 1, 2, 3), bp),
            edts(c(0.5, 0.8, 2, 1, 1), c(0, 1, 1, 2, 3), bp)),
  # scale 0.5, checked against an independent implementation of the recursion
  isTRUE(all.equal(ddts(0:5, 0.5, 0.8, c(2, 1, 0.5), bp),
                   c(0.16609126, 0.20481844, 0.16731133, 0.11971812, 0.08279620, 0.05757406),
                   tolerance = 1e-7)),
  isTRUE(all.equal(pdts(0:5, 0.5, 0.8, c(2, 1, 0.5), bp),
                   c(0.16609126, 0.37090970, 0.53822103, 0.65793915, 0.74073536, 0.79830941),
                   tolerance = 1e-7)),
  isTRUE(all.equal(edts(c(0.5, 0.8, 2, 1, 0.5), c(0, 1, 1, 2, 3), bp), 8.876995,
                   tolerance = 1e-6)),
  inherits(try(ddts(0:3, 0.5, 0.8, c(2, 1, 0), bp), silent = TRUE), "try-error"),
  inherits(try(rdts(3, 0.5, 0.8, c(2, 1, -1), bp), silent = TRUE), "try-error")
)

set.seed(42)
for (scale in c(1, 0.5, 0.05)) {
  draws <- rdts(n, 0.5, 0.8, tp = c(2, 1, scale), tf = bp)
  probabilities <- ddts(0:4, 0.5, 0.8, tp = c(2, 1, scale), tf = bp)
  frequencies <- tabulate(draws + 1, nbins = length(probabilities)) / n
  stopifnot(all(abs(frequencies - probabilities) < 0.015))
}

# beta > alpha is required for beta-prime and Pareto tempering.
for (f in list(ddts, pdts, rdts)) {
  for (case in list(
    list(tp = 0.3, tf = "Pareto-tempering"),
    list(tp = 0.5, tf = "Pareto-tempering"),
    list(tp = c(0.3, 1), tf = bp),
    list(tp = c(0.5, 1), tf = bp),
    list(tp = c(0.3, 1, 0.5), tf = bp)
  )) {
    message <- tryCatch(f(3, 0.5, 0.8, case$tp, case$tf),
                        error = function(e) conditionMessage(e))
    stopifnot(is.character(message), grepl("greater than alpha", message))
  }
  stopifnot(
    all(is.finite(f(3, 0.5, 0.8, 0.51, "Pareto-tempering"))),
    all(is.finite(f(3, 0.5, 0.8, c(0.51, 1), bp))),
    # tp[1] is not beta for the other tempering functions.
    all(is.finite(f(3, 0.5, 0.8, 0.3, "poisson-tweedie")))
  )
}

# "discrete-pRDTS" far into the tail. The pmf must sum to 1 and have the exact
# mean and variance of the distribution, which weight the tail heavily:
#   mean = eta m(1) and variance = eta (m(1) + m(2)), where
#   m(k) = int x^(k - 1 - alpha) exp(-a x^p) dx.
prdts <- "discrete-pRDTS"
for (case in list(
  list(alpha = 0.5, tp = c(0.5, 1), k = 3000),
  list(alpha = 0.1, tp = c(1.2, 0.5), k = 400),
  list(alpha = 0.9, tp = c(1.2, 0.5), k = 400),
  list(alpha = 0.5, tp = c(2, 0.001), k = 600),
  list(alpha = 0.5, tp = c(2, 3), k = 400)
)) {
  p <- case$tp[1]
  a <- case$tp[2]
  m <- function(k) gamma((k - case$alpha) / p) / (p * a^((k - case$alpha) / p))
  x <- 0:case$k
  pmf <- ddts(x, case$alpha, 0.8, case$tp, prdts)
  mean <- sum(x * pmf)
  stopifnot(
    all(is.finite(pmf)), all(pmf >= 0),
    isTRUE(all.equal(sum(pmf), 1, tolerance = 1e-8)),
    isTRUE(all.equal(mean, 0.8 * m(1), tolerance = 1e-8)),
    isTRUE(all.equal(sum((x - mean)^2 * pmf), 0.8 * (m(1) + m(2)),
                     tolerance = 1e-8))
  )
}

# With p = 1 it is the Poisson-Tweedie distribution, which has a closed form.
for (a in c(0.01, 1, 1000)) for (zt in c(FALSE, TRUE)) {
  stopifnot(isTRUE(all.equal(
    ddts(1:500, 0.5, 0.8, c(1, a), prdts, zt = zt),
    ddts(1:500, 0.5, 0.8, a, "poisson-tweedie", zt = zt), tolerance = 1e-9
  )))
}

# The likelihood is finite for large counts, and for tempering so strong that the
# Levy mass is tiny. It was -Inf there, which an optimizer takes for a perfect fit.
stopifnot(
  is.finite(edts(c(0.5, 1, 1.2, 0.5), c(1, 90, 400), prdts)),
  is.finite(edts(c(0.5, 1, 0.5, 1000), c(1, 1, 2, 3), prdts, zt = TRUE)),
  is.finite(edts(c(0.5, 1, 0.01, 1000), c(1, 1, 2, 3), prdts, zt = TRUE)),
  isTRUE(all.equal(sum(ddts(1:200, 0.5, 1, c(0.01, 1000), prdts, zt = TRUE)), 1,
                   tolerance = 1e-8)),
  inherits(try(ddts(0:3, 0.5, 0.8, c(1, -1), prdts), silent = TRUE), "try-error")
)

stopifnot(
  edts(c(0.05, 0.8), c(0, 1), "discrete-stable") == 10000000,
  edts(c(0.05, 0.8), c(1, 2), "discrete-stable", zt = TRUE) == 1e11,
  edts(c(0.05, 0.8, 1.2, 0.5), c(0, 1), "discrete-pRDTS") == 1e9,
  edts(c(0.05, 0.8, 1.2, 0.5), c(1, 2), "discrete-pRDTS", zt = TRUE) == 1e11,
  edts(c(0.05, 0.8, 0.04, 1), c(1, 2), "beta-prime-tempering") == 1e11,
  edts(c(0.05, 0.8, 0.04), c(1, 2), "Pareto-tempering") == 1e11
)

# Infinite and missing values, alone and next to ordinary ones
x <- c(2, Inf, -Inf, NA, NaN)
for (zt in c(FALSE, TRUE)) {
  stopifnot(
    identical(pdts(x, 0.5, 1, 1, zt = zt), c(pdts(2, 0.5, 1, 1, zt = zt), 1, 0, NA, NaN)),
    identical(ddts(x, 0.5, 1, 1, zt = zt), c(ddts(2, 0.5, 1, 1, zt = zt), 0, 0, NA, NaN)),
    identical(pdts(Inf, 0.5, 1, 1, zt = zt), 1),
    identical(ddts(NA_real_, 0.5, 1, 1, zt = zt), NA_real_)
  )
}

# edts() ignores values outside the support, with a warning that counts them.
message_of <- function(expr) tryCatch({ expr; "" }, warning = conditionMessage)
bad <- c(0, 1, 2, 3, -1, 1.5, NA, NaN, Inf, -Inf)
stopifnot(
  message_of(edts(c(0.5, 1, 1), c(0, 1, 2, 3))) == "",
  message_of(edts(c(0.5, 1, 1), c(1, 2, 3), zt = TRUE)) == "",
  message_of(edts(c(0.5, 1, 1), bad)) ==
    "ignored 6 of 10 values in smpl that are not non-negative whole numbers",
  message_of(edts(c(0.5, 1, 1), bad, zt = TRUE)) ==
    "ignored 7 of 10 values in smpl that are not positive whole numbers",
  identical(suppressWarnings(edts(c(0.5, 1, 1), bad)), edts(c(0.5, 1, 1), 0:3)),
  identical(suppressWarnings(edts(c(0.5, 1, 1), bad, zt = TRUE)),
            edts(c(0.5, 1, 1), 1:3, zt = TRUE))
)

# "discrete-truncated-stable" for large counts. The probabilities were NaN from 173
# on. The mean is eta a^(1 - alpha) / (1 - alpha), and the variance adds
# eta a^(2 - alpha) / (2 - alpha).
dtrunc <- "discrete-truncated-stable"
for (alpha in c(0.3, 0.5)) {
  x <- 0:2000
  p <- ddts(x, alpha, 20, 20, dtrunc)
  mean_x <- 20 * 20^(1 - alpha) / (1 - alpha)
  stopifnot(
    all(is.finite(p)), all(p >= 0),
    all.equal(sum(p), 1, tolerance = 1e-10),
    all.equal(sum(x * p), mean_x, tolerance = 1e-10),
    all.equal(sum((x - mean_x)^2 * p), mean_x + 20 * 20^(2 - alpha) / (2 - alpha),
              tolerance = 1e-10)
  )
}
stopifnot(ddts(0:400, 0.5, 1, 0.3, dtrunc) >= 0,
          is.finite(edts(c(0.5, 20, 20), c(100, 200, 300), dtrunc)))

# Tempering parameters must be present and positive.
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(ddts(0:1, 0.5, 1, -0.5)), fails(pdts(0:1, 0.5, 1, 0)),
  fails(rdts(5, 0.5, 1, NA_real_)), fails(ddts(0:1, 0.5, 1, numeric())),
  fails(ddts(0:1, 0.5, 1, 2, "beta-prime-tempering")),
  fails(ddts(0:1, 0.5, 1, c(2, 1, -1), "beta-prime-tempering")),
  is.numeric(ddts(0:1, 0.5, 1, numeric(), "discrete-stable")),
  edts(c(0.5, -1, 1), 1:3) == 1e11, edts(c(0.5, 1, -1), 1:3) == 1e11
)
