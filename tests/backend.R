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
    pmf = c(0.23423406, 0.27391589, 0.20407135, 0.12725142, 0.07316449, 0.04044253),
    cdf = c(0.23423406, 0.50814990, 0.71222130, 0.83947270, 0.91263720, 0.95307970),
    nll = 7.692179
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

stopifnot(
  edts(c(0.05, 0.8), c(0, 1), "discrete-stable") == 10000000,
  edts(c(0.05, 0.8), c(1, 2), "discrete-stable", zt = TRUE) == 1e11,
  edts(c(0.05, 0.8, 1.2, 0.5), c(0, 1), "discrete-pRDTS") == 1e9,
  edts(c(0.05, 0.8, 1.2, 0.5), c(1, 2), "discrete-pRDTS", zt = TRUE) == 1e11,
  edts(c(0.05, 0.8, 0.04, 1), c(1, 2), "beta-prime-tempering") == 1e11,
  edts(c(0.05, 0.8, 0.04), c(1, 2), "Pareto-tempering") == 1e11
)
