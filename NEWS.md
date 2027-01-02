# DTS 0.2.0

## Changes that may affect existing code

* `rdts()` returns different draws for a given `set.seed()` than version 0.1.1.
  The distributions are the same, apart from the Pareto tempering fix below.
* `ddts()`, `pdts()` and `rdts()` now stop with a clear message when `beta` is not
  greater than `alpha` for `"beta-prime-tempering"` and `"Pareto-tempering"`.
  Before, `ddts()` returned `NaN`.
* `ddts()`, `pdts()` and `rdts()` also stop when a tempering parameter is missing or
  not positive. `edts()` returns a very large value when `eta` or a tempering
  parameter is not positive, which keeps an optimizer away.
* `edts()` now warns when it ignores values in the sample: missing, infinite,
  negative or non-whole values, and zeros when `zt = TRUE`. Before, it ignored
  some of these silently and stopped with an error for others.

## New features

* New functions for the zero-truncated Poisson distribution: `dztp()`, `pztp()`,
  `qztp()`, `rztp()` and `eztp()` give probabilities, cumulative probabilities,
  quantiles, random samples and the negative log-likelihood. `fit_ztp()` returns the maximum
  likelihood estimate with its standard error.
* `"beta-prime-tempering"` takes an optional third parameter, `scale`, as in
  `tp = c(beta, rho, scale)`. The default is 1, which gives the same distribution
  as before.
* Two vignettes: `vignette("dts-theory")` explains the theory, mainly of the
  zero-truncated Poisson distribution, and `vignette("simulation-checks")`
  compares random samples with the exact distributions.

## Bug fixes

* `"discrete-truncated-stable"`: probabilities of values from 173 on are no longer
  `NaN`, and very small probabilities are no longer slightly negative.
* `"discrete-pRDTS"`: probabilities of large values (from about 70) no longer
  stop with an error, and strong tempering no longer gives wrong probabilities.
  Other values change slightly, because the integrals are more accurate.
* `"exp-tempering"`: probabilities are more accurate, and very large values of
  `lambda` no longer give `NaN`.
* `rdts()` with `"Pareto-tempering"` no longer makes very large values too rare.
* `ddts()` with `zt = TRUE` no longer returns `Inf` when `eta` is extremely small.
* `ddts()` and `pdts()` accept infinite and missing values instead of stopping with
  an error. Missing values give `NA`, and `pdts(Inf, ...)` is 1.
* `edts()` with `zt = TRUE` no longer counts ignored values in the zero-truncation
  term, which made the result too small.

## Other improvements

* The calculations are now in C++, through Rcpp, and run faster. The largest gain
  is in `rdts()` with `"beta-prime-tempering"` and `"Pareto-tempering"`, which was
  more than 50 times faster in our timings. Installing from source now needs a
  compiler.
* The `actuar` package is no longer required.
* The package now has tests, including comparisons of `rdts()` with `ddts()` over
  many parameter values.
