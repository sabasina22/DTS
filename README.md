# DTS: Discrete Tempered Stable Distributions

An R package for working with discrete tempered stable (DTS) distributions, a
flexible family of models for overdispersed and heavy-tailed count data. It
computes probabilities, simulates samples, and evaluates the likelihood for
parameter estimation.

This work is based on:

> M. Grabchak (2021). Discrete Tempered Stable Distributions. *Methodology and
> Computing in Applied Probability*, 24(3), 1877–1890.
> [doi:10.1007/s11009-021-09904-3](https://link.springer.com/article/10.1007/s11009-021-09904-3)

## Installation

Install the development version from GitHub. The package contains C++ code, so
this needs a compiler (Rtools on Windows, Xcode Command Line Tools on macOS).

```r
# install.packages("remotes")
remotes::install_github("sabasina22/DTS")
```

An earlier release is on [CRAN](https://CRAN.R-project.org/package=DTS):

```r
install.packages("DTS")
```

## Functions

| Function | Purpose |
|---|---|
| `ddts()` | Probability mass function |
| `pdts()` | Cumulative distribution function |
| `rdts()` | Random samples |
| `edts()` | Negative log-likelihood, for use with an optimizer such as `optim()` |

All four take `zt = TRUE` for the zero-truncated distribution, that is, the
distribution conditional on a positive count.

The zero-truncated Poisson distribution, which `rdts()` uses for its jumps, has
functions of its own:

| Function | Purpose |
|---|---|
| `dztp()` | Probability mass function |
| `pztp()` | Cumulative distribution function |
| `qztp()` | Quantile function |
| `rztp()` | Random samples |
| `eztp()` | Negative log-likelihood |
| `fit_ztp()` | Maximum likelihood estimate of `lambda`, with its standard error |

`rpts()` draws approximate samples from positive tempered stable distributions,
the continuous distributions of *T* below. It uses the method of
[Grabchak and Saba (2025)](https://doi.org/10.1007/s11222-025-10586-x).

## The distribution

A DTS random variable is a Poisson process with rate 1 evaluated at an
independent random time *T*, where *T* has a positive tempered stable
distribution with Lévy density

```
eta * q(x) * x^(-1 - alpha),   x > 0
```

- `alpha`, in (0, 1), is the index of stability.
- `eta`, greater than 0, is the scale of the Lévy density.
- `q` is the tempering function, which controls how fast the tail decays. Choose
  it with `tf`, and give its parameters in `tp`.

| `tf` | `tp` | `q(x)` |
|---|---|---|
| `"discrete-stable"` | none, use `numeric()` | `1` (no tempering) |
| `"discrete-truncated-stable"` | `a` | `1` if `x < a`, otherwise `0` |
| `"discrete-pRDTS"` | `c(p, a)` | `exp(-a * x^p)` |
| `"poisson-tweedie"` (default) | `a` | `exp(-a * x)` |
| `"exp-tempering"` | `lambda` | `lambda / (lambda + x)` |
| `"beta-prime-tempering"` | `c(beta, rho)` or `c(beta, rho, scale)` | `E[exp(-scale * x * S)]`, where `S` is beta prime with density proportional to `s^(rho - 1) * (1 + s)^(-beta - rho)` |
| `"Pareto-tempering"` | `beta` | `E[exp(-x * V)]`, where `V` has density `beta * (1 + v)^(-beta - 1)` |

All tempering parameters must be positive. Pareto tempering is beta prime
tempering with `rho = 1` and `scale = 1`.

For the theory, with a detailed account of the zero-truncated Poisson
distribution used in simulation, see the
[theory vignette](vignettes/dts-theory.Rmd). To read it in R, install with
`build_vignettes = TRUE` and run `vignette("dts-theory", package = "DTS")`.

A second vignette, [Checking the random samples](vignettes/simulation-checks.Rmd),
compares samples with the exact distributions, using QQ plots and statistical
tests.

### Use `beta > alpha`

For `"beta-prime-tempering"` and `"Pareto-tempering"`, choose `beta` greater than
`alpha`. The closed-form expressions in the package contain the beta function
`B(rho, beta - alpha)`, which needs a positive second argument. When
`beta <= alpha`, `ddts()`, `pdts()` and `rdts()` stop with an error, and `edts()`
returns a very large value, which keeps an optimizer away from that region. The
other tempering functions have no such condition.

## Examples

Probabilities of 0 to 5 under a Poisson-Tweedie distribution:

```r
library(DTS)

round(ddts(0:5, alpha = 0.5, eta = 1, tp = 1, tf = "poisson-tweedie"), 4)
#> [1] 0.2303 0.2886 0.2170 0.1298 0.0690 0.0343

round(pdts(0:5, alpha = 0.5, eta = 1, tp = 1, tf = "poisson-tweedie"), 4)
#> [1] 0.2303 0.5190 0.7359 0.8657 0.9347 0.9690
```

A sample with beta prime tempering, where `beta = 2` and `rho = 1`:

```r
set.seed(1)
rdts(10, alpha = 0.5, eta = 1, tp = c(2, 1), tf = "beta-prime-tempering")
#>  [1]  1  1  2  5  1 10  9  2  2  0
```

Maximum likelihood estimation. The first argument of `edts()` is
`c(alpha, eta, tp)`:

```r
set.seed(1)
x <- rdts(5000, alpha = 0.5, eta = 1, tp = 1, tf = "poisson-tweedie")

fit <- optim(c(0.3, 0.5, 0.5), edts, smpl = x, tf = "poisson-tweedie",
             method = "L-BFGS-B",
             lower = c(0.01, 0.01, 0.01), upper = c(0.98, 10, 10))
round(fit$par, 2)
#> [1] 0.48 0.97 0.86
```

## License

GPL (version 3 or later).
