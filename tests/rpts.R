# Approximate samples from positive tempered stable distributions.

library(DTS)
source(system.file("gof", "gof.R", package = "DTS"))

# For alpha = 0.5 two cases have a known distribution function.
# Tweedie: inverse Gaussian with mean eta sqrt(pi / theta), shape 2 pi eta^2
p_tweedie <- function(y, eta, theta) {
  mu <- eta * sqrt(pi / theta)
  shape <- 2 * pi * eta^2
  pnorm(sqrt(shape / y) * (y / mu - 1)) +
    exp(2 * shape / mu + pnorm(-sqrt(shape / y) * (y / mu + 1), log.p = TRUE))
}
# Positive stable: Levy distribution with scale 2 pi eta^2
p_stable <- function(y, eta) 2 * pnorm(-sqrt(2 * pi * eta^2 / y))

set.seed(1)
ks <- function(y, cdf) suppressWarnings(ks.test(y, cdf)$p.value)
stopifnot(
  ks(rpts(5000, 0.5, 1, 2, step = 1e-4), function(y) p_tweedie(y, 1, 2)) > 1e-3,
  ks(rpts(5000, 0.5, 0.3, 5, step = 1e-4), function(y) p_tweedie(y, 0.3, 5)) > 1e-3,
  ks(rpts(5000, 0.5, 1, numeric(), "discrete-stable"), function(y) p_stable(y, 1)) > 1e-3,
  # The test notices a wrong parameter.
  ks(rpts(5000, 0.5, 1, 2, step = 1e-4), function(y) p_tweedie(y, 1, 2.5)) < 1e-5
)

# Every tempering function, through the Laplace transform. Given Y, a DTS variable
# is Poisson with mean Y, so E[e^{-u Y}] = E[s^X] with s = 1 - u.
tempering <- list(
  "discrete-stable" = list(numeric()),
  "discrete-truncated-stable" = list(0.5, 5),
  "discrete-pRDTS" = list(c(0.5, 1), c(2, 0.5)),
  "poisson-tweedie" = list(0.5, 5),
  "exp-tempering" = list(0.5, 5),
  "beta-prime-tempering" = list(c(2, 1), c(1.5, 3, 5)),
  "Pareto-tempering" = list(1.5)
)
z <- c()
for (tf in names(tempering)) for (tp in tempering[[tf]]) for (alpha in c(0.3, 0.7)) {
  laplace <- function(u) dts_pgf(alpha, 1, tp, tf)(1 - u)
  y <- rpts(5000, alpha, 1, tp, tf)
  for (u in c(0.2, 1, 3)) {
    z[sprintf("%s, tp = %s, alpha = %g, u = %g", tf,
              paste(deparse(tp), collapse = ""), alpha, u)] <-
      (mean(exp(-u * y)) - laplace(u)) /
      sqrt((laplace(2 * u) - laplace(u)^2) / length(y))
  }
}
cat("Largest of", length(z), "Laplace transform z-scores:", max(abs(z)), "\n")
if (any(abs(z) > qnorm(1 - 1e-3 / (2 * length(z))))) {
  print(z[abs(z) > 3])
  stop("rpts() disagrees with the Laplace transform")
}

# Blocks do not change the number of draws, and all draws lie on the grid.
y <- rpts(3000, 0.9, 1, 1, step = 1e-3)
stopifnot(length(y) == 3000, abs(y / 1e-3 - round(y / 1e-3)) < 1e-6)
stopifnot(length(rpts(0, 0.5, 1)) == 0)

# A step that is too large gives zeros, with a warning.
message_of <- function(expr) tryCatch({ expr; "" }, warning = conditionMessage)
stopifnot(
  grepl("step = 1 is too large", message_of(rpts(1000, 0.5, 0.5, 1, step = 1))),
  message_of(rpts(1000, 0.5, 1, 2)) == ""
)

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(rpts(5, 0, 1)), fails(rpts(5, 1, 1)), fails(rpts(5, 0.5, 0)),
  fails(rpts(5, 0.5, 1, step = 0)), fails(rpts(-1, 0.5, 1)),
  fails(rpts(5, 0.5, 1, -1)), fails(rpts(5, 0.5, 1, 1, "no such function")),
  fails(rpts(5, 0.5, 1, 2, "beta-prime-tempering")),
  fails(rpts(5, 0.5, 1, 0.4, "Pareto-tempering")),
  fails(rpts(5, 0.9, 1, 1, step = 1e-12))
)
