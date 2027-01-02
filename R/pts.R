#' Approximate simulation from a positive tempered stable distribution.
#'
#' A positive tempered stable (PTS) variable is continuous, and for most
#' tempering functions no exact sampling method is known. \code{rpts} draws from
#' a discrete tempered stable distribution on a fine grid, which approximates it.
#'
#' @param n Number of observations.
#' @param alpha Index of stability; a number in (0, 1).
#' @param eta A positive parameter, the scale of the Levy density.
#' @param tp Vector of tempering parameters, as in \code{\link{rdts}}. They are
#'   those of the PTS distribution: \code{rpts} does the rescaling.
#' @param tf Tempering function, as in \code{\link{rdts}}. For example,
#'   "poisson-tweedie", with \eqn{q(x) = e^{-tp\, x}}{q(x) = exp(-tp x)}, gives the
#'   Tweedie distribution, and "discrete-stable" gives the positive stable one.
#' @param step Grid step; a small positive number. All draws are multiples of it.
#'
#' @return A vector of \code{n} observations. There is a warning if any of them is
#'   0, which a PTS variable never is: \code{step} is then too large.
#' @details
#' The target Y has Levy density \eqn{\eta q(x) x^{-1-\alpha}}{eta q(x) x^(-1-alpha)},
#'   x > 0. Given Y, each draw is \code{step} times a Poisson variable with mean
#'   \code{Y / step}. Its mean is E(Y), and its variance is
#'   Var(Y) + \code{step} E(Y), when these are finite.
#'
#'   Choose \code{step} much smaller than typical values of Y. The time taken
#'   grows like \code{step^(-alpha)}, so a small step is costly when alpha is near 1.
#'   See \code{vignette("dts-theory", package = "DTS")}.
#' @export
#'
#' @references M. Grabchak and S. Saba. On approximations of subordinators in
#'   \eqn{L^p} and the simulation of tempered stable distributions. Statistics and
#'   Computing, 35(3):54, 2025. \doi{10.1007/s11222-025-10586-x}
#' @examples
#' # Tweedie distribution with q(x) = exp(-2 x)
#' rpts(10, alpha = 0.5, eta = 1, tp = 2)
rpts <- function(n, alpha, eta, tp = c(1, 1), tf = "poisson-tweedie",
                 step = 1e-3) {
  single <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
  if (!single(n) || n < 0) stop("n must be a single non-negative number")
  if (!single(alpha) || !single(eta)) stop("alpha and eta must be single numbers")
  if (!single(step) || step <= 0) stop("step must be a single positive number")
  .dts_validate_parameters(alpha, eta, tf, FALSE)
  needed <- switch(tf, "discrete-stable" = 0, "discrete-pRDTS" = 2,
                   "beta-prime-tempering" = 2, 1)
  if (needed > 0 && (!is.numeric(tp) || length(tp) < needed ||
                     !all(is.finite(tp)) || any(tp <= 0))) {
    stop(sprintf("tp must contain at least %d positive number(s) for %s", needed, tf))
  }
  .dts_validate_beta(alpha, tp, tf)

  # The draws are step * X, where X has tempering function q(step * x) and
  # scale eta * step^(-alpha).
  scaled <- switch(
    tf,
    "discrete-stable" = tp,
    "discrete-truncated-stable" = tp[1] / step,
    "discrete-pRDTS" = c(tp[1], tp[2] * step^tp[1]),
    "poisson-tweedie" = tp[1] * step,
    "exp-tempering" = tp[1] / step,
    "beta-prime-tempering" =
      c(tp[1:2], step * if (length(tp) > 2) tp[3] else 1),
    "Pareto-tempering" = c(tp[1], 1, step)
  )
  if (tf == "Pareto-tempering") tf <- "beta-prime-tempering"
  scaled_eta <- eta * step^-alpha

  # Work in blocks, which limits the memory for the jumps. The mean number of
  # jumps per draw is at most this bound, its value without tempering.
  jumps <- scaled_eta * gamma(1 - alpha) / alpha
  if (jumps > 1e9) {
    stop("step is too small: each draw could need more than 1e9 jumps")
  }
  n <- floor(n)
  block <- max(1, floor(1e7 / jumps))
  out <- numeric(n)
  start <- 0
  while (start < n) {
    size <- min(block, n - start)
    out[start + seq_len(size)] <- rdts(size, alpha, scaled_eta, scaled, tf)
    start <- start + size
  }
  if (any(out == 0)) {
    warning(sprintf("%d of %d draws are 0, so step = %g is too large",
                    sum(out == 0), n, step))
  }
  step * out
}
