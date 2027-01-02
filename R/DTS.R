#' The probability mass function of the discrete tempered stable distribution.
#'
#' @param x Vector of points.
#' @param alpha Index of stability; a number in (0, 1).
#' @param eta A positive parameter.
#' @param tp Vector of tempering parameters. For "beta-prime-tempering" it is
#'   \code{c(beta, rho)} or \code{c(beta, rho, scale)}: the tempering function
#'   is \eqn{q(x) = E[e^{-scale\, x S}]} with \eqn{S \sim} BetaPrime(rho, beta),
#'   and scale defaults to 1. For "beta-prime-tempering" and "Pareto-tempering",
#'   beta must be greater than alpha.
#' @param tf Tempering function: "discrete-stable", "discrete-truncated-stable",
#'   "discrete-pRDTS", "poisson-tweedie", "exp-tempering",
#'   "beta-prime-tempering", or "Pareto-tempering".
#' @param zt Logical; if TRUE, calculate zero-truncated probabilities.
#'
#' @details
#' Given T, X is Poisson with mean T, where T is positive tempered stable with
#'   Levy density \eqn{\eta q(x) x^{-1-\alpha}}{eta q(x) x^(-1-alpha)}, x > 0.
#'   With \code{zt = TRUE}, the distribution is that of X given X > 0.
#'   See \code{vignette("dts-theory", package = "DTS")} for the theory.
#'
#' @return A vector of probabilities.
#' @useDynLib DTS, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @export
#'
#' @references M. Grabchak. Discrete tempered stable distributions.
#'   Methodology and Computing in Applied Probability, 24(3):1877-1890, 2021.
#' @examples
#' x <- 0:10
#' ddts(x, 0.5, 1)
ddts <- function(x, alpha, eta, tp = c(1, 1), tf = "poisson-tweedie",
                 zt = FALSE) {
  .dts_validate_parameters(alpha, eta, tf, zt)
  .dts_validate_tp(tp, tf)
  .dts_validate_beta(alpha, tp, tf)
  dts_pmf_cpp(x, alpha, eta, tp, tf, zt, .dts_integral, expint::gammainc)
}

#' The cumulative distribution function of the discrete tempered stable distribution.
#'
#' @inheritParams ddts
#'
#' @details
#' Given T, X is Poisson with mean T, where T is positive tempered stable with
#'   Levy density \eqn{\eta q(x) x^{-1-\alpha}}{eta q(x) x^(-1-alpha)}, x > 0.
#'   With \code{zt = TRUE}, the distribution is that of X given X > 0.
#'   See \code{vignette("dts-theory", package = "DTS")} for the theory.
#'
#' @return A vector of cumulative probabilities.
#' @export
#'
#' @references M. Grabchak. Discrete tempered stable distributions.
#'   Methodology and Computing in Applied Probability, 24(3):1877-1890, 2021.
#' @examples
#' x <- 0:10
#' pdts(x, 0.5, 1)
pdts <- function(x, alpha, eta, tp = c(1, 1), tf = "poisson-tweedie",
                 zt = FALSE) {
  .dts_validate_parameters(alpha, eta, tf, zt)
  .dts_validate_tp(tp, tf)
  .dts_validate_beta(alpha, tp, tf)
  dts_cdf_cpp(x, alpha, eta, tp, tf, zt, .dts_integral, expint::gammainc)
}

#' Simulation from a discrete tempered stable distribution.
#'
#' @param n Number of observations.
#' @inheritParams ddts
#' @param c Essential supremum of the tempering function.
#'
#' @details
#' X is simulated as a sum of a Poisson number of jumps. Each jump is a
#'   zero-truncated Poisson variable with a random parameter. With
#'   \code{zt = TRUE}, the number of jumps is zero-truncated Poisson as well.
#'   See \code{vignette("dts-theory", package = "DTS")} for the theory.
#'
#' @return A vector of observations from a discrete tempered stable distribution.
#' @export
#'
#' @references M. Grabchak. Discrete tempered stable distributions.
#'   Methodology and Computing in Applied Probability, 24(3):1877-1890, 2021.
#' @examples
#' n <- 10
#' rdts(n, 0.5, 1)
rdts <- function(n, alpha, eta, tp = c(1, 1), tf = "poisson-tweedie",
                 c = 1, zt = FALSE) {
  if (!is.logical(zt) || length(zt) != 1) {
    stop("zt must be a single logical value")
  }
  if (!tf %in% .dts_types) {
    warning(paste("Unknown tempering function", tf, "- returning NA"))
    return(NA)
  }
  if (alpha <= 0 || alpha >= 1) {
    warning("alpha should be between 0 and 1")
    return(NA)
  }
  if (eta <= 0) {
    warning("eta should be a positive number")
    return(NA)
  }
  .dts_validate_tp(tp, tf)
  .dts_validate_beta(alpha, tp, tf)
  dts_sample_cpp(n, alpha, eta, tp, tf, c, zt, .dts_integral,
                 expint::gammainc, .dts_q_function(tf, tp))
}

#' Negative log-likelihood for a discrete tempered stable distribution.
#'
#' @param pv Vector of parameters.
#' @param smpl Sample data to be used for estimation: non-negative whole numbers,
#'   or positive ones when \code{zt = TRUE}. Other values, including missing
#'   ones, are ignored with a warning.
#' @param tf Tempering function: "discrete-stable", "discrete-truncated-stable",
#'   "discrete-pRDTS", "poisson-tweedie", "exp-tempering",
#'   "beta-prime-tempering", or "Pareto-tempering".
#' @param zt Logical; if TRUE, calculate the zero-truncated likelihood.
#'
#' @return A number: the negative log-likelihood, or a very large value when a parameter is
#'   outside its range, which keeps an optimizer away.
#' @export
#'
#' @references M. Grabchak. Discrete tempered stable distributions.
#'   Methodology and Computing in Applied Probability, 24(3):1877-1890, 2021.
#' @examples
#' pv <- c(0.5, 1, 1)
#' smpl <- rdts(100, 0.5, 1)
#' edts(pv, smpl)
edts <- function(pv, smpl, tf = "poisson-tweedie", zt = FALSE) {
  if (!tf %in% .dts_types) {
    warning(paste("Unknown tempering function", tf, "- returning NA"))
    return(NA)
  }
  if (!is.logical(zt) || length(zt) != 1) {
    stop("zt must be a single logical value")
  }
  # An optimizer may try values outside the parameter space. Keep it away.
  if (length(pv) >= 2 && isTRUE(any(pv[-1] <= 0))) {
    return(1e11)
  }
  # dts_nll_cpp() skips the same values.
  ignored <- sum(!is.finite(smpl) | smpl < zt | smpl != floor(smpl), na.rm = TRUE)
  if (ignored > 0) {
    warning(sprintf(
      "ignored %d of %d values in smpl that are not %s whole numbers",
      ignored, length(smpl), if (zt) "positive" else "non-negative"
    ))
  }
  dts_nll_cpp(pv, smpl, tf, zt, .dts_integral, expint::gammainc)
}

.dts_types <- c(
  "discrete-stable",
  "discrete-truncated-stable",
  "discrete-pRDTS",
  "poisson-tweedie",
  "exp-tempering",
  "beta-prime-tempering",
  "Pareto-tempering"
)

.dts_validate_parameters <- function(alpha, eta, tf, zt) {
  if (!is.logical(zt) || length(zt) != 1) {
    stop("zt must be a single logical value")
  }
  if (!tf %in% .dts_types) {
    stop(paste("Unknown tempering function", tf, "- returning NA"))
  }
  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be between 0 and 1")
  }
  if (eta <= 0) {
    stop("eta must be a positive number")
  }
}

.dts_validate_tp <- function(tp, tf) {
  needed <- switch(tf, "discrete-stable" = 0, "discrete-pRDTS" = 2,
                   "beta-prime-tempering" = 2, 1)
  # The optional third value for beta-prime tempering is its scale.
  used <- tp[seq_len(min(length(tp), if (tf == "beta-prime-tempering") 3 else needed))]
  if (needed > 0 && (!is.numeric(used) || length(used) < needed ||
                     !all(is.finite(used)) || any(used <= 0))) {
    stop(sprintf("tp must contain %d positive %s for %s", needed,
                 if (needed == 1) "number" else "numbers", tf))
  }
}

# The closed forms contain B(rho, beta - alpha), which needs beta > alpha.
.dts_validate_beta <- function(alpha, tp, tf) {
  if (tf %in% c("beta-prime-tempering", "Pareto-tempering") &&
      length(tp) > 0 && !isTRUE(tp[1] > alpha)) {
    stop(paste0("beta, the first value of tp, must be greater than alpha for ",
                tf))
  }
}

.dts_integral <- function(kind, alpha, tp, index = 0L) {
  if (kind == "exponential_coefficient") {
    # E[(1 + S)^(alpha - index)] for S ~ Exp(lambda). The integrand falls from 1
    # at rate lambda + index - alpha, so y = rate * s keeps its width near 1.
    lambda <- tp[1]
    rate <- lambda + index - alpha
    return(lambda / rate * stats::integrate(
      function(y) exp(-lambda * y / rate + (alpha - index) * log1p(y / rate)),
      lower = 0, upper = Inf, rel.tol = 1e-10, abs.tol = 0
    )$value)
  }
  # Beta-prime tempering with scale s != 1, where the closed forms do not
  # apply. Both are expectations over S ~ BetaPrime(rho, beta):
  #   beta_prime_lplus       : Gamma(1 - alpha) / alpha * E[(1 + sS)^alpha - (sS)^alpha]
  #   beta_prime_coefficient : E[(1 + sS)^(alpha - index)]
  if (kind == "beta_prime_lplus") {
    mean_term <- .dts_beta_prime_mean(function(y) {
      # (1 + y)^alpha - y^alpha, written to avoid cancellation for large y
      ifelse(y > 1, y^alpha * expm1(alpha * log1p(1 / y)), (1 + y)^alpha - y^alpha)
    }, tp)
    return(gamma(1 - alpha) / alpha * mean_term)
  }
  if (kind == "beta_prime_coefficient") {
    return(.dts_beta_prime_mean(function(y) exp((alpha - index) * log1p(y)), tp))
  }
  stop("Unknown integral requested by the C++ backend")
}

# E[g(scale * S)] for S ~ BetaPrime(rho, beta), with tp = c(beta, rho, scale).
# Integrates over T = S / (1 + S) ~ Beta(rho, beta), a finite interval.
# abs.tol = 0: the coefficients for large index are tiny, and integrate()'s
# default absolute tolerance would accept a poor approximation of them.
.dts_beta_prime_mean <- function(g, tp) {
  beta <- tp[1]
  rho <- tp[2]
  scale <- tp[3]
  stats::integrate(
    function(t) g(scale * t / (1 - t)) * stats::dbeta(t, rho, beta),
    0, 1, rel.tol = 1e-10, abs.tol = 0
  )$value
}

.dts_q_function <- function(tf, tp) {
  switch(
    tf,
    "discrete-stable" = function(x) rep(1, length(x)),
    "discrete-truncated-stable" = function(x) as.numeric(x < tp[1]),
    "discrete-pRDTS" = function(x) exp(-tp[2] * x^tp[1]),
    "poisson-tweedie" = function(x) exp(-tp[1] * x),
    "exp-tempering" = function(x) tp[1] / (x + tp[1]),
    "beta-prime-tempering" = function(x) {
      scale <- if (length(tp) > 2) tp[3] else 1
      vapply(scale * x, function(value) {
        stats::integrate(
          function(s) exp(-value * s) * s^(tp[2] - 1) *
            (1 + s)^(-tp[1] - tp[2]),
          0, Inf
        )$value / beta(tp[2], tp[1])
      }, numeric(1))
    },
    "Pareto-tempering" = .dts_q_function("beta-prime-tempering", c(tp[1], 1))
  )
}
