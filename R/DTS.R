#' The probability mass function of the discrete tempered stable distribution.
#'
#' @param x Vector of points.
#' @param alpha Index of stability; a number in (0, 1).
#' @param eta A positive parameter.
#' @param tp Vector of tempering parameters.
#' @param tf Tempering function: "discrete-stable", "discrete-truncated-stable",
#'   "discrete-pRDTS", "poisson-tweedie", "exp-tempering",
#'   "beta-prime-tempering", or "Pareto-tempering".
#' @param zt Logical; if TRUE, calculate zero-truncated probabilities.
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
  dts_pmf_cpp(x, alpha, eta, tp, tf, zt, .dts_integral, expint::gammainc)
}

#' The cumulative distribution function of the discrete tempered stable distribution.
#'
#' @inheritParams ddts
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
  dts_cdf_cpp(x, alpha, eta, tp, tf, zt, .dts_integral, expint::gammainc)
}

#' Simulation from a discrete tempered stable distribution.
#'
#' @param n Number of observations.
#' @inheritParams ddts
#' @param c Essential supremum of the tempering function.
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
  dts_sample_cpp(n, alpha, eta, tp, tf, c, zt, .dts_integral,
                 expint::gammainc, .dts_q_function(tf, tp))
}

#' Negative log-likelihood for a discrete tempered stable distribution.
#'
#' @param pv Vector of parameters.
#' @param smpl Sample data to be used for estimation.
#' @param tf Tempering function: "discrete-stable", "discrete-truncated-stable",
#'   "discrete-pRDTS", "poisson-tweedie", "exp-tempering",
#'   "beta-prime-tempering", or "Pareto-tempering".
#' @param zt Logical; if TRUE, calculate the zero-truncated likelihood.
#'
#' @return A number: the negative log-likelihood.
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

.dts_integral <- function(kind, alpha, tp, index = 0L) {
  if (kind == "prdts_lplus") {
    q <- tp[1]
    a <- tp[2]
    return(stats::integrate(
      function(y) (1 - exp(-y)) * exp(-a * y^q) * y^(-alpha - 1),
      0, Inf
    )$value)
  }
  if (kind == "prdts_coefficient") {
    q <- tp[1]
    a <- tp[2]
    return(stats::integrate(
      function(y) exp(-y - a * y^q) * y^(index - alpha - 1),
      0, Inf
    )$value)
  }
  if (kind == "exponential_coefficient") {
    lambda <- tp[1]
    return(stats::integrate(
      function(t) exp(-t) * (t / lambda)^(alpha - index),
      lower = lambda, upper = Inf
    )$value)
  }
  stop("Unknown integral requested by the C++ backend")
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
      vapply(x, function(value) {
        stats::integrate(
          function(s) exp(-value * s) * s^(tp[2] - 1) *
            (1 + s)^(-tp[1] - tp[2]),
          0, Inf
        )$value / beta(tp[2], tp[1])
      }, numeric(1))
    },
    "Pareto-tempering" = function(x) {
      vapply(x, function(value) {
        stats::integrate(
          function(v) tp[1] * exp(-value * v) * (v + 1)^(-tp[1] - 1),
          0.0001, Inf, rel.tol = 0.00001
        )$value
      }, numeric(1))
    }
  )
}
