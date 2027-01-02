#' The zero-truncated Poisson distribution.
#'
#' Probability mass function, cumulative distribution function, quantile function
#' and random samples for a Poisson variable conditioned on being positive.
#'
#' @param x Vector of points.
#' @param p Vector of probabilities.
#' @param lambda Positive mean of the Poisson distribution before truncation.
#'   It is recycled, so each point or draw can have its own value.
#' @param n Number of observations.
#' @param log Logical; if TRUE, return log-probabilities.
#' @param lower.tail Logical; if TRUE, probabilities are \eqn{P(K \le x)},
#'   otherwise \eqn{P(K > x)}.
#'
#' @return \code{dztp} returns probabilities, \code{pztp} returns cumulative
#'   probabilities, \code{qztp} returns quantiles and \code{rztp} returns a
#'   vector of \code{n} observations.
#' @details
#' For k = 1, 2, ..., the probabilities are
#'   \deqn{p(k) = \frac{\lambda^k}{k! (e^\lambda - 1)}.}{p(k) = lambda^k / (k! (e^lambda - 1)).}
#'   The mean is \eqn{\lambda / (1 - e^{-\lambda})}{lambda / (1 - e^(-lambda))},
#'   which is larger than \eqn{\lambda}{lambda}.
#'   The quantile of p is the smallest k with \eqn{P(K \le k) \ge p}{P(K <= k) >= p}.
#'   See \code{vignette("dts-theory", package = "DTS")} for the theory.
#'
#' @seealso \code{\link{fit_ztp}} and \code{\link{eztp}} for estimation.
#' @references N. L. Johnson, A. W. Kemp and S. Kotz. Univariate Discrete
#'   Distributions, 3rd edition. Wiley, 2005.
#' @examples
#' dztp(0:5, lambda = 1.5)
#' pztp(0:5, lambda = 1.5)
#' qztp(c(0.5, 0.95), lambda = 1.5)
#' rztp(10, lambda = 1.5)
#' @name ztp
NULL

#' @rdname ztp
#' @export
dztp <- function(x, lambda, log = FALSE) {
  .ztp_validate_lambda(lambda)
  # log(1 - e^{-lambda}), accurate for small lambda
  log_p <- stats::dpois(x, lambda, log = TRUE) - log(-expm1(-lambda))
  log_p[!is.na(x) & x < 1] <- -Inf
  if (log) log_p else exp(log_p)
}

#' @rdname ztp
#' @export
pztp <- function(x, lambda, lower.tail = TRUE) {
  .ztp_validate_lambda(lambda)
  positive <- -expm1(-lambda)
  # Every formula below needs x >= 1. Below 1 the tails are 0 and 1.
  upper <- stats::ppois(x, lambda, lower.tail = FALSE) / positive
  if (lower.tail) {
    # Each form is used where its subtraction does not cancel.
    p <- ifelse(rep_len(lambda, length(upper)) < 1, 1 - upper,
                (stats::ppois(x, lambda) - exp(-lambda)) / positive)
  } else {
    p <- upper
  }
  p[!is.na(x) & x < 1] <- if (lower.tail) 0 else 1
  p
}

#' @rdname ztp
#' @export
qztp <- function(p, lambda, lower.tail = TRUE) {
  .ztp_validate_lambda(lambda)
  n <- if (length(p) == 0) 0 else max(length(p), length(lambda))
  p <- rep_len(as.numeric(p), n)
  lambda <- rep_len(lambda, n)
  outside <- !is.na(p) & (p < 0 | p > 1)
  if (any(outside)) {
    warning("p must be between 0 and 1: NaNs produced")
    p[outside] <- NaN
  }

  # P(K > k) = P(Y > k) / P(Y > 0) for Y ~ Pois(lambda) and k >= 1, which is
  # accurate for any lambda. Small lower-tail p would be lost in 1 - p.
  positive <- -expm1(-lambda)
  k <- stats::qpois((if (lower.tail) 1 - p else p) * positive, lambda,
                    lower.tail = FALSE)
  if (lower.tail) {
    small <- which(p < 0.5 & lambda >= 1)
    k[small] <- stats::qpois((exp(-lambda) + p * positive)[small], lambda[small])
  }
  k <- pmax(1, k)

  # Rounding can put k one step off, so compare with pztp(). The margin lets
  # qztp(pztp(k)) return k.
  margin <- 4 * .Machine$double.eps
  reached <- function(k, i) {
    if (lower.tail) {
      pztp(k, lambda[i]) >= p[i] * (1 - margin)
    } else {
      pztp(k, lambda[i], lower.tail = FALSE) <= p[i] * (1 + margin)
    }
  }
  i <- which(is.finite(k) & k > 1)
  while (length(i <- i[k[i] > 1]) && length(i <- i[reached(k[i] - 1, i)])) {
    k[i] <- k[i] - 1
  }
  i <- which(is.finite(k))
  while (length(i) && length(i <- i[!reached(k[i], i)])) {
    k[i] <- k[i] + 1
  }
  k
}

#' @rdname ztp
#' @export
rztp <- function(n, lambda) {
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 0) {
    stop("n must be a single non-negative number")
  }
  .ztp_validate_lambda(lambda)
  zt_poisson_cpp(rep_len(as.numeric(lambda), n))
}

#' Negative log-likelihood for the zero-truncated Poisson distribution.
#'
#' For use with an optimizer. \code{\link{fit_ztp}} finds the estimate directly.
#'
#' @param lambda Parameter of the distribution; a single number.
#' @param smpl Sample data to be used for estimation: positive whole numbers.
#'
#' @return A number: the negative log-likelihood. If \code{lambda} is not a
#'   positive finite number, a very large value, which keeps an optimizer away.
#' @export
#'
#' @examples
#' smpl <- rztp(100, 1.5)
#' eztp(1.5, smpl)
#' optimize(eztp, c(0.01, 10), smpl = smpl)$minimum
eztp <- function(lambda, smpl) {
  .ztp_validate_sample(smpl)
  if (!is.numeric(lambda) || length(lambda) != 1) {
    stop("lambda must be a single number")
  }
  if (!is.finite(lambda) || lambda <= 0) {
    return(1e11)
  }
  -sum(dztp(smpl, lambda, log = TRUE))
}

#' Maximum likelihood estimate for the zero-truncated Poisson distribution.
#'
#' @param smpl Sample data: positive whole numbers.
#'
#' @return A named vector with the estimate \code{lambda}, its large-sample
#'   standard error \code{se}, and the negative log-likelihood \code{nll} at the
#'   estimate. If every observation is 1, the likelihood has no positive
#'   maximizer: \code{lambda} is 0, its limit, \code{se} is \code{NA}, and there
#'   is a warning.
#' @details
#' The estimate solves
#'   \eqn{\bar{k} = \lambda / (1 - e^{-\lambda})}{mean(smpl) = lambda / (1 - e^(-lambda))},
#'   so it is also the moment estimate.
#' @export
#'
#' @examples
#' fit_ztp(rztp(1000, 1.5))
fit_ztp <- function(smpl) {
  .ztp_validate_sample(smpl)
  m <- mean(smpl)
  if (m == 1) {
    warning("every observation is 1, so the estimate of lambda is 0")
    return(c(lambda = 0, se = NA, nll = 0))
  }
  # The mean lies between lambda and lambda + 1, which brackets the root.
  lambda <- stats::uniroot(function(l) l / -expm1(-l) - m, c(m - 1, m),
                           tol = 1e-12)$root
  variance <- m * (1 + lambda - m)
  c(lambda = lambda, se = lambda / sqrt(length(smpl) * variance),
    nll = eztp(lambda, smpl))
}

.ztp_validate_lambda <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) == 0 ||
      !all(is.finite(lambda)) || any(lambda <= 0)) {
    stop("lambda must be positive and finite")
  }
}

.ztp_validate_sample <- function(smpl) {
  if (!is.numeric(smpl) || length(smpl) == 0 || !all(is.finite(smpl)) ||
      any(smpl < 1) || any(smpl != floor(smpl))) {
    stop("smpl must contain only positive whole numbers")
  }
}
