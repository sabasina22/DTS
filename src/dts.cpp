#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace Rcpp;

namespace {

double parameter(const NumericVector& tp, int index, const char* name) {
  if (tp.size() <= index) {
    stop("Missing tempering parameter '%s'", name);
  }
  return tp[index];
}

double gamma_lower(Function gammainc, double shape, double x) {
  return as<double>(gammainc(shape, x));
}

double integral(Function integrate_fn, const char* kind, double alpha,
                const NumericVector& tp, int index = 0) {
  return as<double>(integrate_fn(kind, alpha, tp, index));
}

double levy_mass(const std::string& tf, double alpha, const NumericVector& tp,
                 Function integrate_fn, Function gammainc) {
  if (tf == "discrete-stable") {
    return std::tgamma(1.0 - alpha) / alpha;
  }
  if (tf == "discrete-truncated-stable") {
    const double a = parameter(tp, 0, "a");
    return (std::tgamma(1.0 - alpha) -
            gamma_lower(gammainc, 1.0 - alpha, a) -
            (1.0 - std::exp(-a)) * std::pow(a, -alpha)) / alpha;
  }
  if (tf == "discrete-pRDTS") {
    return integral(integrate_fn, "prdts_lplus", alpha, tp);
  }
  if (tf == "poisson-tweedie") {
    const double a = parameter(tp, 0, "a");
    return (std::tgamma(1.0 - alpha) / alpha) *
      (std::pow(a + 1.0, alpha) - std::pow(a, alpha));
  }
  if (tf == "exp-tempering") {
    const double lambda = parameter(tp, 0, "lambda");
    return std::tgamma(1.0 - alpha) * std::pow(lambda, -alpha) *
      (std::exp(lambda) * gamma_lower(gammainc, alpha + 1.0, lambda) -
       std::tgamma(alpha + 1.0)) / alpha;
  }
  if (tf == "beta-prime-tempering") {
    const double beta = parameter(tp, 0, "beta");
    const double rho = parameter(tp, 1, "rho");
    return (std::tgamma(1.0 - alpha) /
            (alpha * R::beta(rho, beta))) *
      (R::beta(rho, beta - alpha) -
       R::beta(alpha + rho, beta - alpha));
  }
  if (tf == "Pareto-tempering") {
    const double beta = parameter(tp, 0, "beta");
    return (std::tgamma(1.0 - alpha) * beta / alpha) *
      (1.0 / (beta - alpha) - R::beta(alpha + 1.0, beta - alpha));
  }
  stop("Unknown tempering function '%s'", tf);
  return NA_REAL;
}

double coefficient(int j, const std::string& tf, double alpha,
                   const NumericVector& tp, Function integrate_fn,
                   Function gammainc) {
  if (tf == "discrete-stable") {
    return R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  if (tf == "discrete-truncated-stable") {
    const double a = parameter(tp, 0, "a");
    return (std::tgamma(j - alpha) -
            gamma_lower(gammainc, j - alpha, a)) / std::tgamma(j);
  }
  if (tf == "discrete-pRDTS") {
    return integral(integrate_fn, "prdts_coefficient", alpha, tp, j) /
      std::tgamma(j);
  }
  if (tf == "poisson-tweedie") {
    const double a = parameter(tp, 0, "a");
    return std::pow(1.0 + a, -(j - alpha)) *
      R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  if (tf == "exp-tempering") {
    const double lambda = parameter(tp, 0, "lambda");
    return std::exp(lambda) *
      integral(integrate_fn, "exponential_coefficient", alpha, tp, j) *
      R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  if (tf == "beta-prime-tempering") {
    const double beta = parameter(tp, 0, "beta");
    const double rho = parameter(tp, 1, "rho");
    return (R::beta(j - alpha, alpha) *
            R::beta(rho, beta + j - alpha)) /
      (std::tgamma(alpha) * R::beta(rho, beta));
  }
  if (tf == "Pareto-tempering") {
    const double beta = parameter(tp, 0, "beta");
    return (beta / (j + beta - alpha)) *
      R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  stop("Unknown tempering function '%s'", tf);
  return NA_REAL;
}

int maximum_index(const NumericVector& x) {
  int max_value = std::numeric_limits<int>::min();
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (R_finite(x[i])) {
      max_value = std::max(max_value, static_cast<int>(x[i]));
    }
  }
  return std::max(0, max_value);
}

NumericVector probabilities(int k, double alpha, double eta,
                            const std::string& tf, const NumericVector& tp,
                            Function integrate_fn, Function gammainc) {
  NumericVector p(k + 1);
  p[0] = std::exp(-eta * levy_mass(tf, alpha, tp, integrate_fn, gammainc));
  if (k == 0) {
    return p;
  }

  NumericVector coeff(k);
  for (int j = 1; j <= k; ++j) {
    coeff[j - 1] = coefficient(j, tf, alpha, tp, integrate_fn, gammainc);
  }
  for (int i = 1; i <= k; ++i) {
    double sum = 0.0;
    for (int j = 1; j <= i; ++j) {
      sum += coeff[j - 1] * p[i - j];
    }
    p[i] = eta * sum / i;
  }
  return p;
}

double zt_poisson(double lambda) {
  if (lambda < 0.1) {
    const double u = R::runif(0.0, 1.0);
    double probability = lambda / std::expm1(lambda);
    double cumulative = probability;
    int value = 1;
    while (u > cumulative) {
      ++value;
      probability *= lambda / value;
      cumulative += probability;
    }
    return value;
  }

  double value;
  do {
    value = R::rpois(lambda);
  } while (value == 0.0);
  return value;
}

NumericVector q_values(Function q_function, const NumericVector& x) {
  NumericVector q = as<NumericVector>(q_function(x));
  if (q.size() != x.size()) {
    stop("Tempering function returned an unexpected number of values");
  }
  return q;
}

NumericVector sample_f1(int n, double alpha, double levy,
                        Function q_function, double c) {
  if (n <= 0) {
    return NumericVector(0);
  }
  const double acceptance = levy * alpha * (1.0 - alpha) / c;
  if (!R_finite(acceptance) || acceptance <= 0.0) {
    stop("Invalid rejection-sampling acceptance probability");
  }

  std::vector<double> accepted;
  accepted.reserve(n);
  while (static_cast<int>(accepted.size()) < n) {
    const int batch = std::max(n - static_cast<int>(accepted.size()),
      static_cast<int>(std::ceil((n - accepted.size()) * 1.05 / acceptance)));
    NumericVector x(batch);
    for (int i = 0; i < batch; ++i) {
      const double u1 = R::runif(0.0, 1.0);
      const double u2 = R::runif(0.0, 1.0);
      x[i] = std::pow(u1, 1.0 / (1.0 - alpha)) *
        std::pow(u2, -1.0 / alpha);
    }

    NumericVector q = q_values(q_function, x);
    for (int i = 0; i < batch; ++i) {
      const double m = std::min(x[i], 1.0);
      const double accept_probability =
        q[i] * (-std::expm1(-x[i])) / (c * m);
      if (R::runif(0.0, 1.0) <= accept_probability) {
        accepted.push_back(x[i]);
        if (static_cast<int>(accepted.size()) == n) {
          break;
        }
      }
    }
  }

  NumericVector result(n);
  for (int i = 0; i < n; ++i) {
    result[i] = accepted[i];
  }
  return result;
}

NumericVector sample_f2(int n, double alpha, double a,
                        Function q_function) {
  std::vector<double> accepted;
  accepted.reserve(n);
  while (static_cast<int>(accepted.size()) < n) {
    const int batch = std::max(1, n - static_cast<int>(accepted.size()));
    NumericVector x(batch);
    for (int i = 0; i < batch; ++i) {
      // The acceptance ratio uses rate a, and R::rgamma takes a scale.
      x[i] = R::rgamma(1.0 - alpha, 1.0 / a);
    }
    NumericVector q = q_values(q_function, x);
    for (int i = 0; i < batch; ++i) {
      const double accept_probability =
        q[i] * (-std::expm1(-x[i])) /
        (x[i] * std::exp(-a * x[i]));
      if (R::runif(0.0, 1.0) <= accept_probability) {
        accepted.push_back(x[i]);
        if (static_cast<int>(accepted.size()) == n) {
          break;
        }
      }
    }
  }
  NumericVector result(n);
  for (int i = 0; i < n; ++i) {
    result[i] = accepted[i];
  }
  return result;
}

NumericVector sample_lambdas(int n, double alpha, double levy,
                             const std::string& tf,
                             const NumericVector& tp,
                             Function q_function, double c) {
  if (n <= 0) {
    return NumericVector(0);
  }
  if (tf == "poisson-tweedie") {
    const double a = parameter(tp, 0, "a");
    const double prob_f1 = levy * alpha * (1.0 - alpha) / c;
    const double prob_f2 = a * (std::pow(1.0 + 1.0 / a, alpha) - 1.0) /
      alpha;
    if (prob_f1 < prob_f2) {
      return sample_f2(n, alpha, a, q_function);
    }
  }
  return sample_f1(n, alpha, levy, q_function, c);
}

} // namespace

// [[Rcpp::export]]
NumericVector dts_pmf_cpp(NumericVector x, double alpha, double eta,
                          NumericVector tp, std::string tf, bool zt,
                          Function integrate_fn, Function gammainc) {
  const int k = maximum_index(x);
  NumericVector p = probabilities(k, alpha, eta, tf, tp,
                                  integrate_fn, gammainc);
  if (zt) {
    const double denominator = 1.0 - p[0];
    for (int i = 1; i <= k; ++i) {
      p[i] /= denominator;
    }
    p[0] = 0.0;
  }

  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (!R_finite(x[i])) {
      out[i] = 0.0;
    } else if (x[i] < 0.0) {
      out[i] = 0.0;
    } else if (std::floor(x[i]) != x[i]) {
      warning("non-integer x = %g", x[i]);
      out[i] = 0.0;
    } else {
      out[i] = p[static_cast<int>(x[i])];
    }
  }
  return out;
}

// [[Rcpp::export]]
NumericVector dts_cdf_cpp(NumericVector x, double alpha, double eta,
                          NumericVector tp, std::string tf, bool zt,
                          Function integrate_fn, Function gammainc) {
  const int k = maximum_index(x);
  NumericVector p = probabilities(k, alpha, eta, tf, tp,
                                  integrate_fn, gammainc);
  if (zt) {
    const double denominator = 1.0 - p[0];
    for (int i = 1; i <= k; ++i) {
      p[i] /= denominator;
    }
    p[0] = 0.0;
  }

  for (int i = 1; i <= k; ++i) {
    p[i] += p[i - 1];
  }
  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (!R_finite(x[i]) || x[i] < 0.0 || (zt && x[i] < 1.0)) {
      out[i] = 0.0;
    } else {
      const int index = std::min(k, static_cast<int>(x[i]));
      out[i] = p[index];
    }
  }
  return out;
}

// [[Rcpp::export]]
NumericVector dts_sample_cpp(int n, double alpha, double eta,
                             NumericVector tp, std::string tf, double c,
                             bool zt, Function integrate_fn,
                             Function gammainc, Function q_function) {
  RNGScope scope;
  if (n < 0) {
    stop("'n' must be a non-negative integer");
  }
  const double levy = levy_mass(tf, alpha, tp, integrate_fn, gammainc);
  NumericVector counts(n);
  double total_count = 0.0;
  for (int i = 0; i < n; ++i) {
    counts[i] = zt ? zt_poisson(eta * levy) : R::rpois(eta * levy);
    total_count += counts[i];
  }
  if (total_count > std::numeric_limits<int>::max()) {
    stop("Sample requires too many compound-Poisson components");
  }
  NumericVector lambdas = sample_lambdas(
    static_cast<int>(total_count), alpha, levy, tf, tp, q_function, c);
  NumericVector jumps(lambdas.size());
  for (R_xlen_t i = 0; i < lambdas.size(); ++i) {
    jumps[i] = zt_poisson(lambdas[i]);
  }

  NumericVector out(n);
  int offset = 0;
  for (int i = 0; i < n; ++i) {
    const int count = static_cast<int>(counts[i]);
    for (int j = 0; j < count; ++j) {
      out[i] += jumps[offset++];
    }
  }
  return out;
}

// [[Rcpp::export]]
double dts_nll_cpp(NumericVector pv, NumericVector sample,
                   std::string tf, bool zt, Function integrate_fn,
                   Function gammainc) {
  if (pv.size() < 2) {
    stop("'pv' must contain at least alpha and eta");
  }
  NumericVector tp = pv.size() > 2 ? pv[Range(2, pv.size() - 1)] :
    NumericVector(0);
  if (tf == "poisson-tweedie") {
    if (pv[0] >= 0.99 || pv[0] < 0.001) {
      return 100000000000.0;
    }
  } else if (pv[0] >= 0.95 || pv[0] < 0.1) {
    if (tf == "discrete-stable" && !zt) {
      return 10000000.0;
    }
    if (tf == "discrete-pRDTS" && !zt) {
      return 1000000000.0;
    }
    return 100000000000.0;
  }
  if ((tf == "beta-prime-tempering" || tf == "Pareto-tempering") &&
      parameter(tp, 0, "beta") <= pv[0]) {
    return 100000000000.0;
  }

  const int k = maximum_index(sample);
  NumericVector p = probabilities(k, pv[0], pv[1], tf, tp,
                                  integrate_fn, gammainc);
  if (zt) {
    const double denominator = 1.0 - p[0];
    for (int i = 1; i <= k; ++i) {
      p[i] /= denominator;
    }
    p[0] = 0.0;
  }

  double result = 0.0;
  for (R_xlen_t i = 0; i < sample.size(); ++i) {
    if (!R_finite(sample[i]) || sample[i] < 0.0 ||
        std::floor(sample[i]) != sample[i] ||
        (zt && sample[i] == 0.0)) {
      continue;
    }
    const int value = static_cast<int>(sample[i]);
    if (value <= k) {
      result -= std::log(p[value]);
    }
  }
  return result;
}
