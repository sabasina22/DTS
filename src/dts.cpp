#include <Rcpp.h>
#include <R_ext/Applic.h>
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

// Optional third parameter of "beta-prime-tempering": the tempering function
// is q(x) = E[exp(-scale * x * S)] with S ~ BetaPrime(rho, beta). Default 1.
double beta_prime_scale(const NumericVector& tp) {
  if (tp.size() <= 2) {
    return 1.0;
  }
  if (!R_finite(tp[2]) || tp[2] <= 0.0) {
    stop("The beta-prime-tempering scale must be a positive number");
  }
  return tp[2];
}

double gamma_upper(Function gammainc, double shape, double x) {
  return as<double>(gammainc(shape, x));
}

double integral(Function integrate_fn, const char* kind, double alpha,
                const NumericVector& tp, int index = 0) {
  return as<double>(integrate_fn(kind, alpha, tp, index));
}

// The "discrete-pRDTS" integrals, with q(y) = exp(-a y^p) and y = e^u:
//   Levy mass:     int (1 - e^{-y}) q(y) y^{-alpha - 1} dy,     power = -alpha
//   coefficient j: int e^{-y} q(y) y^{j - alpha - 1} dy,        power = j - alpha
// On the u scale the log of the integrand is concave, so its single peak can be
// located first. Integrating over y directly can miss a narrow peak, and
// y^{j - alpha - 1} overflows for large j.
struct PrdtsIntegrand {
  double power, p, a;
  bool levy;
  double start, direction, peak;

  double log_value(double u) const {
    const double y = std::exp(u);
    double log_factor = -y;
    if (levy) {
      log_factor = y < 1e-8 ? u - y / 2.0 : std::log(-std::expm1(-y));
    }
    return power * u + log_factor - a * std::exp(p * u);
  }

  double slope(double u) const {
    const double y = std::exp(u);
    double factor_slope = -y;
    if (levy) {
      factor_slope = y < 1e-8 ? 1.0 : (y > 700.0 ? 0.0 : y / std::expm1(y));
    }
    return power + factor_slope - a * p * std::exp(p * u);
  }
};

// The integrand relative to its peak, at distances x from it on one side.
void prdts_relative(double* x, int n, void* data) {
  const PrdtsIntegrand& f = *static_cast<PrdtsIntegrand*>(data);
  for (int i = 0; i < n; ++i) {
    x[i] = std::exp(f.log_value(f.start + f.direction * x[i]) - f.peak);
  }
}

// Returns the integral divided by exp(log_scale).
double prdts_integral(double power, bool levy, const NumericVector& tp,
                      double log_scale) {
  PrdtsIntegrand f;
  f.power = power;
  f.levy = levy;
  f.p = parameter(tp, 0, "p");
  f.a = parameter(tp, 1, "a");
  if (!R_finite(f.p) || !R_finite(f.a) || f.a < 0.0) {
    stop("The discrete-pRDTS tempering parameters must be positive numbers");
  }

  double low = -1.0;
  double high = 1.0;
  while (f.slope(low) < 0.0) low *= 2.0;
  while (f.slope(high) > 0.0) high *= 2.0;
  for (int i = 0; i < 60; ++i) {
    const double middle = (low + high) / 2.0;
    (f.slope(middle) > 0.0 ? low : high) = middle;
  }
  f.start = (low + high) / 2.0;
  f.peak = f.log_value(f.start);

  double total = 0.0;
  for (int side = 0; side < 2; ++side) {
    f.direction = side == 0 ? -1.0 : 1.0;
    // Integrate until the integrand is below e^{-40} of its peak. Concavity
    // bounds what is left, and keeps the peak from being a small part of the
    // interval.
    const double log_cutoff = f.peak - 40.0;
    double width = 1.0;
    while (f.log_value(f.start + f.direction * width) > log_cutoff) {
      width *= 2.0;
    }
    while (f.log_value(f.start + f.direction * width / 2.0) < log_cutoff) {
      width /= 2.0;
    }

    double lower = 0.0, absolute = 0.0, relative = 1e-10;
    double value, error;
    int evaluations, status, limit = 200, work_length = 800, last;
    std::vector<int> index(limit);
    std::vector<double> work(work_length);
    Rdqags(prdts_relative, &f, &lower, &width, &absolute, &relative, &value,
           &error, &evaluations, &status, &limit, &work_length, &last,
           index.data(), work.data());
    // The status can report roundoff although the error is already small.
    if (!(error <= 1e-6 * value)) {
      stop("A discrete-pRDTS integral did not converge");
    }
    total += value;
  }
  return total * std::exp(f.peak - log_scale);
}

double levy_mass(const std::string& tf, double alpha, const NumericVector& tp,
                 Function integrate_fn, Function gammainc) {
  if (tf == "discrete-stable") {
    return std::tgamma(1.0 - alpha) / alpha;
  }
  if (tf == "discrete-truncated-stable") {
    const double a = parameter(tp, 0, "a");
    return (std::tgamma(1.0 - alpha) -
            gamma_upper(gammainc, 1.0 - alpha, a) -
            (1.0 - std::exp(-a)) * std::pow(a, -alpha)) / alpha;
  }
  if (tf == "discrete-pRDTS") {
    return prdts_integral(-alpha, true, tp, 0.0);
  }
  if (tf == "poisson-tweedie") {
    const double a = parameter(tp, 0, "a");
    return (std::tgamma(1.0 - alpha) / alpha) *
      (std::pow(a + 1.0, alpha) - std::pow(a, alpha));
  }
  if (tf == "exp-tempering") {
    const double lambda = parameter(tp, 0, "lambda");
    // Gamma(1 - alpha) / alpha * E[(1 + S)^alpha - S^alpha], S ~ Exp(lambda).
    // By parts, E[(1 + S)^alpha] = 1 + alpha / lambda * E[(1 + S)^(alpha - 1)],
    // which avoids exp(lambda), too large to store for lambda above 709.
    const double mean_power =
      integral(integrate_fn, "exponential_coefficient", alpha, tp, 1);
    return std::tgamma(1.0 - alpha) / alpha *
      (1.0 + alpha / lambda * mean_power -
       std::tgamma(alpha + 1.0) * std::pow(lambda, -alpha));
  }
  if (tf == "beta-prime-tempering") {
    const double beta = parameter(tp, 0, "beta");
    const double rho = parameter(tp, 1, "rho");
    if (beta_prime_scale(tp) != 1.0) {
      return integral(integrate_fn, "beta_prime_lplus", alpha, tp);
    }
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
    // Lower incomplete gamma(j - alpha, a) / Gamma(j), on the log scale: the
    // gamma functions are too large to store for j above 171.
    return std::exp(std::lgamma(j - alpha) - std::lgamma(j) +
                    R::pgamma(a, j - alpha, 1.0, true, true));
  }
  if (tf == "discrete-pRDTS") {
    return prdts_integral(j - alpha, false, tp, std::lgamma(j));
  }
  if (tf == "poisson-tweedie") {
    const double a = parameter(tp, 0, "a");
    return std::pow(1.0 + a, -(j - alpha)) *
      R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  if (tf == "exp-tempering") {
    return integral(integrate_fn, "exponential_coefficient", alpha, tp, j) *
      R::beta(j - alpha, alpha) / std::tgamma(alpha);
  }
  if (tf == "beta-prime-tempering") {
    const double beta = parameter(tp, 0, "beta");
    const double rho = parameter(tp, 1, "rho");
    if (beta_prime_scale(tp) != 1.0) {
      return R::beta(j - alpha, alpha) / std::tgamma(alpha) *
        integral(integrate_fn, "beta_prime_coefficient", alpha, tp, j);
    }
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
                            bool zt, Function integrate_fn,
                            Function gammainc) {
  NumericVector p(k + 1);
  const double rate = eta * levy_mass(tf, alpha, tp, integrate_fn, gammainc);
  p[0] = std::exp(-rate);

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

  if (zt) {
    // 1 - p[0], but accurate when the rate is tiny and p[0] rounds to 1.
    const double denominator = -std::expm1(-rate);
    for (int i = 1; i <= k; ++i) {
      p[i] /= denominator;
    }
    p[0] = 0.0;
  }
  return p;
}

// One draw from the zero-truncated Poisson distribution, by one of two rejection
// methods. Shifted Poisson rejection accepts y = 1 + Pois(lambda) with probability
// 1 / y, so (1 - e^{-lambda}) / lambda overall. Rejecting zeros accepts with
// probability 1 - e^{-lambda}. The two are equal at lambda = 1.
double zt_poisson(double lambda) {
  double value;
  if (lambda < 1.0) {
    do {
      value = 1.0 + R::rpois(lambda);
    } while (value > 1.0 && R::unif_rand() * value > 1.0);
  } else {
    do {
      value = R::rpois(lambda);
    } while (value == 0.0);
  }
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

// Algorithm F1 for beta-prime tempering, without evaluating q. Since
// q(scale x) = E[exp(-scale x S)] with S ~ BetaPrime(rho, beta), accepting
// when E > scale x S (E ~ Exp(1)) and U <= (1 - e^{-x}) / (c min(x, 1))
// accepts x with probability q(scale x) (1 - e^{-x}) / (c min(x, 1)), as F1
// requires. The generic path would integrate numerically for each proposal.
NumericVector sample_beta_prime(int n, double alpha, const NumericVector& tp,
                                double c) {
  const double beta = parameter(tp, 0, "beta");
  const double rho = parameter(tp, 1, "rho");
  const double scale = beta_prime_scale(tp);
  NumericVector result(n);
  for (int i = 0; i < n; ++i) {
    double x;
    while (true) {
      x = std::pow(R::unif_rand(), 1.0 / (1.0 - alpha)) *
        std::pow(R::unif_rand(), -1.0 / alpha);
      if (R::unif_rand() * c * std::min(x, 1.0) > -std::expm1(-x)) {
        continue;
      }
      const double s = R::rgamma(rho, 1.0) / R::rgamma(beta, 1.0);
      if (R::exp_rand() > scale * x * s) {
        break;
      }
    }
    result[i] = x;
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
  if (tf == "beta-prime-tempering") {
    return sample_beta_prime(n, alpha, tp, c);
  }
  if (tf == "Pareto-tempering") {
    // Pareto tempering is beta-prime tempering with rho = 1.
    return sample_beta_prime(
      n, alpha, NumericVector::create(parameter(tp, 0, "beta"), 1.0), c);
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
  NumericVector p = probabilities(k, alpha, eta, tf, tp, zt,
                                  integrate_fn, gammainc);

  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (ISNAN(x[i])) {
      out[i] = x[i];  // NA stays NA, and NaN stays NaN
    } else if (!R_finite(x[i]) || x[i] < 0.0) {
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
  NumericVector p = probabilities(k, alpha, eta, tf, tp, zt,
                                  integrate_fn, gammainc);

  for (int i = 1; i <= k; ++i) {
    p[i] += p[i - 1];
  }
  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (ISNAN(x[i])) {
      out[i] = x[i];
    } else if (x[i] < 0.0 || (zt && x[i] < 1.0)) {
      out[i] = 0.0;
    } else if (!R_finite(x[i])) {
      out[i] = 1.0;  // x is +Inf here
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

// One zero-truncated Poisson draw for each lambda. Backs rztp().
// [[Rcpp::export]]
NumericVector zt_poisson_cpp(NumericVector lambda) {
  NumericVector out(lambda.size());
  for (R_xlen_t i = 0; i < lambda.size(); ++i) {
    out[i] = zt_poisson(lambda[i]);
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
  NumericVector p = probabilities(k, pv[0], pv[1], tf, tp, zt,
                                  integrate_fn, gammainc);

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
