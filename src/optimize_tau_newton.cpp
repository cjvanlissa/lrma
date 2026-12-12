#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace Rcpp;

struct TauResult {
  double t;
  double f;
  bool converged;
  int iterations;
};

struct TauEval {
  double f;
  double g;
  double h;
};

inline TauEval tau_evaluate(
    const std::vector<double>& r,
    const NumericVector& vi,
    double t
) {
  double f = 0.0;
  double g = 0.0;
  double h = 0.0;

  for (size_t i = 0; i < r.size(); ++i) {
    const double V = vi[i] + t;
    const double invV = 1.0 / V;
    const double r2 = r[i] * r[i];

    f += std::log(V) + r2 * invV;

    g += invV - r2 * invV * invV;

    h += -invV * invV +
      2.0 * r2 * invV * invV * invV;
  }

  return {0.5 * f, 0.5 * g, 0.5 * h};
}

TauResult optimize_tau_newton(
    const std::vector<double>& r,
    const NumericVector& vi,
    double start,
    double upper,
    double tol = 1e-9,
    int maxit = 100
) {
  double t = std::max(0.0, std::min(start, upper));

  TauEval current = tau_evaluate(r, vi, t);

  for (int iter = 0; iter < maxit; ++iter) {

    // Projected-gradient stopping criterion
    if ((t <= 0.0 && current.g >= 0.0) ||
        (t >= upper && current.g <= 0.0) ||
        std::abs(current.g) < tol) {

      return {t, current.f, true, iter};
    }

    // Newton direction when curvature is positive
    double direction;

    if (current.h > 0.0 && std::isfinite(current.h)) {
      direction = -current.g / current.h;
    } else {
      direction = -current.g;
    }

    // Limit initial step to the feasible interval
    direction = std::max(-t, std::min(direction, upper - t));

    double alpha = 1.0;
    bool accepted = false;

    for (int ls = 0; ls < 40; ++ls) {

      const double candidate =
        std::max(0.0,
                 std::min(upper, t + alpha * direction));

      TauEval next = tau_evaluate(r, vi, candidate);

      // Armijo sufficient decrease
      if (next.f <= current.f +
          1e-4 * alpha * current.g * direction) {

        double change = std::abs(candidate - t);

        t = candidate;
        current = next;
        accepted = true;

        if (change < tol * (1.0 + std::abs(t))) {
          return {t, current.f, true, iter + 1};
        }

        break;
      }

      alpha *= 0.5;
    }

    if (!accepted) {
      return {t, current.f, false, iter + 1};
    }
  }

  return {t, current.f, false, maxit};
}

// [[Rcpp::export]]
Rcpp::List optimize_tau_newton_cpp(
    Rcpp::NumericVector r,
    Rcpp::NumericVector vi,
    double start,
    double upper,
    double tol = 1e-9,
    int maxit = 100
) {
  if (r.size() != vi.size() || r.size() == 0)
    Rcpp::stop("Invalid dimensions.");

  if (!std::isfinite(start) || start < 0.0 ||
      !std::isfinite(upper) || upper <= 0.0 ||
      !std::isfinite(tol) || tol <= 0.0 ||
      maxit < 1)
    Rcpp::stop("Invalid optimization parameters.");

  for (R_xlen_t i = 0; i < r.size(); ++i) {
    if (!std::isfinite(r[i]) ||
        !std::isfinite(vi[i]) || vi[i] <= 0.0)
        Rcpp::stop("Invalid residuals or sampling variances.");
  }

  std::vector<double> residuals(r.begin(), r.end());

  TauResult result = optimize_tau_newton(
    residuals, vi, start, upper, tol, maxit
  );

  return Rcpp::List::create(
    Rcpp::Named("par") =
      Rcpp::NumericVector::create(result.t),
      Rcpp::Named("value") = result.f,
      Rcpp::Named("convergence") =
        result.converged ? 0L : 1L,
        Rcpp::Named("iterations") = result.iterations
  );
}
