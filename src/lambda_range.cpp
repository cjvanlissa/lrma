#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace Rcpp;


// ------------------------------------------------------------
// REML negative log-likelihood for intercept-only model
// ------------------------------------------------------------

inline double neg_reml_null(
    double tau2,
    const NumericVector& y,
    const NumericVector& vi,
    bool intercept
) {

  const int n = y.size();

  double sum_w = 0.0;
  double sum_wy = 0.0;
  double logdet = 0.0;

  for (int i = 0; i < n; ++i) {

    const double V = vi[i] + tau2;
    const double w = 1.0 / V;

    sum_w += w;
    sum_wy += w * y[i];
    logdet += std::log(V);
  }

  const double beta0 = intercept ? sum_wy / sum_w : 0.0;

  double quad = 0.0;

  for (int i = 0; i < n; ++i) {

    const double r = y[i] - beta0;

    quad += r * r / (vi[i] + tau2);
  }

  const double adjustment = intercept ? std::log(sum_w) : 0.0;

  return 0.5 * (logdet + adjustment + quad);
}


// ------------------------------------------------------------
// Golden-section minimization on [lower, upper]
// ------------------------------------------------------------

double golden_section(
    const NumericVector& y,
    const NumericVector& vi,
    bool intercept,
    double lower,
    double upper,
    double tol = 1e-10,
    int maxit = 1000
) {

  const double phi = (std::sqrt(5.0) - 1.0) / 2.0;

  double a = lower;
  double b = upper;

  double c = b - phi * (b - a);
  double d = a + phi * (b - a);

  double fc = neg_reml_null(c, y, vi, intercept);
  double fd = neg_reml_null(d, y, vi, intercept);

  for (int iter = 0; iter < maxit; ++iter) {

    if (std::abs(b - a) <
      tol * (1.0 + std::abs(a) + std::abs(b))) {
      break;
    }

    if (fc < fd) {

      b = d;
      d = c;
      fd = fc;

      c = b - phi * (b - a);
      fc = neg_reml_null(c, y, vi, intercept);

    } else {

      a = c;
      c = d;
      fc = fd;

      d = a + phi * (b - a);
      fd = neg_reml_null(d, y, vi, intercept);
    }
  }

  double tau2_hat = 0.5 * (a + b);

  // Explicitly check the boundary tau2 = 0
  if (neg_reml_null(0.0, y, vi, intercept) <=
      neg_reml_null(tau2_hat, y, vi, intercept)) {
    tau2_hat = 0.0;
  }

  return tau2_hat;
}

//' Data-derived Lambda Sequence
//'
//' Generate a Lambda Sequence for LASSO Meta-Regression.
//' @param x Moderator matrix.
//' @param y Vector of observed effect sizes.
//' @param vi Vector of sampling variances.
//' @param standardize Whether or not to standardize moderators.
//' @param intercept Whether or not to include an unpenalized intercept.
//' @param lambda_min_ratio Minimum penalty relative to lambda.max.
//' @param lambda_max_ratio Multiplier for the maximum penalty.
//' of lambda should shrink all coefficients to zero, but sometimes, it does not
//' do so. Increasing the maximum value of lambda slightly (10% by default)
//' results in all parameters being shrunk to zero in most cases.
//' @param nlambda Number of lambda values to return.
//' @param tau2 Optional: fixed between-study variance.
//' @return Numeric vector of lambda values.
//' @export
// [[Rcpp::export]]
NumericVector lambda_range(
     const NumericMatrix& x,
     const NumericVector& y,
     const NumericVector& vi,
     bool standardize = true,
     bool intercept = true,
     Nullable<double> lambda_min_ratio = R_NilValue,
     double lambda_max_ratio = 1.1,
     int nlambda = 100,
     Nullable<double> tau2 = R_NilValue
 ) {

   const int nobs = y.size();
   const int nvars = x.ncol();

   // ----------------------------------------------------------
   // 1. Input validation
   // ----------------------------------------------------------

   if (x.nrow() != nobs || vi.size() != nobs) {
     stop("Incompatible dimensions of x, y, and vi.");
   }

   if (nvars < 1) {
     stop("At least one moderator is required.");
   }

   if (nobs < 2) {
     stop("At least two observations are required.");
   }

   if (nlambda < 2) {
     stop("'nlambda' must be at least 2.");
   }

   if (!std::isfinite(lambda_max_ratio) ||
       lambda_max_ratio <= 0.0) {
     stop("'lambda.max.ratio' must be positive and finite.");
   }

   for (int i = 0; i < nobs; ++i) {

     if (!std::isfinite(y[i]) ||
         !std::isfinite(vi[i]) ||
         vi[i] <= 0.0) {
       stop("y must be finite and vi must be positive and finite.");
     }
   }

   for (int j = 0; j < nvars; ++j) {
     for (int i = 0; i < nobs; ++i) {

       if (!std::isfinite(x(i, j))) {
         stop("x must contain only finite values.");
       }
     }
   }

   // ----------------------------------------------------------
   // 2. Lambda minimum ratio
   // ----------------------------------------------------------

   double min_ratio;

   if (lambda_min_ratio.isNotNull()) {
     min_ratio = as<double>(lambda_min_ratio);
   } else {
     min_ratio = (nobs > nvars) ? 0.0001 : 0.01;
   }

   if (!std::isfinite(min_ratio) ||
       min_ratio <= 0.0 ||
       min_ratio >= 1.0) {
     stop("'lambda.min.ratio' must be between 0 and 1.");
   }

   // ----------------------------------------------------------
   // 3. Standardize moderators
   //
   // R's scale() / sd() convention:
   // sample SD with denominator n - 1
   // ----------------------------------------------------------

   NumericMatrix xs(nobs, nvars);

   for (int j = 0; j < nvars; ++j) {

     double center = 0.0;
     double scale = 1.0;

     if (standardize) {

       for (int i = 0; i < nobs; ++i) {
         center += x(i, j);
       }

       center /= nobs;

       double ss = 0.0;

       for (int i = 0; i < nobs; ++i) {
         const double d = x(i, j) - center;
         ss += d * d;
       }

       scale = std::sqrt(ss / (nobs - 1.0));

       if (!std::isfinite(scale) || scale <= 0.0) {
         stop("Moderators must have nonzero standard deviations.");
       }
     }

     for (int i = 0; i < nobs; ++i) {
       xs(i, j) = (x(i, j) - center) / scale;
     }
   }

   // ----------------------------------------------------------
   // 4. Estimate tau2 under the null model using REML
   // ----------------------------------------------------------

   double tau2_hat;

   if (tau2.isNotNull()) {

     tau2_hat = as<double>(tau2);

   } else {

     double mean_y = 0.0;
     double mean_vi = 0.0;

     for (int i = 0; i < nobs; ++i) {
       mean_y += y[i];
       mean_vi += vi[i];
     }

     mean_y /= nobs;
     mean_vi /= nobs;

     double ss_y = 0.0;

     for (int i = 0; i < nobs; ++i) {
       const double d = y[i] - mean_y;
       ss_y += d * d;
     }

     const double var_y = ss_y / (nobs - 1.0);

     const double upper =
       std::max({var_y, mean_vi, 1e-4}) * 100.0;

     tau2_hat = golden_section(
       y,
       vi,
       intercept,
       0.0,
       upper
     );
   }

   if (!std::isfinite(tau2_hat) || tau2_hat < 0.0) {
     stop("'tau2' must be nonnegative and finite.");
   }

   // ----------------------------------------------------------
   // 5. Compute inverse-variance weights
   // ----------------------------------------------------------

   NumericVector w(nobs);

   double sum_w = 0.0;
   double sum_wy = 0.0;

   for (int i = 0; i < nobs; ++i) {

     w[i] = 1.0 / (vi[i] + tau2_hat);

     sum_w += w[i];
     sum_wy += w[i] * y[i];
   }

   // ----------------------------------------------------------
   // 6. Unpenalized intercept
   // ----------------------------------------------------------

   const double beta0 =
     intercept ? sum_wy / sum_w : 0.0;

   // ----------------------------------------------------------
   // 7. KKT scores for moderator coefficients
   // ----------------------------------------------------------

   double lambda_max = 0.0;

   for (int j = 0; j < nvars; ++j) {

     double score = 0.0;

     for (int i = 0; i < nobs; ++i) {

       const double residual = y[i] - beta0;

       score += xs(i, j) * w[i] * residual;
     }

     lambda_max = std::max(
       lambda_max,
       std::abs(score)
     );
   }

   // ----------------------------------------------------------
   // 8. Lambda range
   // ----------------------------------------------------------

   const double lambda_min = lambda_max * min_ratio;

   lambda_max *= lambda_max_ratio;

   NumericVector lambda(nlambda);

   if (lambda_max > 0.0) {

     const double log_max = std::log(lambda_max);
     const double log_min = std::log(lambda_min);

     for (int j = 0; j < nlambda; ++j) {

       const double t =
         static_cast<double>(j) / (nlambda - 1.0);

       lambda[j] = std::exp(
         log_max + t * (log_min - log_max)
       );
     }

   } else {

     std::fill(lambda.begin(), lambda.end(), 0.0);
   }

   return lambda;
 }
