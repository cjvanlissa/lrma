#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
using namespace Rcpp;

inline double soft(double x, double l) { return x > l ? x-l : (x < -l ? x+l : 0.0); }

struct TauResult { double t; double f; };

inline double tau_fun(const std::vector<double>& r, const NumericVector& vi, double t) {
  double out=0.0;
  for (int i=0;i<vi.size();++i) {
    double v=vi[i]+t;
    out += std::log(v) + r[i]*r[i]/v;
  }
  return 0.5*out;
}
inline double tau_grad(const std::vector<double>& r, const NumericVector& vi, double t) {
  double out=0.0;
  for (int i=0;i<vi.size();++i) {
    double v=vi[i]+t;
    out += (v-r[i]*r[i])/(v*v);
  }
  return 0.5*out;
}
// Find stationary points by bracketing derivative sign changes on a
// logarithmically spaced grid. Compare all detected candidates and boundaries.
// This is a numerical search, not a proof of global optimality.
TauResult optimize_tau(const std::vector<double>& r, const NumericVector& vi,
                       double upper, int grid_size=128) {
  TauResult best{0.0, tau_fun(r,vi,0.0)};
  auto consider = [&](double t) {
    double f=tau_fun(r,vi,t);
    if (f < best.f) best={t,f};
  };
  consider(upper);
  double minv=*std::min_element(vi.begin(),vi.end());
  double previous=0.0, gp=tau_grad(r,vi,0.0);
  for (int k=1;k<=grid_size;++k) {
    double fraction=static_cast<double>(k)/grid_size;
    double current=minv*std::expm1(fraction*std::log1p(upper/minv));
    if (k==grid_size) current=upper;
    double gc=tau_grad(r,vi,current);
    if (gc==0.0) consider(current);
    if ((gp<0.0 && gc>0.0) || (gp>0.0 && gc<0.0)) {
      double a=previous,b=current,ga=gp;
      for (int j=0;j<65;++j) {
        double mid=a+0.5*(b-a);
        if (mid==a || mid==b) break;
        double gm=tau_grad(r,vi,mid);
        if ((ga<0.0 && gm<=0.0) || (ga>0.0 && gm>=0.0)) {
          a=mid; ga=gm;
        } else b=mid;
      }
      consider(a+0.5*(b-a));
    }
    previous=current; gp=gc;
  }
  return best;
}

// [[Rcpp::export]]
Rcpp::List optimize_tau_cpp(
    Rcpp::NumericVector r,
    Rcpp::NumericVector vi,
    double upper,
    int grid_size = 128
) {

  if (r.size() != vi.size()) {
    Rcpp::stop("r and vi must have equal lengths.");
  }

  if (r.size() == 0) {
    Rcpp::stop("r and vi must not be empty.");
  }

  if (!std::isfinite(upper) || upper <= 0.0) {
    Rcpp::stop("upper must be finite and positive.");
  }

  if (grid_size < 2) {
    Rcpp::stop("grid_size must be at least 2.");
  }

  for (R_xlen_t i = 0; i < r.size(); ++i) {
    if (!std::isfinite(r[i]) ||
        !std::isfinite(vi[i]) ||
        vi[i] <= 0.0) {
      Rcpp::stop("Invalid residuals or sampling variances.");
    }
  }

  std::vector<double> residuals(r.begin(), r.end());

  TauResult result = optimize_tau(
    residuals,
    vi,
    upper,
    grid_size
  );

  return Rcpp::List::create(
    Rcpp::Named("par") = Rcpp::NumericVector::create(result.t),
    Rcpp::Named("value") = result.f,
    Rcpp::Named("convergence") = 0L
  );
}

// [[Rcpp::export]]
List lrma_path_cpp(const NumericMatrix& X, const NumericVector& y,
                   const NumericVector& vi, const NumericVector& lambda,
                   NumericVector beta_start, double tau2_start,
                   bool intercept=true, int maxit=200, double tol=1e-7,
                   int cd_maxit=10000, double cd_tol=1e-8,
                   double tau2_upper=100.0, int tau_grid=128) {
  const int n=X.nrow(), q=X.ncol(), K=lambda.size();
  if (n<2 || q<1 || K<1 || y.size()!=n || vi.size()!=n || beta_start.size()!=q)
    stop("Invalid dimensions or empty path.");
  if (maxit<1 || cd_maxit<1 || tau_grid<8 || !(tol>0) || !(cd_tol>0) ||
      !std::isfinite(tol) || !std::isfinite(cd_tol) ||
      !std::isfinite(tau2_start) || tau2_start<0 ||
      !std::isfinite(tau2_upper) || tau2_upper<=0 || tau2_start>tau2_upper)
    stop("Invalid optimization controls or starting values.");
  for (int i=0;i<n;++i) {
    if (!std::isfinite(y[i]) || !std::isfinite(vi[i]) || vi[i]<=0)
      stop("Invalid outcomes or sampling variances.");
  }
  for (int j=0;j<q;++j) {
    if (!std::isfinite(beta_start[j])) stop("Invalid beta_start.");
    for (int i=0;i<n;++i) if (!std::isfinite(X(i,j))) stop("Nonfinite X.");
  }
  for (int k=0;k<K;++k) if (!std::isfinite(lambda[k]) || lambda[k]<0 ||
      (k>0 && lambda[k]>lambda[k-1])) stop("lambda must be nonnegative and decreasing.");

  NumericMatrix coefficients(q,K);
  NumericVector tau2(K), objective(K);
  IntegerVector iterations(K), cd_iterations(K);
  LogicalVector converged(K), cd_converged(K);
  IntegerVector kkt_scans(K), active_size(K);
  NumericVector kkt_violation(K);
  std::vector<double> beta(q), r(n), w(n), z(q);
  std::copy(beta_start.begin(),beta_start.end(),beta.begin());
  double t=tau2_start;
  for (int k=0;k<K;++k) {
    bool outer_ok=false, inner_ok=false;
    int last_cd=0, outer_count=0;
    for (int it=0;it<maxit;++it) {
      outer_count=it+1;
      std::vector<double> old_beta=beta;
      double old_t=t;
      for (int i=0;i<n;++i) w[i]=1.0/(vi[i]+t);
      for (int j=0;j<q;++j) {
        double norm=0.0;
        for (int i=0;i<n;++i) norm+=w[i]*X(i,j)*X(i,j);
        z[j]=norm;
      }
      if (intercept && z[0]<=0) stop("Intercept column has zero norm.");
      for (int i=0;i<n;++i) r[i]=y[i];
      for (int j=0;j<q;++j) if (beta[j]!=0) {
        for (int i=0;i<n;++i) r[i]-=X(i,j)*beta[j];
      }
      // Active set is rebuilt from the warm-start nonzero coefficients.
      // An intercept is always updated, irrespective of active membership.
      std::vector<unsigned char> active(q, 0);
      for (int j=0;j<q;++j)
        if (beta[j]!=0.0 || (intercept && j==0)) active[j]=1;
      inner_ok=false;
      last_cd=0;
      int scans=0;
      double final_violation=std::numeric_limits<double>::infinity();
      // Each cycle consists of restricted coordinate sweeps followed by a
      // global KKT check. No inactive predictor is screened permanently.
      while (last_cd < cd_maxit) {
        bool restricted_stable=false;
        while (last_cd < cd_maxit) {
          ++last_cd;
          double maxdelta=0.0, maxold=0.0;
          for (int j=0;j<q;++j) {
            if (!active[j]) continue;
            const double bj=beta[j];
            maxold=std::max(maxold,std::abs(bj));
            if (z[j]<=0.0) {
              beta[j]=0.0;
            } else {
              double rho=z[j]*bj;
              for (int i=0;i<n;++i) rho+=w[i]*X(i,j)*r[i];
              beta[j]=(intercept && j==0) ? rho/z[j] : soft(rho,lambda[k])/z[j];
            }
            const double delta=bj-beta[j];
            maxdelta=std::max(maxdelta,std::abs(delta));
            if (delta!=0.0)
              for (int i=0;i<n;++i) r[i]+=X(i,j)*delta;
          }
          if (maxdelta <= cd_tol*(1.0+maxold)) {
            restricted_stable=true;
            break;
          }
          if ((last_cd&127)==0) Rcpp::checkUserInterrupt();
        }
        // Verify KKT for EVERY column. For nonzero penalized coefficients,
        // rho = lambda*sign(beta); for zero coefficients, |rho| <= lambda.
        // The intercept requires rho=0. Zero-norm columns are harmless.
        ++scans;
        final_violation=0.0;
        bool expanded=false;
        const double kkt_tolerance=cd_tol*(1.0+lambda[k]);
        for (int j=0;j<q;++j) {
          if (z[j]<=0.0) continue;
          double rho=0.0;
          for (int i=0;i<n;++i) rho+=w[i]*X(i,j)*r[i];
          double violation;
          if (intercept && j==0) {
            violation=std::abs(rho);
          } else if (beta[j]!=0.0) {
            violation=std::abs(rho-lambda[k]*(beta[j]>0.0 ? 1.0 : -1.0));
          } else {
            violation=std::max(0.0,std::abs(rho)-lambda[k]);
          }
          final_violation=std::max(final_violation,violation);
          if (!active[j] && violation>kkt_tolerance) {
            active[j]=1;
            expanded=true;
          }
        }
        if (restricted_stable && !expanded &&
            final_violation<=kkt_tolerance) {
          inner_ok=true;
          break;
        }
        // Continue sweeps if KKT fails, even when no new columns enter.
        Rcpp::checkUserInterrupt();
      }
      // Diagnostics for the last beta update at this lambda.
      if (it==0) { kkt_scans[k]=0; }
      kkt_scans[k]+=scans;
      kkt_violation[k]=final_violation;
      int nonzero=0;
      for (int j=(intercept ? 1 : 0);j<q;++j)
        if (beta[j]!=0.0) ++nonzero;
      active_size[k]=nonzero;
      TauResult opt=optimize_tau(r,vi,tau2_upper,tau_grid);
      t=opt.t;
      double change=std::abs(t-old_t), oldmax=std::abs(old_t);
      for (int j=0;j<q;++j) {
        change=std::max(change,std::abs(beta[j]-old_beta[j]));
        oldmax=std::max(oldmax,std::abs(old_beta[j]));
      }
      if (inner_ok && change < tol*(1.0+oldmax)) {outer_ok=true;break;}
      if ((it&15)==0) Rcpp::checkUserInterrupt();
    }
    // Residuals correspond to the final beta; tau_fun uses final tau2.
    double penalty=0;
    for (int j=0;j<q;++j) {
      coefficients(j,k)=beta[j];
      if (!(intercept && j==0)) penalty+=std::abs(beta[j]);
    }
    tau2[k]=t;
    objective[k]=tau_fun(r,vi,t)+lambda[k]*penalty;
    iterations[k]=outer_count;
    cd_iterations[k]=last_cd;
    converged[k]=outer_ok;
    cd_converged[k]=inner_ok;
    Rcpp::checkUserInterrupt();
  }
  return List::create(_["coef_std"]=coefficients, _["tau2"]=tau2,
    _["objective"]=objective, _["iterations"]=iterations,
    _["cd_iterations"]=cd_iterations, _["converged"]=converged,
    _["cd_converged"]=cd_converged,
    _["kkt_scans"]=kkt_scans, _["kkt_violation"]=kkt_violation,
    _["active_size"]=active_size);
}
