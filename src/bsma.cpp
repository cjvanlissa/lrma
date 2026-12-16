#include <RcppArmadillo.h>
#include <algorithm>
#include <functional>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List subset_wls_cpp(const arma::mat& X, const arma::vec& y,
                         const arma::vec& w, int s, bool intercept,
                         const arma::vec& start, double max_nodes=1000000) {
  int p = X.n_cols;
  if(s<0 || s>p || y.n_elem!=X.n_rows || w.n_elem!=X.n_rows ||
     start.n_elem!=X.n_cols || !X.is_finite() || !y.is_finite() ||
     !w.is_finite() || arma::any(w<=0) || !start.is_finite() ||
     !std::isfinite(max_nodes) || max_nodes<1) Rcpp::stop("Invalid inputs");
  arma::vec sw=arma::sqrt(w), yc=y;
  arma::rowvec xm(p,arma::fill::zeros);
  double ym=0;
  arma::mat A=X;
  if(intercept){ xm=w.t()*X/arma::sum(w); ym=arma::dot(w,y)/arma::sum(w);
    A.each_row()-=xm; yc-=ym; }
  A.each_col()%=sw; yc%=sw;
  arma::vec best(p,arma::fill::zeros);
  double ub=arma::dot(yc,yc)/2, nodes=0;
  bool complete=true;
  typedef std::vector<int> Id;
  auto fit=[&](const Id& ids, arma::vec& b){
    b.zeros(p);
    if(ids.empty()) return arma::dot(yc,yc)/2;
    arma::uvec ix(ids.size()); for(size_t j=0;j<ids.size();++j) ix[j]=ids[j];
    arma::mat D=A.cols(ix);
    arma::vec c=arma::pinv(D)*yc;
    b.elem(ix)=c;
    arma::vec r=yc-D*c;
    return arma::dot(r,r)/2;
  };
  auto improve=[&](const Id& ids){ arma::vec b; double v=fit(ids,b);
    if(v<ub){ub=v;best=b;} };
  Id order(p); for(int j=0;j<p;++j) order[j]=j;
  arma::vec score=arma::abs(A.t()*yc);
  std::stable_sort(order.begin(),order.end(),[&](int a,int b){return score[a]>score[b];});
  Id seed=order; std::stable_sort(seed.begin(),seed.end(),[&](int a,int b){return std::abs(start[a])>std::abs(start[b]);});
  seed.resize(s); improve(seed);
  // Discrete first-order warm start (paper Algorithm 1), then polish.
  if(p>0 && s>0){ double L=std::pow(arma::norm(A,2),2);
    if(L>0){ arma::vec b=best;
      for(int it=0;it<100;++it){ arma::vec c=b+A.t()*(yc-A*b)/L;
        arma::uvec ix=arma::sort_index(arma::abs(c),"descend");
        Id active; arma::vec next(p,arma::fill::zeros);
        for(int j=0;j<s;++j){next[ix[j]]=c[ix[j]];active.push_back(ix[j]);}
        improve(active); double change=arma::norm(next-b,2); b=next;
        if(change<1e-8*(1+arma::norm(b,2))) break;
      }
    }
  }
  // Branch on inclusion/exclusion. Relaxation permits every undecided column.
  Id chosen;
  std::function<void(int)> search=[&](int pos){
    if(nodes>=max_nodes){complete=false;return;}
    ++nodes; if(static_cast<long long>(nodes)%256==0) Rcpp::checkUserInterrupt();
    if((int)chosen.size()==s || pos==p){improve(chosen);return;}
    Id allowed=chosen; allowed.insert(allowed.end(),order.begin()+pos,order.end());
    if((int)allowed.size()<=s){improve(allowed);return;}
    arma::vec b; double lb=fit(allowed,b);
    // Conservative numerical slack for the least-squares relaxation.
    if(lb>ub+1e-10*(1+std::abs(ub))) return;
    chosen.push_back(order[pos]); search(pos+1); chosen.pop_back();
    if(complete) search(pos+1);
  };
  search(0);
  return Rcpp::List::create(Rcpp::Named("beta")=best,
    Rcpp::Named("intercept")=intercept ? ym-arma::as_scalar(xm*best):0.0,
    Rcpp::Named("objective")=ub,Rcpp::Named("nodes")=nodes,
    Rcpp::Named("complete")=complete);
}
