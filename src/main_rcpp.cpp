#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
List prepare_counts(NumericMatrix y) {
  const int n = y.nrow(), d = y.ncol();
  NumericMatrix tail(n, d);
  NumericVector constant(n);
  for (int i = 0; i < n; ++i) {
    double total = 0, factorial = 0;
    for (int j = d - 1; j >= 0; --j) {
      total += y(i,j);
      tail(i,j) = total;
      factorial += R::lgammafn(y(i,j) + 1);
    }
    constant[i] = R::lgammafn(total + 1) - factorial;
  }
  return List::create(_["tail"] = tail, _["constant"] = constant);
}

// [[Rcpp::export]]
List histogramRS(NumericMatrix y, NumericMatrix tail, NumericMatrix omega) {
  const int n = y.nrow(), d = y.ncol(), G = omega.ncol();
  if (tail.nrow() != n || tail.ncol() != d || omega.nrow() != n)
    stop("Incompatible count and responsibility dimensions.");
  IntegerVector my(d), mt(d);
  for (int j = 0; j < d; ++j)
    for (int i = 0; i < n; ++i) {
      my[j] = std::max(my[j], static_cast<int>(y(i,j)));
      mt[j] = std::max(mt[j], static_cast<int>(tail(i,j)));
    }
  List R(G), S(G);
  for (int g = 0; g < G; ++g) {
    List rg(d-1), sg(d);
    for (int j = 0; j < d; ++j) {
      NumericVector hist(mt[j]+1), result(mt[j]);
      for (int i = 0; i < n; ++i) hist[static_cast<int>(tail(i,j))] += omega(i,g);
      double acc = 0;
      for (int k = mt[j]; k > 0; --k) { acc += hist[k]; result[k-1] = acc; }
      sg[j] = result;
      if (j < d-1) {
        NumericVector yh(my[j]+1), yr(my[j]);
        for (int i = 0; i < n; ++i) yh[static_cast<int>(y(i,j))] += omega(i,g);
        acc = 0;
        for (int k = my[j]; k > 0; --k) { acc += yh[k]; yr[k-1] = acc; }
        rg[j] = yr;
      }
    }
    R[g] = rg; S[g] = sg;
    checkUserInterrupt();
  }
  return List::create(_["R"] = R, _["S"] = S);
}

// [[Rcpp::export]]
NumericMatrix log_gdm_cached(NumericMatrix y, NumericMatrix tail,
                             NumericVector constant, NumericMatrix alpha, NumericMatrix beta) {
  const int n = y.nrow(), d = y.ncol(), G = alpha.nrow();
  if (d < 2 || alpha.ncol() != d-1 || beta.nrow() != G || beta.ncol() != d-1 ||
      tail.nrow() != n || tail.ncol() != d || constant.size() != n)
    stop("Incompatible density dimensions.");
  NumericMatrix out(n, G);
  for (int g = 0; g < G; ++g) {
    for (int i = 0; i < n; ++i) out(i,g) = constant[i];
    for (int j = 0; j < d-1; ++j) {
      const double a = alpha(g,j), b = beta(g,j);
      if (!R_finite(a) || !R_finite(b) || a <= 0 || b <= 0)
        stop("alpha and beta must be finite and positive.");
      const double c = R::lgammafn(a+b) - R::lgammafn(a) - R::lgammafn(b);
      for (int i = 0; i < n; ++i)
        out(i,g) += R::lgammafn(y(i,j)+a) + R::lgammafn(tail(i,j+1)+b)
          - R::lgammafn(tail(i,j)+a+b) + c;
    }
    checkUserInterrupt();
  }
  return out;
}

// [[Rcpp::export]]
List normalize_log_weights(NumericMatrix logf, NumericVector pi) {
  const int n = logf.nrow(), G = logf.ncol();
  if (pi.size() != G) stop("Invalid mixing weight length.");
  NumericMatrix omega(n, G);
  NumericVector logpi(G);
  for (int g = 0; g < G; ++g) {
    if (!R_finite(pi[g]) || pi[g] < 0) stop("Mixing weights must be finite and nonnegative.");
    logpi[g] = pi[g] > 0 ? std::log(pi[g]) : R_NegInf;
  }
  double loglik = 0;
  for (int i = 0; i < n; ++i) {
    double mx = R_NegInf;
    for (int g = 0; g < G; ++g) mx = std::max(mx, logf(i,g)+logpi[g]);
    if (!R_finite(mx)) stop("All component log probabilities are non-finite for an observation.");
    double total = 0;
    for (int g = 0; g < G; ++g) { omega(i,g) = std::exp(logf(i,g)+logpi[g]-mx); total += omega(i,g); }
    for (int g = 0; g < G; ++g) omega(i,g) /= total;
    loglik += mx + std::log(total);
  }
  return List::create(_["omega"] = omega, _["loglik"] = loglik);
}

// The final element records work; compatibility wrappers return the original pair.
NumericVector mm_block(double mu, double nu, double sumR, double sumS,
                       NumericVector r, NumericVector s1, NumericVector s2,
                       int maximum, int minimum, double eps) {
  const double floor = 1e-10;
  int count = 0;
  double shift = R_PosInf;
  while (count < maximum && (count < minimum || shift > eps)) {
    double A = 0, B = 0, C = 0;
    for (R_xlen_t k = 0; k < r.size(); ++k) A += mu / (mu+k*nu) * r[k];
    for (R_xlen_t k = 0; k < s2.size(); ++k) B += (1-mu) / (1-mu+k*nu) * s2[k];
    for (R_xlen_t k = 1; k < s1.size(); ++k) C += k / (1+k*nu) * s1[k];
    if (!(A+B > 0)) break; // No exposure: retain this block.
    double next_mu = std::max(floor, std::min(1-floor, A/(A+B)));
    double next_nu = C > 0 ? std::max(floor, (sumR+sumS-A-B)/C) : nu;
    if (!R_finite(next_mu) || !R_finite(next_nu)) break;
    shift = std::max(std::abs(next_mu-mu)/std::max(mu,floor), std::abs(next_nu-nu)/std::max(nu,floor));
    mu = next_mu; nu = next_nu; ++count;
    if (count % 256 == 0) checkUserInterrupt();
  }
  return NumericVector::create(mu, nu, count);
}

// [[Rcpp::export]]
NumericVector rcpp_update(double mu_gj, double nu_gj, double sumR, double sumS,
                          NumericVector R, NumericVector S1, NumericVector S2,
                          NumericVector l1, NumericVector l2, NumericVector l3,
                          int max_iters, int min_iters, double eps) {
  if (l1.size() != R.size() || l2.size() != S2.size() || l3.size() != S1.size()) stop("Incompatible threshold lengths.");
  NumericVector v = mm_block(mu_gj, nu_gj, sumR, sumS, R, S1, S2, max_iters, min_iters, eps);
  return NumericVector::create(v[0],v[1]);
}

// [[Rcpp::export]]
List MinorMax(IntegerVector max_col_revcumcount, IntegerVector max_col_count,
              NumericMatrix mu, NumericMatrix nu, NumericMatrix omega, List R, List S,
              int min_iters, int max_iters, double eps) {
  const int G = mu.nrow(), taxa = mu.ncol();
  NumericMatrix out_mu = clone(mu), out_nu = clone(nu), iterations(G,taxa);
  for (int g = 0; g < G; ++g) {
    List rg = R[g], sg = S[g];
    for (int j = 0; j < taxa; ++j) {
      NumericVector r = rg[j], s1 = sg[j], s2 = sg[j+1];
      NumericVector v = mm_block(mu(g,j),nu(g,j),sum(r),sum(s2),r,s1,s2,max_iters,min_iters,eps);
      out_mu(g,j) = v[0]; out_nu(g,j) = v[1]; iterations(g,j) = v[2];
    }
  }
  return List::create(_["mu_gj"] = out_mu, _["nu_gj"] = out_nu, _["iterations"] = iterations);
}

// Legacy helper retained for callers using explicit indicator matrices.
// [[Rcpp::export]]
List updateRS(int G, int taxa, NumericMatrix omega, List s, List r) {
  List S(G), R(G);
  for (int g=0; g<G; ++g) {
    List sg(taxa+1), rg(taxa);
    for (int j=0; j<=taxa; ++j) {
      NumericMatrix sm = as<NumericMatrix>(s[j]);
      NumericVector sv(sm.ncol());
      for (int l=0; l<sm.ncol(); ++l) sv[l] = sum(omega(_,g)*sm(_,l));
      sg[j]=sv;
      if (j<taxa) {
        NumericMatrix rm = as<NumericMatrix>(r[j]);
        NumericVector rv(rm.ncol());
        for (int l=0; l<rm.ncol(); ++l) rv[l] = sum(omega(_,g)*rm(_,l));
        rg[j]=rv;
      }
    }
    S[g]=sg; R[g]=rg;
  }
  return List::create(_["R"]=R,_["S"]=S);
}
