#include <Rcpp.h>
using namespace Rcpp;
using namespace std;
// [[Rcpp::export]]
NumericVector rcpp_update(double mu_gj, double nu_gj, 
                          int sumR, int sumS, NumericVector R, NumericVector S1, NumericVector S2, 
                          NumericVector l1, NumericVector l2, NumericVector l3, 
                          int max_iters, int min_iters, double eps){
  double mu_gj_nxt, nu_gj_nxt;
  double A, B, C;
  double shift = R_PosInf;
  int count = 0;
  while((((shift > eps)&&(count < max_iters))||(count < min_iters))&&(mu_gj > eps)&&(nu_gj > eps)){
    A = sum((mu_gj / (mu_gj + ( l1 * nu_gj))) * R );
    B = sum( ((1 - mu_gj) / (1 - mu_gj +  l2 * nu_gj)) * S2);
    C =  sum((l3 / (1 + l3 * nu_gj)) * S1);
    mu_gj_nxt = A / (A + B);
    nu_gj_nxt = (sumR + sumS - A - B) / C;
    shift =  max(abs(mu_gj_nxt - mu_gj)/abs(mu_gj), abs(nu_gj_nxt - nu_gj)/abs(nu_gj));
    mu_gj = mu_gj_nxt;
    nu_gj = nu_gj_nxt;
    ++count;
  }
  NumericVector v = {mu_gj, nu_gj};
  return(v);
}

// [[Rcpp::export]]
List MinorMax(const IntegerVector max_col_revcumcount, const IntegerVector max_col_count,
              NumericMatrix mu, NumericMatrix nu, const NumericMatrix omega,
              List R, List S,
              int min_iters, int max_iters, double eps){

  const int G = mu.rows();
  const int taxa = mu.cols();
  NumericMatrix mu_gj = mu;
  NumericMatrix nu_gj = nu;


  for(int g = 0; g < G; ++g){
    List Rg = R[g];
    List Sg = S[g];
    for(int j = 0; j < taxa; ++j){
      IntegerVector L1 = seq(0, max_col_count[j] - 1);
      IntegerVector L2 = seq(0, max_col_revcumcount[j + 1] - 1);
      IntegerVector L3 = seq(0, max_col_revcumcount[j] - 1);
      NumericVector l1 = as<NumericVector>(L1);
      NumericVector l2 = as<NumericVector>(L2);
      NumericVector l3 = as<NumericVector>(L3);

      NumericVector v(2);
      NumericVector Rgj = Rg[j];
      NumericVector S1 = Sg[j];
      NumericVector S2 = Sg[j + 1];
      double sumR = sum(Rgj);
      double sumS = sum(S2);
      double mugj = mu_gj(g,j);
      double nugj = nu_gj(g,j);
      v = rcpp_update(mugj, nugj,
                      sumR = sumR, sumS = sumS, Rgj, S1, S2, 
                      l1 = l1, l2 = l2, l3 = l3, 
                      max_iters = max_iters,  min_iters = min_iters, eps = eps);

      mu_gj(g,j) = v[0];
      nu_gj(g,j) = v[1];
    }

  }

  List paras = List::create(Named("mu_gj") = mu_gj, Named("nu_gj") = nu_gj);
  return paras;
}

// [[Rcpp::export]]
List updateRS(const int G, const int taxa, const NumericMatrix omega, const List s, const List r){
  List S(G);
  List R(G);
  
  for(int g = 0; g < G; ++g){
    List S_elem(taxa + 1);
    List R_elem(taxa);
    for(int j = 0; j <= taxa; ++j){
      NumericMatrix ms = s[j];
      NumericVector vs (ms.cols());

      for(int l = 0; l < ms.cols(); ++l){
        vs[l] = (sum(omega(_,g) * ms(_,l)));
      }
      S_elem[j] = vs;
      
      if(j != taxa){
        NumericMatrix mr = r[j];
        NumericVector vr (mr.cols());
        for(int l = 0; l < mr.cols(); ++l){
          vr[l] = (sum(omega(_,g) * mr(_,l)));
        }
        R_elem[j] = vr;
      }

    }
    S[g] = S_elem;
    R[g] = R_elem;
  }
  
  List RS = List::create(Named("S") = S, Named("R") = R);
  return RS;
}