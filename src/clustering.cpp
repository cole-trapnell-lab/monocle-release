#include <Rcpp.h>
using namespace Rcpp;

// Compute jaccard coefficient between nearest-neighbor sets
//
// Keep one row per input neighbor, including pairs with zero overlap.
// Assisted-by: OpenAI Codex (zero-overlap weights and normalization guard).
// The original method described in the phenograph paper is used to calculate the weight. 
//
// Author: Chen Hao, Date: 25/09/2015; updated by Xiaojie Qiu Nov. 12, 2017

NumericMatrix jaccard_coeff_cpp(NumericMatrix idx, bool weight) {
  int nrow = idx.nrow(), ncol = idx.ncol(), r = 0;
  NumericMatrix weights(nrow*ncol, 3);
  
  for(int i = 0; i < nrow; i ++) {
    for(int j = 0; j < ncol; j ++) {
      int k = idx(i,j) - 1;
      
      weights(r, 0) = i + 1;
      weights(r, 1) = k + 1;
      weights(r, 2) = 1;
      
      if(weight == TRUE) {
        
        NumericVector nodei = idx(i, _);
        NumericVector nodej = idx(k, _);
        
        int u = intersect(nodei, nodej).size();  // count intersection number
        int v = 2 * ncol - u;  // count union number
        
        weights(r, 2) = static_cast<double>(u) / v;
      }
      
      r ++;
      
    }
  }
  
  if (weight && r > 0) {
    const double max_weight = max(weights(_, 2));
    if (max_weight > 0) {
      weights(_, 2) = weights(_, 2) / max_weight;
    }
  }
  
  return weights;
}

// [[Rcpp::export]]
NumericMatrix jaccard_coeff(SEXP R_idx, SEXP R_weight) {
  NumericMatrix idx(R_idx);
  bool weight = as<bool>(R_weight);
  
  return jaccard_coeff_cpp(idx, weight);
}

/***
 edges$C = jaccard_dist
 edges = subset(edges, C != 0)
 edges$C = edges$C/max(edges$C)
 */