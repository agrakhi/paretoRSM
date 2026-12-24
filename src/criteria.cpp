// HEC and HSC of a design from its information matrix (Section 3.2 of the paper).
// C: Z'Z for the centered model matrix scaled by the ideal lengths.
// sets: list over r of integer matrices (1-based column indices), one candidate set F per row.
// Returns c(HEC, HSC): means over r of the 95th percentiles (R quantile type 7) of tau_F and delta_F.
#include <RcppArmadillo.h>
#include <algorithm>
#include <limits>

static double quantile7(std::vector<double> x, double p) {
  std::sort(x.begin(), x.end());
  double h = (x.size() - 1) * p;
  size_t lo = (size_t) std::floor(h), hi = (size_t) std::ceil(h);
  if (std::isinf(x[hi]) || std::isinf(x[lo])) return std::numeric_limits<double>::infinity();
  return x[lo] + (h - lo) * (x[hi] - x[lo]);
}

// [[Rcpp::export]]
Rcpp::NumericVector criteria_cpp(const arma::mat& C, const Rcpp::List& sets, double pctl) {
  int R = sets.size(), m = C.n_rows;
  double ec = 0, sc = 0;
  for (int r = 0; r < R; ++r) {
    Rcpp::IntegerMatrix S = sets[r];
    int ns = S.nrow(), p = S.ncol();
    std::vector<double> tau(ns), delta(ns);
    for (int i = 0; i < ns; ++i) {
      arma::uvec f(p);
      std::vector<bool> in(m, false);
      for (int k = 0; k < p; ++k) { f(k) = S(i, k) - 1; in[f(k)] = true; }
      arma::uvec rest(m - p);
      for (int j = 0, c = 0; j < m; ++j) if (!in[j]) rest(c++) = j;
      arma::mat Cff = C.submat(f, f);
      arma::vec ev = arma::eig_sym(Cff);                 // ascending
      tau[i] = std::max(1.0 - ev(0), ev(p - 1) - 1.0);
      if (ev(0) < 1e-8) { delta[i] = std::numeric_limits<double>::infinity(); continue; }
      arma::vec v = arma::solve(Cff, arma::ones<arma::vec>(p), arma::solve_opts::likely_sympd);
      delta[i] = arma::abs(C.submat(rest, f) * v).max();
    }
    ec += quantile7(tau, pctl);
    sc += quantile7(delta, pctl);
  }
  return Rcpp::NumericVector::create(Rcpp::Named("HEC") = ec / R, Rcpp::Named("HSC") = sc / R);
}
