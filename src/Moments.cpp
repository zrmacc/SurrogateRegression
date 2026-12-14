// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// Residual cross-products at a new mean can be recovered from the design
// augmented by the starting residuals. Return NULL to use the original rows
// if a residual sum is small relative to the terms used to calculate it.
static bool reliable(double rss, const arma::vec& h, const arma::mat& gram) {
  const arma::vec mag = arma::abs(h);
  const double bound = arma::as_scalar(mag.t() * arma::abs(gram) * mag);
  return std::isfinite(rss) && rss >= 1e-5 * bound;
}

// [[Rcpp::export]]
SEXP cachedMoments(const arma::mat& paired, const arma::mat& sonly,
                   const arma::mat& tonly, const arma::vec& db, const arma::vec& da) {
  const arma::uword q = db.n_elem, r = da.n_elem, p = q + r;
  if (!q || !r || !paired.is_square() || paired.n_rows != p + 2 ||
      !sonly.is_square() || sonly.n_rows != r + 1 ||
      !tonly.is_square() || tonly.n_rows != q + 1)
    Rcpp::stop("Incompatible residual moment dimensions.");
  arma::mat B(p + 2, 2, arma::fill::zeros);
  B.col(0).head(q) = db;
  B.col(1).subvec(q, p - 1) = da;
  B(p,0) = B(p+1,1) = 1;
  arma::mat V = B.t() * paired * B;
  if (!V.is_finite() || V(0,1)*V(0,1) >= 0.99999 * V(0,0)*V(1,1) ||
      !reliable(V(0,0), B.col(0), paired) || !reliable(V(1,1), B.col(1), paired))
    return R_NilValue;
  V(1,0) = V(0,1);

  arma::vec h(q + 1, arma::fill::ones), k(r + 1, arma::fill::ones);
  h.head(q) = db;
  k.head(r) = da;
  const double tt = arma::as_scalar(h.t() * tonly * h);
  const double ss = arma::as_scalar(k.t() * sonly * k);
  if (!reliable(tt,h,tonly) || !reliable(ss,k,sonly)) return R_NilValue;
  return Rcpp::List::create(Rcpp::Named("paired") = V, Rcpp::Named("sonly") = ss,
                            Rcpp::Named("tonly") = tt);
}
