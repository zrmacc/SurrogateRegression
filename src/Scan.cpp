// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// Return an orthonormal basis for the fixed covariates, scaling columns
// before checking rank just as in fitOLS. Use the scalar fitter when a
// projection is poorly conditioned.
static bool basis(const arma::mat& X, arma::mat& Q) {
  arma::rowvec scale = arma::sqrt(arma::sum(arma::square(X), 0));
  arma::mat R;
  return arma::all(scale > 0) && arma::qr_econ(Q, R, X.each_row() / scale) &&
    arma::rcond(R) > 1e-3;
}

// [[Rcpp::export]]
bool finiteDesign(const arma::mat& X) {
  return X.is_finite();
}

// [[Rcpp::export]]
arma::mat scanWald(const arma::vec& target, const arma::vec& surrogate,
                   const arma::mat& X, const arma::mat& G, int block_size) {
  const arma::uvec obs = arma::find_finite(target);
  const arma::uword n = X.n_rows, m = obs.n_elem;
  if (n != target.n_elem || n != surrogate.n_elem || n != G.n_rows ||
      m <= X.n_cols + 2 || block_size < 1)
    Rcpp::stop("Check row counts, block size and residual degrees of freedom.");

  // NA signals that the R caller must refit this column with the scalar path.
  arma::mat out(G.n_cols, 2);
  out.fill(NA_REAL);
  arma::mat Q, Qo;
  if (!basis(X, Q) || !basis(X.rows(obs), Qo)) return out;
  arma::vec t = target.elem(obs), s = surrogate.elem(obs);
  const double t2 = dot(t,t), s2 = dot(s,s), a2 = dot(surrogate,surrogate);
  const arma::vec a = surrogate - Q * (Q.t() * surrogate);
  t -= Qo * (Qo.t() * t);
  s -= Qo * (Qo.t() * s);
  // Remove small components left in the covariate span by rounding.
  // This matters when a nonzero predictor mean amplifies the projection error.
  const arma::vec qa = Q.t() * a, qs = Qo.t() * s, qt = Qo.t() * t;
  const double ss = dot(s,s), st = dot(s,t), tt = dot(t,t), aa = dot(a,a);
  if (ss <= 1e-4*s2 || aa <= 1e-4*a2 || tt <= 1e-4*t2) return out;

  for (arma::uword first = 0; first < G.n_cols; first += block_size) {
    Rcpp::checkUserInterrupt();
    const arma::uword last = std::min(G.n_cols - 1, first + block_size - 1);
    const auto g = G.cols(first,last);
    const arma::mat go = G.submat(obs, arma::regspace<arma::uvec>(first,last));
    // For an orthonormal Q, ||(I-QQ')g||^2 = ||g||^2 - ||Q'g||^2.
    // The outcomes have already been projected, so their inner products
    // with g need no further adjustment. Refit if subtraction is unstable.
    const arma::mat proj = Q.t() * g, proj_obs = Qo.t() * go;
    for (arma::uword j = 0; j < g.n_cols; ++j) {
      const double raw = dot(g.col(j),g.col(j)), observed = dot(go.col(j),go.col(j));
      const double all = raw - dot(proj.col(j),proj.col(j));
      const double seen = observed - dot(proj_obs.col(j),proj_obs.col(j));
      if (all <= 1e-3*raw || seen <= 1e-3*observed) continue;
      const double gs = dot(go.col(j),s) - dot(proj_obs.col(j),qs);
      const double gt = dot(go.col(j),t) - dot(proj_obs.col(j),qt);
      const double denom = ss - gs*gs/seen;
      if (denom <= 1e-3*ss) continue;
      const double ga = dot(g.col(j),a) - dot(proj.col(j),qa);
      const double alpha = ga/all;
      const double delta = (st - gs*gt/seen)/denom;
      const double gamma = (gt - delta*gs)/seen;
      const double v = (aa - ga*alpha)/n;
      const double w = (tt - st*delta - gt*gamma)/m;
      if (v*n <= 1e-3*aa || w*m <= 1e-3*tt || w <= 1e-4*delta*delta*v) continue;
      out(first+j,0) = gamma + delta*alpha;
      // Both genotype sums of squares adjust for X alone.
      out(first+j,1) = std::sqrt(w/seen + delta*delta*v/all);
    }
  }
  return out;
}
