// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Linear predictors for bivariate regression
//'
//' Computes the Nx2 matrix of linear predictors \eqn{[X\beta, Z\alpha]}.
//'
//' @param X Target design matrix (N x q).
//' @param Z Surrogate design matrix (N x r).
//' @param b Target coefficient (q x 1).
//' @param a Surrogate coefficient (r x 1).
//' @return Nx2 matrix with columns \eqn{X\beta} and \eqn{Z\alpha}.
// [[Rcpp::export]]
SEXP linearPredictors(
  const arma::mat X,
  const arma::mat Z,
  const arma::colvec b,
  const arma::colvec a
){
  const arma::mat eta = arma::join_horiz(X * b, Z * a);
  return Rcpp::wrap(eta);
}


//' Ordinary Least Squares
//'
//' Fits the standard OLS model.
//'
//' @param y Nx1 Numeric vector.
//' @param X NxP Numeric matrix.
//'
//' @return List containing the following:
//' \item{Beta}{Regression coefficient.}
//' \item{RSS}{Residual sum of squares.}
//' \item{N}{Sample size.}
//' \item{Rank}{Design rank.}
// [[Rcpp::export]]
SEXP fitOLS(
  const arma::colvec y, 
  const arma::mat X
){
  if (X.n_rows != y.n_elem || X.n_rows <= X.n_cols)
    Rcpp::stop("OLS requires positive residual degrees of freedom.");

  // Economical QR avoids squaring the condition number or forming an n x n Q.
  arma::mat Q, R;
  const arma::rowvec scale = sqrt(arma::sum(arma::square(X), 0));
  if (arma::any(scale == 0) || !arma::qr_econ(Q, R, X.each_row() / scale) ||
      arma::rcond(R) < std::sqrt(arma::datum::eps))
    Rcpp::stop("OLS design is rank deficient or ill-conditioned.");
  const arma::vec b = arma::solve(arma::trimatu(R), Q.t()*y,
                                  arma::solve_opts::no_approx) / scale.t();
  const arma::vec residual = y - X*b;
  const double rss = arma::dot(residual, residual);
  if (!std::isfinite(rss) || rss <= arma::datum::eps * arma::datum::eps * arma::dot(y,y) * 100)
    Rcpp::stop("OLS requires positive residual variance.");
  return Rcpp::List::create(
    Rcpp::Named("Beta") = b,
    Rcpp::Named("RSS") = rss,
    Rcpp::Named("N") = X.n_rows,
    Rcpp::Named("Rank") = X.n_cols
  );
}

// Compute RSS directly without constructing fitted values and squared
// residuals in R. The second sum is used to detect nearly perfect fits.
// [[Rcpp::export]]
Rcpp::NumericVector residualSums(const arma::vec& y, const arma::mat& X,
                                 const arma::vec& b) {
  if (X.n_rows != y.n_elem || X.n_cols != b.n_elem)
    Rcpp::stop("Incompatible dimensions in residual calculation.");
  const arma::vec e = y - X * b;
  return Rcpp::NumericVector::create(dot(e,e), dot(y,y));
}
