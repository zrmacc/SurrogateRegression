#include <Rcpp.h>

// Collect the three informative patterns in one pass. Indices are one-based.
// [[Rcpp::export]]
Rcpp::List observedRows(const Rcpp::NumericVector& t, const Rcpp::NumericVector& s) {
  if (t.size() != s.size() || t.size() > INT_MAX)
    Rcpp::stop("Expected equal length outcomes with at most INT_MAX rows.");
  std::vector<int> paired, sonly, tonly;
  for (int i = 0; i < t.size(); ++i) {
    if (R_FINITE(t[i])) {
      if (R_FINITE(s[i])) paired.push_back(i + 1);
      else tonly.push_back(i + 1);
    } else if (R_FINITE(s[i])) sonly.push_back(i + 1);
  }
  return Rcpp::List::create(paired, sonly, tonly);
}

// Internal fits only need the numeric values, without row or column names.
// [[Rcpp::export]]
Rcpp::NumericMatrix selectRows(const Rcpp::NumericMatrix& X,
                               const Rcpp::IntegerVector& rows) {
  for (int i : rows)
    if (i < 1 || i > X.nrow()) Rcpp::stop("Invalid row index.");
  Rcpp::NumericMatrix out = Rcpp::no_init_matrix(rows.size(), X.ncol());
  const int *index = rows.begin();
  double *dest = out.begin();
  const R_xlen_t n = rows.size();
  for (int j = 0; j < X.ncol(); ++j) {
    const double* column = X.begin() + static_cast<R_xlen_t>(j) * X.nrow();
    for (R_xlen_t i = 0; i < n; ++i) *dest++ = column[index[i]-1];
  }
  return out;
}
