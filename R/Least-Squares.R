# Reuse the observed-design products for well-conditioned systems only.
# Normalize before assessing conditioning so column units do not select
# the solver. Estimate RSS from the actual residuals in either branch.
ols_products <- function(y, X, gram, rhs, y_extra = NULL, X_extra = NULL) {
  # Combine the paired and unpaired rows only if QR is needed.
  fallback <- function() fitOLS(rbind(y, y_extra), rbind(X, X_extra))
  n <- nrow(X) + length(y_extra)
  if (n <= ncol(X) || n < 64L) return(fallback())
  scale <- sqrt(diag(gram))
  if (any(!is.finite(scale)) || any(scale == 0)) return(fallback())
  A <- gram / tcrossprod(scale)
  if (rcond(A) < 1e-3) return(fallback())
  R <- chol(A)
  b <- backsolve(R, forwardsolve(t(R), rhs / scale)) / scale
  sums <- residualSums(y, X, b)
  if (length(y_extra)) sums <- sums + residualSums(y_extra, X_extra, b)
  if (!is.finite(sums[1]) || sums[1] <= 1e-8 * sums[2]) return(fallback())
  list(Beta = b, RSS = sums[1], N = n, Rank = ncol(X))
}
