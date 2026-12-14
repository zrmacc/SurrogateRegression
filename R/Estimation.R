# Purpose: Master estimation function for bivariate normal regression.
# Updated: 2022-08-05


#' Fit Bivariate Normal Regression Model
#'
#' With a common design and at least one complete outcome on informative
#' rows, two least squares regressions give the maximum likelihood estimates.
#' Otherwise the model is fit by ECME.
#'
#' The target and surrogate model matrices are expected in numeric format.
#' Include an intercept if required. Expand factors and interactions in advance.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix. Defaults to \code{X}.
#'
#' @details Rows missing both outcomes are excluded from estimation and retained as
#' missing in the residual matrix. At least one paired observation is required.
#' Both fitting methods use maximum likelihood. Each least squares stage
#' divides the residual sum of squares by the number of observations in
#' that stage. Starting values and iteration controls apply only to EM.
#' Fitting stops if the model is rank deficient or EM fails to converge.
#'
#' @param sig Significance level between zero and one.
#' @inheritParams FitBNEM
#' @return An object of class \code{bnr} with slots containing the estimated regression
#'  coefficients, the target-surrogate covariance matrix, the information matrices
#'  for regression parameters, residuals and convergence diagnostics.
#' @export
#' @examples
#' \donttest{
#' # Case 1: No surrogate missingness.
#' set.seed(100)
#' n <- 1e3
#' X <- stats::rnorm(n)
#' data <- rBNR(
#'   X = X,
#'   Z = X,
#'   b = 1,
#'   a = -1,
#'   t_miss = 0.1,
#'   s_miss = 0.0
#' )
#' t <- data[, 1]
#' s <- data[, 2]
#' 
#' # Model fit.
#' fit_bnls <- FitBNR(
#'   t = t,
#'   s = s,
#'   X = X
#' )
#' 
#' # Case 2: Target and surrogate missingness.
#' set.seed(100)
#' n <- 1e3
#' X <- stats::rnorm(n)
#' Z <- stats::rnorm(n)
#' data <- rBNR(
#'   X = X,
#'   Z = Z,
#'   b = 1,
#'   a = -1,
#'   t_miss = 0.1,
#'   s_miss = 0.1
#' )
#' 
#' # Log likelihood.
#' fit_bnem <- FitBNR(
#'   t = data[, 1],
#'   s = data[, 2],
#'   X = X,
#'   Z = Z
#' )
#' }
FitBNR <- function(t, s, X, Z = NULL, sig = 0.05,
                   b0 = NULL, a0 = NULL, sigma0 = NULL,
                   maxit = 1000, eps = 1e-6, report = TRUE) {
  if (!finite_scalar(sig) || sig <= 0 || sig >= 1) {
    stop("sig must lie strictly between zero and one.")
  }
  part <- partition_data(t, s, X, Z)
  check_pairs(part)
  if (use_ls(part)) {
    return(fit_ls(part, sig))
  }
  fit_em(part, sig, b0, a0, sigma0, maxit, eps, report)
}
