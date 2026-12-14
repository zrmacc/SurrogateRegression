# Purpose: Wald test for bivariate normal regression via EM.
# Updated: 2022-08-05

#' Wald Test via Expectation Maximization.
#'
#' Performs a Wald test of the null hypothesis that a subset of the regression
#' parameters for the target outcome are zero.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix.
#' @param is_zero Logical vector, with as many entries as columns in the target model
#'   matrix, indicating which columns have coefficient zero under the null.
#' @param init Optional list of initial parameters for fitting the full model,
#'   with one or more of the components: a0, b0, sigma0.
#' @param maxit Maximum number of parameter updates.
#' @param eps Absolute log likelihood tolerance. Convergence also requires
#'   a standardized step no larger than the smaller of 1e-5 and sqrt(eps).
#' @param report Report model fitting progress? Default is FALSE.
#' @return A numeric vector containing the Wald statistic, the degrees of
#'   freedom, and a p-value.
WaldBNEM <- function(
  t, 
  s, 
  X, 
  Z, 
  is_zero, 
  init = NULL, 
  maxit = 1000,
  eps = 1e-8, 
  report = FALSE
) {

  part <- PartitionData(t, s, X, Z)
  CheckTestSpec(is_zero, part$Dims$q)
  wald_em(part, is_zero, init, maxit, eps, report)
}

wald_em <- function(part, is_zero, init = NULL, maxit = 1000, eps = 1e-8, report = FALSE) {
  CheckInit(init)
  fit <- fit_em(part, 0.05, init$b0, init$a0, init$sigma0, maxit, eps, report,
                estimates_only = TRUE)
  wald_estimates(part, fit, is_zero)
}

wald_estimates <- function(part, fit, is_zero) {
  precision <- matInv(fit$sigma)
  # Preserve the fitted model's covariance estimability check even when
  # omitting the interval tables and residuals.
  invisible(matInv(CovInfo(part, fit$sigma, precision)))
  info <- RegInfo(part, fit$sigma, sigma_inv = precision, as_matrix = TRUE)
  wald_statistic(fit$b, matInv(info), is_zero)
}

#' Wald Test from a Fitted Bivariate Regression
#'
#' Reuse a full fit for multiple hypotheses about the target coefficients.
#' @param fit A fitted \code{bnr} object.
#' @inheritParams TestBNR
#' @return A numeric vector with Wald statistic, degrees of freedom and p-value.
#' @export
WaldBNR <- function(fit, is_zero) {
  if (!methods::is(fit, "bnr")) stop("fit must be a bnr object.")
  beta <- stats::coef(fit, type = "Target")$Point
  CheckTestSpec(is_zero, length(beta))
  wald_statistic(beta, stats::vcov(fit, inv = TRUE), is_zero)
}

wald_statistic <- function(beta, V, is_zero) {
  j <- which(is_zero)
  beta <- beta[j]
  V <- V[j, j, drop = FALSE]
  stat <- drop(crossprod(beta, matInv(V) %*% beta))
  c(Wald = stat, df = length(j), p = stats::pchisq(stat, length(j), lower.tail = FALSE))
}
