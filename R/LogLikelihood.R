# Purpose: Function to calculate the observed data log likelihood.
# Updated: 2022-08-04

#' Observed Data Log Likelihood
#'
#' @param data_part List of partitioned data. See \code{\link{PartitionData}}.
#' @param b Target regression coefficient.
#' @param a Surrogate regression coefficient.
#' @param sigma Target-surrogate covariance matrix.
#' @return Observed data log likelihood.
ObsLogLik <- function(data_part, b, a, sigma) {

  loglik_from_moments(data_part$Dims, residual_moments(data_part, b, a), sigma)
}

loglik_from_moments <- function(d, m, sigma) {
  paired <- d$n0 * matDet(sigma, logDet = TRUE) + sum(matInv(sigma) * m$paired)
  sonly <- d$n1 * log(sigma[2, 2]) + m$sonly / sigma[2, 2]
  tonly <- d$n2 * log(sigma[1, 1]) + m$tonly / sigma[1, 1]
  -0.5 * (paired + sonly + tonly)
}
