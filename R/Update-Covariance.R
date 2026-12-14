# Purpose: ECM update for covariance parameters.
# Updated: 2022-08-05


#' Covariance Update
#'
#' @param data_part List of partitioned data. See \code{\link{PartitionData}}.
#' @param b1 Current target regression coefficient.
#' @param a1 Current surrogate regression coefficient.
#' @param sigma0 Initial target-surrogate covariance matrix.
#' @return ECM update of the target-surrogate covariance matrix.
CovUpdate <- function(data_part, b1, a1, sigma0) {
  
  # Refresh the E-step at the GLS means. The previous regression
  # coefficients must not affect these conditional residual moments.
  covariance_from_moments(data_part$Dims, residual_moments(data_part, b1, a1), sigma0)
}

covariance_from_moments <- function(d, m, sigma0) {
  V <- m$paired
  n1 <- d$n1
  n2 <- d$n2
  if (n1 > 0) {
    w <- sigma0[1, 2] / sigma0[2, 2]
    V <- V + m$sonly * tcrossprod(c(w, 1))
    V[1, 1] <- V[1, 1] + n1 * (sigma0[1, 1] - w * sigma0[1, 2])
  }
  if (n2 > 0) {
    w <- sigma0[1, 2] / sigma0[1, 1]
    V <- V + m$tonly * tcrossprod(c(1, w))
    V[2, 2] <- V[2, 2] + n2 * (sigma0[2, 2] - w * sigma0[1, 2])
  }
  V / (d$n0 + n1 + n2)
}
