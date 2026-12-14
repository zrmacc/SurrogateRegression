# Purpose: Fitting procedure for bivariate normal regression via LS
# Updated: 2022-08-05


#' Fit Bivariate Normal Regression Model via Least Squares
#'
#' Estimation procedure for bivariate normal regression models in which
#' at most one outcome is subject to missingness after excluding empty rows.
#'
#' The model matrix is expected in numeric format. Include an intercept if
#' required. Expand factors and interactions in advance.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Model matrix.
#' @param sig Type I error level.
#' @return An object of class 'bnr' with slots containing the estimated
#'   regression coefficients, the target-surrogate covariance matrix, the
#'   information matrices for the regression and covariance parameters, and the
#'   residuals.
FitBNLS <- function(t, s, X, sig = 0.05) {
  
  part <- partition_data(t, s, X, NULL)
  if (!use_ls(part)) stop("Least squares requires one complete outcome.")
  fit_ls(part, sig)
}

fit_ls <- function(data_part, sig, estimates_only = FALSE) {
  check_pairs(data_part)
  ip <- data_part$IPs
  P <- data_part$Complete
  # Regress the fully observed outcome on the common design, then the
  # partially observed outcome on the design and the first outcome.
  reverse <- data_part$Dims$n2 > 0
  if (reverse) {
    first <- P$t0
    second <- P$s0
    xy <- ip$X0tT0
    xz <- ip$X0tS0
    marginal <- ols_products(first, P$X0, ip$X0tX0 + ip$X2tX2, xy + ip$X2tT2,
                             data_part$SMiss$t2, data_part$SMiss$X2)
  } else {
    first <- P$s0
    second <- P$t0
    xy <- ip$X0tS0
    xz <- ip$X0tT0
    marginal <- ols_products(first, P$X0, ip$X0tX0 + ip$Z1tZ1, xy + ip$Z1tS1,
                             data_part$TMiss$s1, data_part$TMiss$Z1)
  }
  gram <- rbind(c(sum(first^2), xy), cbind(xy, ip$X0tX0))
  conditional <- ols_products(second, cbind(first, P$X0), gram,
                              rbind(sum(first * second), xz))
  delta <- conditional$Beta[1]
  full <- marginal$Beta
  partial <- conditional$Beta[-1] + delta * full
  v <- marginal$RSS / marginal$N
  w <- conditional$RSS / conditional$N
  sigma <- matrix(c(w + delta^2 * v, delta * v, delta * v, v), 2)
  if (reverse) sigma <- sigma[2:1, 2:1]
  beta <- if (reverse) full else partial
  alpha <- if (reverse) partial else full
  if (estimates_only) {
    check_sigma(sigma, "fitted covariance")
    return(list(b = beta, a = alpha, sigma = sigma))
  }
  FormatOutput(data_part, "LS", beta, alpha, sigma, sig,
               list(converged = TRUE, reason = "closed form", iterations = 0L))
}
