# Purpose: Fitting procedure for bivariate normal regression via EM
# Updated: 2022-08-05

# -----------------------------------------------------------------------------
# Initialization.
# -----------------------------------------------------------------------------

#' Parameter Initialization
#'
#' @param data_part List of partitioned data. See \code{\link{PartitionData}}.
#' @param b0 Initial target regression coefficient.
#' @param a0 Initial surrogate regression coefficient.
#' @param sigma0 Initial covariance matrix.
#' @return List containing initial values of beta, alpha, sigma.
ParamInit <- function(data_part, b0, a0, sigma0) {

  check_pairs(data_part)
  paired <- data_part$Complete
  ip <- data_part$IPs
  # Check both observed designs even when starting values are supplied.
  target <- ols_products(paired$t0, paired$X0, ip$X0tX0 + ip$X2tX2,
                         ip$X0tT0 + ip$X2tT2, data_part$SMiss$t2, data_part$SMiss$X2)
  surrogate <- ols_products(paired$s0, paired$Z0, ip$Z0tZ0 + ip$Z1tZ1,
                            ip$Z0tS0 + ip$Z1tS1, data_part$TMiss$s1, data_part$TMiss$Z1)
  b <- if (is.null(b0)) as.numeric(target$Beta) else coefficient_vector(b0, data_part$Dims$q, "b0")
  a <- if (is.null(a0)) as.numeric(surrogate$Beta) else coefficient_vector(a0, data_part$Dims$r, "a0")

  if (is.null(sigma0)) {
    E <- cbind(paired$t0 - paired$X0 %*% b, paired$s0 - paired$Z0 %*% a)
    sigma0 <- crossprod(E) / nrow(E)
    # A small paired subset may have singular residual covariance even
    # when the marginal fits have positive variance.
    if (any(diag(sigma0) <= 0) || rcond(sigma0) < .Machine$double.eps) {
      sigma0 <- diag(c(target$RSS / target$N, surrogate$RSS / surrogate$N))
    }
  }
  check_sigma(sigma0, "sigma0")
  list(b = b, a = a, sigma = unname(sigma0))
}


#' EM Update
#' 
#' @param data_part List of partitioned data. See \code{\link{PartitionData}}.
#' @param b0 Initial target regression coefficient.
#' @param a0 Initial surrogate regression coefficient.
#' @param sigma0 Initial covariance matrix.
#' 
#' @param loglik0 Optional previous observed log likelihood.
#' @return List containing updated values for beta 'b', alpha 'a', 'sigma', the
#'   log likelihood 'loglik', and the change in log likelihood 'delta'.
UpdateEM <- function(
  data_part,
  b0,
  a0,
  sigma0,
  loglik0 = NULL
) {
  if (is.null(loglik0)) loglik0 <- ObsLogLik(data_part, b0, a0, sigma0)
  out <- RegUpdate(data_part, sigma0)
  m <- residual_moments(data_part, out$b, out$a, data_part$cache)
  out$sigma <- covariance_from_moments(data_part$Dims, m, sigma0)
  check_sigma(out$sigma, "updated covariance")
  out$loglik <- loglik_from_moments(data_part$Dims, m, out$sigma)
  out$delta <- out$loglik - loglik0

  # Standardize fitted mean changes on observed rows, not on missing designs.
  ip <- data_part$IPs
  dims <- data_part$Dims
  rms <- function(z, gram, n, v) {
    sqrt(max(0, drop(crossprod(z, gram %*% z))) / n / v)
  }
  scale <- sqrt(diag(sigma0))
  out$step <- max(
    rms(out$b - b0, ip$X0tX0 + ip$X2tX2, dims$n0 + dims$n2, sigma0[1, 1]),
    rms(out$a - a0, ip$Z0tZ0 + ip$Z1tZ1, dims$n0 + dims$n1, sigma0[2, 2]),
    abs(out$sigma - sigma0) / tcrossprod(scale)
  )
  out
}


#' Update Iteration
#' 
#' @param theta0 List containing the initial parameter values.
#' @param update Function to iterate. Should accept and return a list similar
#'   parameter values.
#' @param maxit Maximum number of parameter updates.
#' @param eps Absolute log likelihood tolerance. Convergence also requires
#'   a standardized step no larger than the smaller of 1e-5 and sqrt(eps).
#' @param report Report fitting progress?
IterUpdate <- function(
  theta0,
  update,
  maxit,
  eps,
  report
) {
  
  check_controls(maxit, eps, report)
  for (i in seq_len(maxit)) {
    theta1 <- update(theta0)
    if (any(!is.finite(c(theta1$loglik, theta1$delta, theta1$step)))) {
      stop("Non-finite EM update at iteration ", i, ".")
    }
    roundoff <- 100 * .Machine$double.eps * max(1, abs(theta1$loglik))
    if (theta1$delta < -roundoff) {
      stop("Observed log likelihood decreased at iteration ", i,
           " (change ", signif(theta1$delta, 5), ").")
    }
    if (report) cat("Objective increment:", signif(theta1$delta, 3), "\n")
    if (theta1$delta <= eps && theta1$step <= min(1e-5, sqrt(eps))) {
      theta1$diagnostics <- list(
        converged = TRUE, reason = "tolerance", iterations = i,
        loglik = theta1$loglik, delta = theta1$delta, step = theta1$step
      )
      if (report) cat("Converged after", i, "updates.\n")
      return(theta1)
    }
    theta0 <- theta1
  }
  stop("EM did not converge in ", maxit, " updates (likelihood change ",
       signif(theta1$delta, 4), ", scaled step ", signif(theta1$step, 4),
       "). Check the model or increase maxit.")
}


#' Fit Bivariate Normal Regression Model via Expectation Maximization.
#'
#' Estimation procedure for bivariate normal regression models in which
#' the target and surrogate outcomes are both subject to missingness.
#'
#' The target and surrogate model matrices are expected in numeric format.
#' Include an intercept if required. Expand factors and interactions in advance.
#' Initial values may be specified for any of the target coefficient
#' \code{b0}, the surrogate coefficient \code{a0}, or the target-surrogate
#' covariance matrix \code{sigma0}.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix.
#' @param b0 Initial target regression coefficient.
#' @param a0 Initial surrogate regression coefficient.
#' @param sigma0 Initial covariance matrix.
#' @param sig Type I error level.
#' @param maxit Maximum number of parameter updates.
#' @param eps Absolute log likelihood tolerance. Convergence also requires
#'   a standardized step no larger than the smaller of 1e-5 and sqrt(eps).
#' @param report Report fitting progress?
#' @return An object of class 'bnr' with slots containing the estimated
#'   regression coefficients, the target-surrogate covariance matrix, the
#'   information matrices for the regression and covariance parameters, and the
#'   residuals.
FitBNEM <- function(
  t, 
  s, 
  X, 
  Z, 
  sig = 0.05, 
  b0 = NULL, 
  a0 = NULL, 
  sigma0 = NULL,
  maxit = 1000,
  eps = 1e-6, 
  report = TRUE
) {
  
  fit_em(partition_data(t, s, X, Z), sig, b0, a0, sigma0, maxit, eps, report)
}

fit_em <- function(data_part, sig, b0 = NULL, a0 = NULL, sigma0 = NULL,
                   maxit = 1000, eps = 1e-6, report = TRUE, estimates_only = FALSE) {
  theta0 <- ParamInit(data_part, b0, a0, sigma0)
  data_part$cache <- cache_moments(data_part, theta0)
  if (!is.null(data_part$cache)) {
    m <- residual_moments(data_part, theta0$b, theta0$a, data_part$cache)
    theta0$loglik <- loglik_from_moments(data_part$Dims, m, theta0$sigma)
  }
  update <- function(theta) {
    UpdateEM(data_part, theta$b, theta$a, theta$sigma, theta$loglik)
  }
  fit <- IterUpdate(theta0, update, maxit, eps, report)
  # Confirm the final objective on the original rows before inference.
  direct <- ObsLogLik(data_part, fit$b, fit$a, fit$sigma)
  if (!is.finite(direct) || abs(direct - fit$loglik) > 1e-10 * max(1, abs(direct))) {
    if (report) cat("Rechecking convergence with rowwise residuals.\n")
    theta0$loglik <- NULL
    data_part$cache <- NULL
    fit <- IterUpdate(theta0, update, maxit, eps, report)
  }
  if (estimates_only) return(fit)
  FormatOutput(data_part, "EM", fit$b, fit$a, fit$sigma, sig, fit$diagnostics)
}
