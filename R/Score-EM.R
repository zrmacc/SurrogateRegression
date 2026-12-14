# Purpose: Score test for bivariate normal regression via EM.
# Updated: 2022-08-05


#' Score Test via Expectation Maximization.
#'
#' Performs a Score test of the null hypothesis that a subset of the regression
#' parameters for the target outcome are zero.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix.
#' @param is_zero Logical vector, with as many entries as columns in the target model
#'   matrix, indicating which columns have coefficient zero under the null.
#' @param init Optional list of initial parameters for fitting the null model.
#' @param maxit Maximum number of parameter updates.
#' @param eps Absolute log likelihood tolerance. Convergence also requires
#'   a standardized step no larger than the smaller of 1e-5 and sqrt(eps).
#' @param report Report model fitting progress? Default is FALSE.
#' @return A numeric vector containing the score statistic, the degrees of
#'   freedom, and a p-value.
ScoreBNEM <- function(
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
  score_test(part, is_zero, init, maxit, eps, report)
}

score_test <- function(part, is_zero, init = NULL, maxit = 1000, eps = 1e-8, report = FALSE) {
  CheckInit(init)
  # Reuse the observed rows and unrestricted surrogate design. Subset
  # the existing target cross-products to form the null model.
  ip <- part$IPs
  A <- ip$X0tX0 + ip$X2tX2
  if (any(diag(A) <= 0) ||
      (rcond(A / tcrossprod(sqrt(diag(A)))) < 1e-3 &&
       qr(rbind(part$Complete$X0, part$SMiss$X2))$rank < nrow(A))) {
    stop("Target design is rank deficient. The requested test is not estimable.")
  }
  reduced <- restrict_target(part, !is_zero)
  null <- fit_em(reduced, 0.05, init$b0, init$a0, init$sigma0, maxit, eps,
                 report, estimates_only = TRUE)
  sigma <- null$sigma
  precision <- matInv(sigma)
  invisible(matInv(CovInfo(reduced, sigma, precision)))
  P <- reduced$Complete
  W <- reduced$SMiss
  # Evaluate the target score at the null on observed target rows.
  u <- (P$t0 - P$X0 %*% null$b) * precision[1, 1] +
       (P$s0 - P$Z0 %*% null$a) * precision[1, 2]
  score <- crossprod(part$Complete$X0[, is_zero, drop = FALSE], u)
  if (part$Dims$n2 > 0) {
    u2 <- (W$t2 - W$X2 %*% null$b) / sigma[1, 1]
    score <- score + crossprod(part$SMiss$X2[, is_zero, drop = FALSE], u2)
  }

  # The tested block of the full inverse is the inverse efficient information.
  info <- RegInfo(part, sigma, sigma_inv = precision, as_matrix = TRUE)
  j <- which(is_zero)
  V <- matInv(info)[j, j, drop = FALSE]
  stat <- drop(crossprod(score, V %*% score))
  c(Score = stat, df = length(j), p = stats::pchisq(stat, length(j), lower.tail = FALSE))
}

restrict_target <- function(part, keep) {
  part$Dims$q <- sum(keep)
  part$Dims$p <- sum(keep) + part$Dims$r
  part$Dims$x_names <- part$Dims$x_names[keep]
  # The restricted fit only consumes observed partitions and returns estimates.
  part$Orig <- NULL
  part$Complete$X0 <- part$Complete$X0[, keep, drop = FALSE]
  part$SMiss$X2 <- part$SMiss$X2[, keep, drop = FALSE]
  for (k in c("X0tX0", "X2tX2")) {
    part$IPs[[k]] <- part$IPs[[k]][keep, keep, drop = FALSE]
  }
  for (k in c("X0tT0", "X0tS0", "X0tZ0", "X2tT2")) {
    part$IPs[[k]] <- part$IPs[[k]][keep, , drop = FALSE]
  }
  part$shared <- FALSE
  part
}
