#' Test Many Predictors with a Common Covariate Design
#'
#' Fit each column of G separately alongside the fixed covariates X in
#' both regressions. The surrogate must be observed wherever the target is
#' observed. Rows missing both outcomes are excluded. Predictors must be
#' finite and measured on the same rows. For different missingness masks,
#' group predictors by mask and subset all inputs before calling this function.
#'
#' @inheritParams FitBNR
#' @param X Fixed covariate matrix. Include an intercept if desired.
#' @param G Numeric matrix with one predictor per column, for example genotypes.
#' @param block_size Maximum number of predictors to project together.
#' @return Data frame in input column order with predictor name, target
#'   coefficient, standard error, Wald statistic, degrees of freedom and p-value.
#'   A non-estimable predictor stops the scan with its column index.
#' @export
#' @examples
#' set.seed(1)
#' X <- cbind(1, rnorm(100))
#' G <- matrix(rbinom(300, 2, .3), 100)
#' s <- rnorm(100)
#' y <- s + rnorm(100)
#' y[1:50] <- NA
#' ScanBNR(y, s, X, G)
ScanBNR <- function(t, s, X, G, block_size = 64L) {
  d <- bnr_inputs(t, s, X, NULL)
  G <- design_matrix(G, "G")
  if (nrow(G) != length(d$t)) stop("G and X must have the same number of rows.")
  if (!finite_scalar(block_size) || block_size < 1 || block_size != floor(block_size)) {
    stop("block_size must be a positive integer.")
  }
  keep <- !is.na(d$s)
  if (any(!keep & !is.na(d$t))) stop("ScanBNR requires a complete surrogate.")
  if (any(!keep)) {
    d$t <- d$t[keep]
    d$s <- d$s[keep]
    d$X <- d$X[keep, , drop = FALSE]
    G <- G[keep, , drop = FALSE]
  }
  est <- scanWald(d$t, d$s, d$X, G, as.integer(min(ncol(G), block_size)))
  # Avoid reporting an unstable contrast. The full fit supplies its usual
  # rank and positive-definiteness checks for any borderline predictor.
  for (j in which(!is.finite(est[,1]) | !is.finite(est[,2]) | est[,2] <= 0)) {
    fit <- tryCatch(FitBNR(d$t, d$s, cbind(d$X, G[,j])),
                    error = function(e) stop("Column ", j, ": ", conditionMessage(e)))
    tab <- stats::coef(fit, type = "Target")
    est[j, ] <- c(tab$Point[nrow(tab)], tab$SE[nrow(tab)])
  }
  wald <- (est[,1] / est[,2])^2
  labels <- colnames(G)
  if (is.null(labels)) labels <- paste0("g", seq_len(ncol(G)))
  data.frame(Variant = labels, Point = est[,1], SE = est[,2], Wald = wald,
             df = 1L, p = stats::pchisq(wald, 1, lower.tail = FALSE),
             stringsAsFactors = FALSE, row.names = NULL)
}
