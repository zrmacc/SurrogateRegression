# Purpose: Wald test for bivariate normal regression via least squares.
# Updated: 2022-08-05


#' Wald Test via Least Squares.
#'
#' Performs a Wald test of the null hypothesis that a subset of the regression
#' parameters for the target outcome are zero.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Model matrix.
#' @param is_zero Logical vector, with as many entries as columns in the target model
#'   matrix, indicating which columns have coefficient zero under the null.
#' @return A numeric vector containing the Wald statistic, the degrees of
#'   freedom, and a p-value.
WaldBNLS <- function(t, s, X, is_zero) {
  
  CheckTestSpec(is_zero, NCOL(X))
  WaldBNR(FitBNLS(t, s, X), is_zero)
}
