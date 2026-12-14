# Purpose: Master testing function for bivariate normal regression
# Updated: 2020-11-28


#' Check Initiation
#' 
#' @param init Optional list of initial parameters for fitting the null model.
CheckInit <- function(init) {
 if (!is.null(init)) {
   if ((!is.list(init)) || 
       is.null(names(init)) || anyDuplicated(names(init)) ||
       !all(names(init) %in% c("b0", "a0", "sigma0"))
      ) {
     stop("If initial parameters are provided, init should take the form of a list with one or more of these elements: a0, b0, sigma0.")
     }
   }
}

#' Check Test Specification
#' 
#' @param is_zero Logical vector, with as many entries as columns in the target model
#'   matrix, indicating which columns have coefficient zero under the null.
#' @param p Number of columns for the target model matrix.
CheckTestSpec <- function(is_zero, p) {
  
  if (!is.logical(is_zero) || !is.null(dim(is_zero)) || anyNA(is_zero)) {
    stop("A logical vector without missing values is expected for is_zero.")
  }
  # Degrees of freedom.
  df0 <- sum(is_zero)
  if (length(is_zero) != p) {
    stop("is_zero should have one entry per column of X.")
  }
  if (df0 == 0) {
    stop("At least 1 entry of is_zero should be TRUE.")
  }
  if (df0 == p) {
    stop("At least 1 entry of is_zero should be FALSE.")
  }
  
}


# -----------------------------------------------------------------------------

#' Test Bivariate Normal Regression Model.
#'
#' Performs a test of the null hypothesis that a subset of the regression
#' parameters for the target outcome are zero in the bivariate normal regression
#' model.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix. Defaults to the full \code{X}.
#' @param is_zero Logical vector, with as many entries as columns in the target
#'   model matrix, indicating which columns have coefficient zero under the
#'   null.
#' @param test Either Score or Wald. Score always fits the restricted model
#'   by EM, retaining all surrogate covariates.
#' @param init Optional named list of EM starting values containing one or
#'   more of \code{b0}, \code{a0}, and \code{sigma0}. For Score, supply one
#'   target coefficient per unrestricted column. For Wald, supply the full vector.
#' @inheritParams FitBNEM
#' @return A numeric vector containing the test statistic, the degrees of
#'   freedom, and a p-value.
#' @export
#' @examples
#' \donttest{
#' # Generate data.
#' set.seed(100)
#' n <- 1e3
#' X <- cbind(1, rnorm(n))
#' Z <- cbind(1, rnorm(n))
#' data <- rBNR(X = X, Z = Z, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0.1)
#' 
#' # Test 1st coefficient.
#' wald_test1 <- TestBNR(
#'   t = data[, 1], 
#'   s = data[, 2], 
#'   X = X, 
#'   Z = Z,
#'   is_zero = c(TRUE, FALSE),
#'   test = "Wald"
#' )
#' 
#' score_test1 <- TestBNR(
#'   t = data[, 1], 
#'   s = data[, 2], 
#'   X = X, 
#'   Z = Z,
#'   is_zero = c(TRUE, FALSE),
#'   test = "Score"
#' )
#' 
#' # Test 2nd coefficient.
#' wald_test2 <- TestBNR(
#'   t = data[, 1], 
#'   s = data[, 2], 
#'   X = X, 
#'   Z = Z,
#'   is_zero = c(FALSE, TRUE),
#'   test = "Wald"
#' )
#' 
#' score_test2 <- TestBNR(
#'   t = data[, 1], 
#'   s = data[, 2], 
#'   X = X, 
#'   Z = Z,
#'   is_zero = c(FALSE, TRUE),
#'   test = "Score"
#' )
#' }

TestBNR <- function(t, s, X, Z = NULL, is_zero, test = "Wald",
                    init = NULL, maxit = 1000, eps = 1e-8, report = FALSE) {
  if (length(test) != 1L || !is.character(test) || !(test %in% c("Score", "Wald"))) {
    stop("Please select either: Score or Wald.")
  }
  part <- partition_data(t, s, X, Z)
  check_pairs(part)
  CheckTestSpec(is_zero, part$Dims$q)
  if (test == "Wald" && use_ls(part)) {
    return(wald_estimates(part, fit_ls(part, 0.05, estimates_only = TRUE), is_zero))
  }
  if (test == "Score") {
    return(score_test(part, is_zero, init, maxit, eps, report))
  }
  wald_em(part, is_zero, init, maxit, eps, report)
}
