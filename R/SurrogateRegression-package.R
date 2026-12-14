# Purpose: Package documentation
# Updated: 2023-10-01

#' @useDynLib SurrogateRegression, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL


## usethis namespace: start
## usethis namespace: end
NULL


#' SurrogateRegression: Surrogate Outcome Regression Analysis
#'
#' This package performs estimation and inference on a partially missing target
#' outcome while borrowing information from a correlated surrogate outcome.
#' The joint regression assumes independent subjects, linear conditional
#' means and bivariate normal errors with a common covariance matrix.
#' The surrogate can be an imperfect prediction. Model-based inference
#' assumes that observation patterns are independent of the outcomes
#' conditional on the covariates. Estimating residual correlation requires
#' paired observations. See \code{\link{FitBNR}} for fitting options and
#' \code{\link{TestBNR}} for Wald and score tests on the target coefficients.
#' Use \code{\link{WaldBNR}} to reuse a fit or \code{\link{ScanBNR}} to
#' test many predictors with the same fixed covariates and a complete surrogate.
#'
#' @references
#' McCaw ZR, Gaynor SM, Sun R, Lin X (2023).
#' Leveraging a surrogate outcome to improve inference on a partially missing
#' target outcome. \emph{Biometrics}. \doi{10.1111/biom.13629}
#'
#' McCaw ZR, Gao J, Lin X, Gronsbell J (2024).
#' Synthetic surrogates improve power for genome-wide association studies of
#' partially missing phenotypes in population biobanks.
#' \emph{Nature Genetics}. \doi{10.1038/s41588-024-01793-9}
#'
#' @author Zachary R. McCaw
#' @keywords internal
"_PACKAGE"
