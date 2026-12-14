# Shared validation for fitting, testing and data generation.
finite_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

check_controls <- function(maxit, eps, report) {
  if (!finite_scalar(maxit) || maxit < 1 || maxit > .Machine$integer.max ||
      maxit != floor(maxit)) stop("maxit must be a positive integer.")
  if (!finite_scalar(eps) || eps <= 0) stop("eps must be positive and finite.")
  if (!is.logical(report) || length(report) != 1L || is.na(report)) {
    stop("report must be TRUE or FALSE.")
  }
}

check_sigma <- function(sigma, name = "sigma") {
  if (!is.matrix(sigma) || !is.numeric(sigma) ||
      !identical(dim(sigma), c(2L, 2L)) || any(!is.finite(sigma)) ||
      (sigma[1, 2] != sigma[2, 1] && !isSymmetric(unname(sigma)))) {
    stop("Covariance matrix required for ", name, " (finite, symmetric, 2 by 2).")
  }
  if (any(diag(sigma) <= 0) ||
      abs(sigma[1, 2] / sqrt(sigma[1, 1]) / sqrt(sigma[2, 2])) >= 1) {
    stop("Covariance matrix is not positive definite (", name, ").")
  }
}

coefficient_vector <- function(x, p, name) {
  if (!is.numeric(x) || length(x) != p || !all(is.finite(x)) ||
      (!is.null(dim(x)) && (!is.matrix(x) || min(dim(x)) != 1L))) {
    stop(name, " must contain one finite coefficient per design column (", p, ").")
  }
  as.numeric(x)
}

design_matrix <- function(x, name) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !ncol(x) || !nrow(x) || !finiteDesign(x)) {
    stop(name, " must be a nonempty numeric design with finite entries.")
  }
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

outcome_vector <- function(x, name) {
  if ((!is.numeric(x) && !(is.logical(x) && all(is.na(x)))) ||
      (!is.null(dim(x)) && (!is.matrix(x) || ncol(x) != 1L)) ||
      any(is.infinite(x))) {
    stop(name, " must be a numeric vector with finite observed values.")
  }
  as.numeric(x)
}

bnr_inputs <- function(t, s, X, Z) {
  t <- outcome_vector(t, "t")
  s <- outcome_vector(s, "s")
  X <- design_matrix(X, "X")
  Z <- if (is.null(Z)) X else design_matrix(Z, "Z")
  if (length(t) != length(s) || length(t) != nrow(X) || length(t) != nrow(Z)) {
    stop("t, s, X and Z must have the same number of rows.")
  }
  list(t = t, s = s, X = X, Z = Z)
}

# Both outcomes absent contributes a factor of one to the likelihood.
# Keep original positions in the partition for residuals and public indexing.
use_ls <- function(part) {
  if (part$Dims$n1 && part$Dims$n2) return(FALSE)
  if (!is.null(part$shared)) return(part$shared)
  part$Dims$q == part$Dims$r && all(part$Complete$X0 == part$Complete$Z0) &&
    all(part$TMiss$X1 == part$TMiss$Z1) && all(part$SMiss$X2 == part$SMiss$Z2)
}

check_pairs <- function(part) {
  if (!part$Dims$n0) {
    stop("No paired observations. The target-surrogate covariance is unidentified.")
  }
}
