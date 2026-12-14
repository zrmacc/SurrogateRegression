# Purpose: Function to partition subjects by outcome missingness pattern.
# Updated: 2020-10-25.


#' Partition Data by Outcome Missingness Pattern.
#'
#' @param t Target outcome vector.
#' @param s Surrogate outcome vector.
#' @param X Target model matrix.
#' @param Z Surrogate model matrix.
#' @return List containing these components:
#' \itemize{
#'   \item `Orig` original data.
#'   \item `Dims` dimensions and names. The count n excludes rows missing both
#'   outcomes. The count n_total includes all input rows.
#'   \item `Complete`, data for complete cases.
#'   \item `TMiss`, data for subjects with target missingness.
#'   \item `SMiss`, data for subjects with surrogate missingness.
#'   \item `IPs`, inner products. 
#' }
#' @export
#' @examples
#' # Generate data.
#' n <- 1e3
#' X <- rnorm(n)
#' Z <- rnorm(n)
#' data <- rBNR(X = X, Z = Z, b = 1, a = -1)
#' data_part <- PartitionData(
#'   t = data[, 1], 
#'   s = data[, 2], 
#'   X = X, 
#'   Z = Z
#' )
PartitionData <- function(t, s, X, Z = NULL) {
  
  partition_data(t, s, X, Z, public = TRUE)
}

# The public partition retains every row and every design. During fitting
# we only need the observed components and the corresponding design rows.
partition_data <- function(t, s, X, Z, public = FALSE) {
  implicit <- is.null(Z)
  d <- bnr_inputs(t, s, X, Z)
  X <- d$X
  Z <- d$Z
  t <- d$t
  s <- d$s
  rows <- observedRows(t, s)
  i0 <- rows[[1]]
  i1 <- rows[[2]]
  i2 <- rows[[3]]
  n <- length(i0) + length(i1) + length(i2)
  shared <- implicit || identical(X, Z) || (ncol(X) == ncol(Z) &&
    (if (n == length(t)) all(X == Z) else {
      keep <- !is.na(t) | !is.na(s)
      all(X[keep, , drop = FALSE] == Z[keep, , drop = FALSE])
    }))
  labels <- function(M, prefix) {
    if (is.null(colnames(M))) paste0(prefix, seq_len(ncol(M))) else colnames(M)
  }
  dims <- list(p = ncol(X) + ncol(Z), q = ncol(X), r = ncol(Z),
               x_names = labels(X, "x"), z_names = labels(Z, "z"),
               n_total = length(t), n = n, n0 = length(i0),
               n1 = length(i1), n2 = length(i2))
  t0 <- matrix(t[i0], ncol = 1)
  s0 <- matrix(s[i0], ncol = 1)
  s1 <- matrix(s[i1], ncol = 1)
  t2 <- matrix(t[i2], ncol = 1)
  subset_rows <- if (public) function(x, i) x[i, , drop = FALSE] else selectRows
  X0 <- subset_rows(X, i0)
  Z0 <- if (implicit || (!public && shared)) X0 else subset_rows(Z, i0)
  Z1 <- subset_rows(Z, i1)
  X2 <- subset_rows(X, i2)
  if (public) {
    d$t <- matrix(t, ncol = 1)
    d$s <- matrix(s, ncol = 1)
  }
  ip <- list(X0tX0 = matIP(X0, X0),
             X0tT0 = matIP(X0, t0),
             X0tS0 = matIP(X0, s0),
             Z1tZ1 = matIP(Z1, Z1),
             Z1tS1 = matIP(Z1, s1),
             X2tX2 = matIP(X2, X2),
             X2tT2 = matIP(X2, t2))
  if (shared) {
    ip$X0tZ0 <- ip$Z0tZ0 <- ip$X0tX0
    ip$Z0tT0 <- ip$X0tT0
    ip$Z0tS0 <- ip$X0tS0
  } else {
    ip$X0tZ0 <- matIP(X0, Z0)
    ip$Z0tZ0 <- matIP(Z0, Z0)
    ip$Z0tT0 <- matIP(Z0, t0)
    ip$Z0tS0 <- matIP(Z0, s0)
  }
  part <- list(Orig = d, Dims = dims,
               Complete = list(t0 = t0, s0 = s0, X0 = X0, Z0 = Z0),
               TMiss = list(s1 = s1, Z1 = Z1),
               SMiss = list(t2 = t2, X2 = X2), IPs = ip)
  if (public) {
    part$Inds <- list(R = cbind(!is.na(t), !is.na(s)) * 1)
    colnames(part$Inds$R) <- NULL
    part$TMiss$t1 <- d$t[i1, , drop = FALSE]
    part$TMiss$X1 <- X[i1, , drop = FALSE]
    part$SMiss$s2 <- d$s[i2, , drop = FALSE]
    part$SMiss$Z2 <- Z[i2, , drop = FALSE]
    part$TMiss <- part$TMiss[c("t1", "s1", "X1", "Z1")]
    part$SMiss <- part$SMiss[c("t2", "s2", "X2", "Z2")]
    part$IPs <- ip[c("X0tX0", "X0tZ0", "Z0tZ0", "X0tT0", "X0tS0", "Z0tT0",
                     "Z0tS0", "Z1tZ1", "Z1tS1", "X2tX2", "X2tT2")]
    part <- part[c("Orig", "Dims", "Inds", "Complete", "TMiss", "SMiss", "IPs")]
  } else {
    part$shared <- shared
  }
  part
}
