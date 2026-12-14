test_that("block scans reproduce separate target slopes, uncertainties and tests", {
  set.seed(234)
  n <- 300
  X <- cbind(1, rnorm(n), rnorm(n))
  G <- cbind(g1 = rbinom(n, 2, .3), g2 = rnorm(n), g3 = 1e6 * rnorm(n),
             g4 = rnorm(n), g5 = X[, 2] + 1e-3 * rnorm(n))
  s <- X[, 2] + G[, 1] + rnorm(n)
  y <- -.7 * s + .6 * G[, 1] + rnorm(n)
  for (missing in c(FALSE, TRUE)) {
    if (missing) {
      y[1:200] <- NA
      s[10:20] <- NA
    }
    scan <- ScanBNR(y, s, X, G, 3)
    expect_identical(scan$Variant, colnames(G))
    expect_equal(scan, ScanBNR(y, s, X, G, 1), tolerance = 1e-9)
    expect_equal(scan, ScanBNR(y, s, X, G), tolerance = 1e-9)
    for (j in seq_len(ncol(G))) {
      M <- cbind(X, G[, j])
      tab <- coef(FitBNR(y, s, M), type = "Target")
      ref <- TestBNR(y, s, M, is_zero = 1:4 == 4)
      expect_equal(unname(unlist(scan[j, -1])),
                   c(tab$Point[4], tab$SE[4], unname(ref)), tolerance = 1e-8)
    }
  }
})

test_that("scans reject invalid inputs and pass borderline designs to the scalar fitter", {
  d <- balanced_data()
  X <- matrix(1, nrow(d), 1)
  expect_error(ScanBNR(d$t, d$partial, X, d$x), "complete surrogate")
  expect_error(ScanBNR(d$t, d$s, X, d$x[-1]), "same number")
  expect_error(ScanBNR(d$t, d$s, X, d$x, 1.5), "block_size")
  expect_error(ScanBNR(d$t, d$s, X, replace(d$x, 1, NA)), "finite")
  expect_error(ScanBNR(d$t, d$s, X, cbind(d$x, 1)), "Column 2")
  expect_error(ScanBNR(rep(NA, nrow(d)), d$s, X, d$x), "degrees of freedom")
  expect_error(ScanBNR(d$s, d$s, X, d$x), "Column 1")
  x <- d$x + 1e5
  tab <- coef(FitBNR(d$t, d$s, cbind(X, x)), type = "Target")
  scan <- ScanBNR(d$t, d$s, X, x)
  expect_equal(scan$Point, tab$Point[2])
  expect_equal(scan$SE, tab$SE[2])
})

test_that("the reverse two-stage fit preserves outcome order and target tests", {
  set.seed(89)
  n <- 500
  X <- cbind(one = 1, x = rnorm(n), z = rnorm(n))
  Z <- X
  colnames(Z) <- letters[1:3]
  y <- X[,2] + rnorm(n)
  s <- -.65 * y + X[,3] + rnorm(n)
  s[1:200] <- NA
  y[1:10] <- NA
  Z[1:10, 2] <- 78
  fit <- FitBNR(y, s, X, Z)
  swap <- FitBNR(s, y, Z, X)
  em <- FitBNEM(y, s, X, Z, report = FALSE, eps = 1e-11)
  expect_identical(fit@Method, "LS")
  expect_identical(coef(fit)$Coefficient, c(colnames(X), colnames(Z)))
  expect_equal(coef(fit)$Point, coef(swap)$Point[c(4:6, 1:3)])
  expect_equal(fit@Covariance, em@Covariance, tolerance = 1e-6)
  expect_equal(coef(fit)$Point, coef(em)$Point, tolerance = 1e-6)
  expect_equal(coef(fit)$SE, coef(em)$SE, tolerance = 1e-6)
  expect_equal(residuals(fit), residuals(em), tolerance = 1e-6)
  for (j in list(c(FALSE, TRUE, TRUE), c(FALSE, FALSE, TRUE))) {
    expect_equal(WaldBNR(fit, j), TestBNR(y, s, X, Z, j))
    expect_equal(WaldBNR(fit, j), WaldBNR(em, j), tolerance = 1e-6)
  }
  expect_error(WaldBNR(fit, TRUE), "one entry")
  expect_error(WaldBNR(list(), TRUE), "bnr")
  Z[300, 2] <- 3
  expect_identical(FitBNR(y, s, X, Z, report = FALSE)@Method, "EM")
})

test_that("cached moments match rowwise updates and guard against cancellation", {
  set.seed(821)
  n <- 600
  X <- cbind(1, rnorm(n), rnorm(n))
  Z <- cbind(1, rnorm(n))
  y <- X[, 2] + rnorm(n)
  s <- .8 * y + rnorm(n)
  y[1:300] <- NA
  s[290:400] <- NA
  part <- partition_data(y, s, X, Z)
  theta <- ParamInit(part, NULL, NULL, NULL)
  for (shift in c(0, .4, 1e9)) {
    start <- list(b = theta$b + shift, a = theta$a - shift)
    cache <- cache_moments(part, start)
    expect_false(is.null(cache))
    expect_equal(residual_moments(part, theta$b, theta$a, cache),
                 residual_moments(part, theta$b, theta$a), tolerance = 1e-11)
  }
  fast <- part
  fast$cache <- cache_moments(part, theta)
  for (i in 1:15) {
    ref <- UpdateEM(part, theta$b, theta$a, theta$sigma)
    theta <- UpdateEM(fast, theta$b, theta$a, theta$sigma, theta$loglik)
    # Compare the likelihood increment on its absolute convergence scale.
    expect_lt(abs(theta$delta - ref$delta), 1e-10)
    expect_equal(theta[names(theta) != "delta"], ref[names(ref) != "delta"],
                 tolerance = 1e-10)
    expect_gte(theta$delta, -1e-10)
  }
  expect_error(FitBNR(y, s, cbind(X, X[, 2]), Z, report = FALSE), "rank deficient")
  expect_error(TestBNR(y, s, cbind(X, X[, 2]), Z, 1:4 == 4, "Score"), "rank deficient")
})
