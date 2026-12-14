test_that("updates condition on current GLS means for both missingness patterns", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  Z <- X[, 1, drop = FALSE]
  H <- X
  H[is.na(d$t), 2] <- 10 * H[is.na(d$t), 2]
  for (reverse in c(FALSE, TRUE)) {
    fit <- function(M) {
      if (reverse) FitBNR(d$s, d$t, Z, M, report = FALSE, eps = 1e-11)
      else FitBNR(d$t, d$s, M, Z, report = FALSE, eps = 1e-11)
    }
    base <- fit(X)
    alt <- fit(H)
    expect_equal(coef(alt), coef(base))
    expect_equal(alt@Covariance, base@Covariance)
    expect_equal(coef(alt)$Point[if (reverse) 3 else 2], -.6, tolerance = 2e-6)
    expect_true(alt@Diagnostics$converged)
    expect_equal(alt@Diagnostics$reason, "tolerance")
    expect_equal(alt@Diagnostics$loglik, -42.72235, tolerance = 1e-7)
    expect_lte(alt@Diagnostics$step, sqrt(1e-11))
  }

  part <- PartitionData(d$t, d$s, H, Z)
  theta <- ParamInit(part, NULL, NULL, NULL)
  for (i in 1:12) {
    theta <- UpdateEM(part, theta$b, theta$a, theta$sigma)
    expect_gte(theta$delta, -1e-12)
  }
})

test_that("nonconvergence, downhill steps and nonfinite updates cannot yield inference", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  Z <- X[,1,drop = FALSE]
  expect_error(FitBNR(d$t, d$s, X, Z, maxit = 1, report = FALSE), "did not converge")
  expect_error(TestBNR(d$t, d$s, X, Z, c(FALSE,TRUE), maxit = 1), "did not converge")
  update <- function(delta, step) function(theta) list(loglik = -1, delta = delta, step = step)
  expect_error(IterUpdate(list(), update(-.1,0), 2, 1e-6, FALSE), "decreased")
  expect_error(IterUpdate(list(), update(NaN,0), 2, 1e-6, FALSE), "Non-finite")
  expect_error(IterUpdate(list(), update(1e-10,.2), 2, 1e-6, FALSE), "did not converge")
  out <- IterUpdate(list(), update(-1e-15,0), 1, 1e-6, FALSE)
  expect_equal(out$diagnostics$iterations, 1L)
})

test_that("partial starting values work and are checked against each design", {
  d <- balanced_data()
  X <- cbind(1,d$x)
  fit <- function(...) FitBNR(d$t, d$partial, X, report = FALSE, eps = 1e-12, ...)
  ref <- fit()
  for (other in list(fit(a0 = c(.1,.9)), fit(b0 = matrix(c(0,.1),1)),
                     fit(a0 = c(0,1), b0 = c(0,0)), fit(sigma0 = diag(2)))) {
    expect_equal(other@Covariance, ref@Covariance, tolerance = 1e-6)
    expect_equal(coef(other)$Point, coef(ref)$Point, tolerance = 1e-6)
  }
  expect_error(fit(b0 = 0), "b0")
  expect_error(fit(a0 = c(0,Inf)), "a0")
  expect_error(fit(sigma0 = diag(3)), "sigma0")
  expect_error(fit(sigma0 = matrix(c(1,0,1,1),2)), "symmetric")
  expect_error(fit(sigma0 = matrix(1,2,2)), "positive definite")
})

test_that("default iteration budget allows slower fits with 90 percent missing targets", {
  k <- 1:500
  X <- cbind(1, sin(k))
  s <- cos(.71*k) + sin(k)
  y <- .3*sin(k) + .8*cos(.71*k) + .6*sin(.9*k)
  y[1:450] <- NA
  fit <- FitBNR(y, s, X, X[,1], report = FALSE)
  expect_true(fit@Diagnostics$converged)
  expect_equal(fit@Diagnostics$loglik, -230.5147, tolerance = 1e-6)
})
