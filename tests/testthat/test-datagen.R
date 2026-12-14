test_that("Data generation.", {
  
  n <- 4
  x <- rep(1, n)
  z <- x
  b <- 1
  a <- 1
  
  # Calculation of design matrix.
  obs <- rBNR(x, z, b, a, include_residuals = FALSE)
  exp <- array(1.0, dim = c(n, 2))
  expect_equal(obs, exp, ignore_attr = TRUE)
  
  # Target missingness only.
  y <- rBNR(x, z, b, a, t_miss = 0.25, include_residuals = FALSE)
  t <- y[, 1]
  s <- y[, 2]
  obs <- c(sum(is.na(t)), sum(is.na(s)))
  exp <- c(1, 0)
  expect_equal(obs, exp)
  
  # Surrogate missingness only.
  y <- rBNR(x, z, b, a, s_miss = 0.50, include_residuals = FALSE)
  t <- y[, 1]
  s <- y[, 2]
  obs <- c(sum(is.na(t)), sum(is.na(s)))
  exp <- c(0, 2)
  expect_equal(obs, exp)
  
  # Bilateral missingness: 1.
  y <- rBNR(
    x, z, b, a, t_miss = 0.25, s_miss = 0.25, include_residuals = FALSE)
  t <- y[, 1]
  s <- y[, 2]
  obs <- c(sum(is.na(t)), sum(is.na(s)), sum(is.na(t) & is.na(s)))
  exp <- c(1, 1, 0)
  expect_equal(obs, exp)
  
  # Bilateral missingness: 2.
  y <- rBNR(
    x, z, b, a, t_miss = 0.50, s_miss = 0.50, include_residuals = FALSE)
  t <- y[, 1]
  s <- y[, 2]
  obs <- c(sum(is.na(t)), sum(is.na(s)), sum(is.na(t) & is.na(s)))
  exp <- c(2, 2, 0)
  expect_equal(obs, exp)
  
  # Bilateral missingness: 3.
  expect_error({
    rBNR(
      x, z, b, a, t_miss = 0.75, s_miss = 0.50, include_residuals = FALSE)
  })

  # Custom sigma: empirical covariance of residuals is close to sigma (larger n for stability).
  sigma_custom <- matrix(c(2, 0.5, 0.5, 1.5), 2, 2)
  set.seed(200)
  n_sigma <- 500
  x_sigma <- rep(1, n_sigma)
  z_sigma <- x_sigma
  y_sigma <- rBNR(x_sigma, z_sigma, b, a, sigma = sigma_custom, t_miss = 0, s_miss = 0)
  resid_sigma <- y_sigma - cbind(rep(b, n_sigma), rep(a, n_sigma))
  emp_cov <- cov(resid_sigma)
  expect_true(max(abs(emp_cov - sigma_custom)) < 0.3)

  # Non-matrix sigma errors.
  expect_error(rBNR(x, z, b, a, sigma = c(1, 0, 0, 1)), "Covariance matrix required")
})

test_that("rBNR errors on non-positive-definite sigma when include_residuals is TRUE.", {
  n <- 4
  x <- rep(1, n)
  z <- x
  b <- 1
  a <- 1
  sigma_npd <- matrix(c(1, 2, 2, 1), 2, 2)  # not PD
  expect_error(
    rBNR(x, z, b, a, sigma = sigma_npd, include_residuals = TRUE),
    "not positive definite"
  )
})