# Tests for bnr class accessors: coef, residuals, vcov, print, show

test_that("coef.bnr returns regression table and filters by type.", {
  withr::local_seed(101)
  n <- 200
  X <- cbind(1, stats::rnorm(n))
  Z <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = Z, b = c(1, 0.5), a = c(-1, -0.5), t_miss = 0.1, s_miss = 0.05)
  fit <- FitBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, report = FALSE)

  # Full table
  full <- coef(fit)
  expect_s3_class(full, "data.frame")
  expect_true(all(c("Outcome", "Coefficient", "Point", "SE", "L", "U", "p") %in% names(full)))
  expect_equal(nrow(full), ncol(X) + ncol(Z))

  # Target only
  target <- coef(fit, type = "Target")
  expect_equal(nrow(target), ncol(X))
  expect_true(all(target$Outcome == "Target"))

  # Surrogate only
  surr <- coef(fit, type = "Surrogate")
  expect_equal(nrow(surr), ncol(Z))
  expect_true(all(surr$Outcome == "Surrogate"))

  # Invalid type
  expect_error(coef(fit, type = "Invalid"), "Select type from among")
})

test_that("residuals.bnr returns residual matrix and filters by type.", {
  withr::local_seed(102)
  n <- 200
  X <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = X, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0)
  fit <- FitBNR(t = data[, 1], s = data[, 2], X = X, report = FALSE)

  # Full matrix
  res <- residuals(fit)
  expect_equal(dim(res), c(n, 2))
  expect_equal(colnames(res), c("Target", "Surrogate"))

  # Target only
  res_t <- residuals(fit, type = "Target")
  expect_equal(length(res_t), n)
  expect_equal(res_t, res[, 1], ignore_attr = TRUE)

  # Surrogate only
  res_s <- residuals(fit, type = "Surrogate")
  expect_equal(length(res_s), n)
  expect_equal(res_s, res[, 2], ignore_attr = TRUE)

  # Invalid type
  expect_error(residuals(fit, type = "Invalid"), "Select type from among")
})

test_that("vcov.bnr returns correct types and inv option.", {
  withr::local_seed(103)
  n <- 200
  X <- cbind(1, stats::rnorm(n))
  Z <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = Z, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0.1)
  fit <- FitBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, report = FALSE)

  # Regression information (default)
  v_reg <- vcov(fit, type = "Regression")
  expect_equal(dim(v_reg), c(ncol(X) + ncol(Z), ncol(X) + ncol(Z)))
  expect_true(all(is.finite(v_reg)))

  # Outcome covariance
  v_out <- vcov(fit, type = "Outcome")
  expect_equal(dim(v_out), c(2, 2))
  expect_equal(v_out, fit@Covariance, ignore_attr = TRUE)

  # Covariance (parameters) information
  v_cov <- vcov(fit, type = "Covariance")
  expect_equal(dim(v_cov), c(3, 3))

  # inv = TRUE
  v_reg_inv <- vcov(fit, type = "Regression", inv = TRUE)
  expect_equal(dim(v_reg_inv), dim(v_reg))
  expect_equal(v_reg_inv %*% v_reg, diag(nrow(v_reg)), tolerance = 1e-8, ignore_attr = TRUE)

  # Invalid type
  expect_error(vcov(fit, type = "Invalid"), "Select type from among")
})

test_that("print.bnr and show run without error.", {
  withr::local_seed(104)
  n <- 50
  X <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = X, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0)
  fit <- FitBNR(t = data[, 1], s = data[, 2], X = X, report = FALSE)

  expect_output(print(fit, type = "Regression"), "Outcome|Target|Surrogate")
  expect_output(print(fit, type = "Covariance"), "Covariance|Target")
  expect_output(show(fit), "Outcome|Target|Surrogate")
})
