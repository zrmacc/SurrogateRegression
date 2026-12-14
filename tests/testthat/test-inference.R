test_that("Test inference procedure.", {
  
  # Data
  withr::local_seed(101)
  n <- 1e3
  X <- cbind(1, stats::rnorm(n))
  Z <- cbind(1, stats::rnorm(n))
  data <- rBNR(
    X = X,
    Z = Z,
    b = c(1, 0),
    a = c(-1, 0),
    t_miss = 0.1,
    s_miss = 0.1
  )

  # Test 1st coefficient.
  wald_test1 <- TestBNR(
    t = data[, 1],
    s = data[, 2],
    X = X,
    Z = Z,
    is_zero = c(TRUE, FALSE),
    test = "Wald"
  )
  expect_equal(wald_test1["p"], 0, ignore_attr = TRUE)

  score_test1 <- TestBNR(
    t = data[, 1],
    s = data[, 2],
    X = X,
    Z = Z,
    is_zero = c(TRUE, FALSE),
    test = "Score"
  )
  expect_equal(score_test1["p"], 0, ignore_attr = TRUE)

  # Test 2nd coefficient.
  wald_test2 <- TestBNR(
    t = data[, 1],
    s = data[, 2],
    X = X,
    Z = Z,
    is_zero = c(FALSE, TRUE),
    test = "Wald"
  )
  expect_gt(wald_test2["p"], 0.05)

  score_test2 <- TestBNR(
    t = data[, 1],
    s = data[, 2],
    X = X,
    Z = Z,
    is_zero = c(FALSE, TRUE),
    test = "Score"
  )
  expect_gt(score_test2["p"], 0.05)
})

test_that("TestBNR input validation.", {
  withr::local_seed(101)
  n <- 100
  X <- cbind(1, stats::rnorm(n))
  Z <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = Z, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0.1)
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = c(TRUE, FALSE), test = "Invalid"),
    "select either"
  )
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = c(1, 0), test = "Wald"),
    "logical"
  )
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = TRUE, test = "Wald"),
    "one entry per column"
  )
  # is_zero all TRUE: at least one coefficient must be non-zero under null
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = c(TRUE, TRUE), test = "Wald"),
    "At least 1 entry of is_zero should be FALSE"
  )
  # is_zero all FALSE: at least one must be zero under null
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = c(FALSE, FALSE), test = "Wald"),
    "At least 1 entry of is_zero should be TRUE"
  )
})

test_that("TestBNR init validation (EM path).", {
  withr::local_seed(102)
  n <- 80
  X <- cbind(1, stats::rnorm(n))
  Z <- cbind(1, stats::rnorm(n))
  data <- rBNR(X = X, Z = Z, b = c(1, 0), a = c(-1, 0), t_miss = 0.1, s_miss = 0.1)
  # init with invalid component names
  expect_error(
    TestBNR(t = data[, 1], s = data[, 2], X = X, Z = Z, is_zero = c(TRUE, FALSE), test = "Wald", init = list(bad = 1)),
    "a0, b0, sigma0"
  )
})