test_that("numeric designs normalize before method selection and testing", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  Z <- matrix(as.integer(X), ncol = 2, dimnames = list(NULL,c("a","b")))
  f <- FitBNR(d$t, d$s, X, Z)
  expect_equal(f@Method, "LS")
  expect_equal(coef(f, type = "Surrogate")$Coefficient, c("a","b"))
  expect_equal(coef(f)$Point, coef(FitBNR(d$t,d$s,X))$Point)
  z <- rep(1, nrow(X))
  for (test in c("Wald","Score")) {
    j <- c(FALSE,TRUE)
    expect_equal(TestBNR(d$t,d$partial,X,z,j,test),
                 TestBNR(d$t,d$partial,X,as.matrix(z),j,test))
  }
})

test_that("unidentified models and nonestimable contrasts are rejected", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  dup <- cbind(X, d$x)
  expect_error(FitBNR(d$t, d$s, dup), "rank deficient")
  expect_error(FitBNR(d$t, d$partial, dup, X, b0 = rep(0,3)), "rank deficient")
  expect_error(FitBNR(d$t, d$s, X, dup), "rank deficient")
  expect_error(TestBNR(d$t, d$s, dup, is_zero = c(FALSE,TRUE,FALSE),
                       test = "Score"), "rank deficient")
  expect_error(TestBNR(d$t, d$s, dup, is_zero = c(FALSE,TRUE,FALSE)), "rank deficient")
  expect_error(FitBNR(d$t, d$x, X), "residual variance")
  expect_error(FitBNR(1:3, c(1,0,0), X[1:3,]), "degrees of freedom")
  expect_error(FitBNR(d$s, d$s, X), "residual variance")
  expect_error(FitBNR(d$t, ifelse(is.na(d$t), d$s, NA), X), "No paired")
  expect_error(TestBNR(d$t, rep(NA, nrow(X)), X, is_zero = c(FALSE, TRUE)), "No paired")
  expect_error(matInv(diag(c(1,1,1,0))), "positive definite")
})

test_that("invalid dimensions, values, controls and test specifications fail early", {
  d <- balanced_data()
  X <- cbind(1,d$x)
  expect_error(PartitionData(d$t, d$s[-1], X), "rows")
  expect_error(FitBNR(d$t,d$s,X[-1,]), "rows")
  expect_error(FitBNR(d$t,d$s,X,X[-1,]), "rows")
  expect_error(FitBNR(cbind(d$t,d$t),d$s,X), "vector")
  expect_error(FitBNR(d$t,replace(d$s, 1, Inf),X), "finite")
  expect_error(FitBNR(d$t,d$s,replace(X, 1, Inf)), "finite")
  expect_error(FitBNR(d$t,d$s,data.frame(x = letters[1:2])), "numeric")
  for (value in list(0, 1, NA, Inf, c(.1,.2))) {
    expect_error(FitBNR(d$t,d$s,X,sig = value), "sig")
  }
  for (value in list(0, -.1, NA, Inf, c(1,2))) {
    expect_error(FitBNR(d$t,d$partial,X,maxit = value), "maxit")
    expect_error(FitBNR(d$t,d$partial,X,eps = value), "eps")
  }
  expect_error(FitBNR(d$t,d$partial,X,maxit = 1.5), "maxit")
  expect_error(FitBNR(d$t,d$partial,X,report = NA), "report")
  expect_error(TestBNR(d$t,d$s,X,is_zero = c(NA, TRUE)), "logical vector")
  expect_error(TestBNR(d$t,d$s,X,is_zero = c(FALSE,TRUE),test = NA), "select either")
})

test_that("generator handles singleton candidate sets and validates probabilities and covariance", {
  withr::local_seed(2)
  x <- rep(1,4)
  y <- rBNR(x,x,1,1,.75,.25,include_residuals = FALSE)
  expect_equal(rowSums(is.na(y)), rep(1,4), ignore_attr = TRUE)
  expect_equal(colSums(is.na(y)), c(3,1), ignore_attr = TRUE)
  for (p in list(-.01,1.01,NA,Inf,c(.1,.2))) {
    expect_error(rBNR(x,x,1,1,t_miss = p), "probabilities")
    expect_error(rBNR(x,x,1,1,s_miss = p), "probabilities")
  }
  expect_error(rBNR(x,x,1,1,sigma = diag(3)), "two|2 by 2")
  expect_error(rBNR(x,x,1,1,sigma = matrix(c(1,0,.2,1),2)), "symmetric")
  expect_error(rBNR(x,x,1,1,sigma = diag(c(1,Inf))), "finite")
  expect_error(rBNR(x,x[-1],1,1), "rows")
  expect_error(rBNR(x,x,1:2,1), "coefficient")
})
