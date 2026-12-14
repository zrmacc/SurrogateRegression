test_that("the surrogate effect remains unrestricted with implicit Z", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  j <- c(FALSE,TRUE)
  for (s in list(d$s, d$partial)) {
    implicit <- TestBNR(d$t, s, X, is_zero = j, test = "Score")
    expect_named(implicit, c("Score","df","p"))
    expect_equal(implicit, TestBNR(d$t, s, X, X, j, "Score"))
    expect_equal(unname(implicit["Score"]), 0, tolerance = 1e-12)
    expect_equal(unname(implicit["p"]), 1)
  }
  # Unequal numbers of tested and retained columns previously caused a
  # dimension error. Compare nonzero statistics for both partition sizes.
  H <- cbind(X, d$group)
  y <- d$t + .15*d$x + .03*d$group
  for (idx in list(c(FALSE,TRUE,FALSE), c(FALSE,TRUE,TRUE))) {
    actual <- TestBNR(y, d$partial, H, is_zero = idx, test = "Score")
    expect_equal(actual, TestBNR(y, d$partial, H, H, idx, "Score"))
    expect_gt(unname(actual[1]), 0)
    expect_equal(unname(actual[2]), sum(idx))
  }
})

test_that("score starts refer to the restricted target and the full surrogate", {
  d <- balanced_data()
  X <- cbind(1,d$x)
  test <- function(init) TestBNR(d$t, d$partial, X, is_zero = c(FALSE, TRUE),
                                 test = "Score", init = init)
  expect_equal(test(list(b0 = 0, a0 = c(0,1), sigma0 = diag(2))), test(NULL))
  expect_error(test(list(sigma0 = diag(3))), "sigma0")
  expect_error(test(list(b0 = c(0,0))), "b0")
  expect_error(test(list(a0 = 0)), "a0")
  expect_error(test(list(S0 = diag(2))), "sigma0")
})

test_that("joint score and Wald tests match independent observed-likelihood references", {
  # Reference statistics from direct BFGS optimization in log-SD/Fisher-z
  # coordinates, a central difference score and summed subject information.
  # Reproducible with section 6 of Development/package-review.R.
  i <- 1:120
  X <- cbind(1, sin(.72*i), cos(.21*i))
  Z <- cbind(1, cos(.63*i))
  y <- drop(X %*% c(.15,.1,-.2)) + sin(.9*i) + cos(i)
  s <- drop(Z %*% c(.2,-.1)) + sin(.9*i) + .6*cos(.36*i)
  y[i %% 5 == 0] <- NA
  s[i %% 5 == 1] <- NA
  j <- c(FALSE, TRUE, TRUE)
  w <- TestBNR(y, s, X, Z, j, "Wald", eps = 1e-12)
  u <- TestBNR(y, s, X, Z, j, "Score", eps = 1e-12)
  expect_equal(unname(w[1]), 1.35595131, tolerance = 1e-6)
  expect_equal(unname(u[1]), 1.34031165, tolerance = 1e-6)
  expect_equal(unname(u[3]), pchisq(1.34031165, 2, lower.tail = FALSE), tolerance = 1e-6)
})

test_that("complete-surrogate score uses the restricted likelihood, not the Wald statistic", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  j <- c(FALSE, TRUE)
  y <- .2*d$x + .6*d$u + .8*d$v
  # Complete data with common X. Under beta_x = 0, profiling out the
  # surrogate leaves marginal target residual variance 1 + .2^2.
  test <- TestBNR(y, d$s, X, is_zero = j, test = "Score", eps = 1e-12)
  expect_equal(unname(test["Score"]), 40*.2^2/1.04, tolerance = 1e-6)
  expect_equal(unname(TestBNR(y, d$s, X, is_zero = j)["Wald"]), 40*.2^2)
})
