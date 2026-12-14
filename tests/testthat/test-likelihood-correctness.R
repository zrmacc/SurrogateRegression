test_that("two-stage scales, target information and Wald tests match the supplement", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  y <- d$t + .2 * d$x
  fit <- FitBNR(y, d$s, X)
  expect_equal(coef(fit)$Point, c(0, .2, 0, 1), tolerance = 1e-12)
  expect_equal(unname(fit@Covariance), matrix(c(1, .6, .6, 1), 2))
  # Conditional variance .64, slope .6, 32 observed targets and 40 surrogates.
  v <- .64/32 + .6^2/40
  expect_equal(vcov(fit, inv = TRUE)[1:2,1:2], diag(v, 2))
  expect_equal(coef(fit)$SE[2], sqrt(v))
  test <- TestBNR(y, d$s, X, is_zero = c(FALSE, TRUE))
  expect_equal(unname(test["Wald"]), .2^2/v)
  expect_equal(unname(test["p"]), coef(fit)$p[2])

  # Neither estimator accepts an override of the likelihood denominators.
  for (s in list(d$s, d$partial)) {
    expect_error(FitBNR(y, s, X, variance = "df"), "unused argument")
    for (method in c("Wald", "Score")) {
      expect_error(TestBNR(y, s, X, is_zero = c(FALSE, TRUE), test = method,
                           variance = "df"), "unused argument")
    }
  }
})

test_that("complete outcomes agree with multivariate OLS and preserve measurement units", {
  k <- 1:80
  X <- cbind(1, k, sin(k))
  Y <- cbind(.15*k + cos(k), sin(.37*k) + .5*cos(k))
  ref <- lm.fit(X, Y)
  fit <- FitBNR(Y[,1], Y[,2], X)
  expect_equal(coef(fit)$Point, as.vector(ref$coefficients))
  expect_equal(unname(fit@Covariance), unname(crossprod(ref$residuals)/nrow(Y)))
  scaled <- FitBNR(Y[,1], Y[,2], X %*% diag(c(1, 1e9, 1e-9)))
  expect_equal(coef(scaled)$SE * rep(c(1, 1e9, 1e-9), 2), coef(fit)$SE)
  expect_equal(coef(scaled)$p, coef(fit)$p)
  expect_equal(InformationBNR(fit), vcov(fit))
  expect_equal(InformationBNR(fit, "Covariance"), fit@Covariance.info)
  expect_equal(InformationBNR(fit) %*% vcov(fit, inv = TRUE), diag(6), ignore_attr = TRUE)
})

test_that("covariance intervals use full marginal uncertainty and requested level", {
  d <- balanced_data()
  for (sig in c(.05, .2)) {
    fit <- FitBNR(d$t, d$s, cbind(1,d$x), sig = sig)
    tab <- fit@Covariance.tab
    se <- unname(sqrt(diag(solve(fit@Covariance.info))))
    expect_equal(tab$SE, se)
    z <- qnorm(1 - sig/2)
    for (side in c(-1,1)) {
      h <- side * z * se
      expected <- tab$Point + h
      j <- c(1,3)
      expected[j] <- tab$Point[j] * exp(h[j]/tab$Point[j])
      expect_equal(if (side < 0) tab$L else tab$U, expected)
    }
  }
})

test_that("empty rows affect neither dispatch nor inference on either path", {
  d <- balanced_data()
  X <- cbind(1, d$x)
  for (s in list(d$s, d$partial)) {
    s[d$group == 4] <- (d$x + .5*d$u)[d$group == 4]
    y <- d$t + .2*d$x
    f <- FitBNR(y, s, X, report = FALSE)
    keep <- c(1:10, rep(NA_integer_, 5), 11:40)
    xp <- rbind(X[1:10,], matrix(2, 5, 2), X[11:40,])
    zp <- xp
    zp[is.na(keep), 2] <- 10
    p <- PartitionData(y[keep], s[keep], xp, zp)
    expect_equal(p$Dims$n, 40)
    expect_equal(p$Dims$n_total, 45)
    g <- FitBNR(y[keep], s[keep], xp, zp, report = FALSE)
    expect_equal(g@Method, f@Method)
    expect_equal(g@Covariance, f@Covariance)
    expect_equal(coef(g), coef(f))
    expect_equal(unname(residuals(g)), unname(residuals(f)[keep,]))
    for (method in c("Score", "Wald")) {
      expect_equal(TestBNR(y[keep], s[keep], xp, zp, c(FALSE, TRUE), method),
                   TestBNR(y, s, X, X, c(FALSE, TRUE), method))
    }
  }
})
