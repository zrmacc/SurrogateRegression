
# Surrogate Outcome Regression Analysis

[![R-CMD-check](https://github.com/zrmacc/SurrogateRegression/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/SurrogateRegression/actions/workflows/R-CMD-check.yaml)
[![CRAN version](https://www.r-pkg.org/badges/version/SurrogateRegression)](https://CRAN.R-project.org/package=SurrogateRegression)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/SurrogateRegression)](https://CRAN.R-project.org/package=SurrogateRegression)
[![DOI](https://zenodo.org/badge/128422935.svg)](https://zenodo.org/doi/10.5281/zenodo.10897841)

Zachary McCaw <br>
Updated: 2026-12-13

## Description

SurrogateRegression fits a joint regression for a partially observed target and a correlated surrogate. The surrogate can be an imperfect prediction of the target. Model-based inference assumes independent subjects, linear conditional means, bivariate normal errors with constant covariance, and observation patterns independent of the outcomes given the covariates. For a learned surrogate, use separate training and inference samples.

With a common design and at least one complete outcome on informative rows, two least squares regressions give the maximum likelihood estimates. The first stage fits the complete outcome. For bilateral missingness or different designs, the package uses the expectation conditional maximization either (ECME) algorithm. Both procedures exclude rows missing both outcomes and require paired observations to estimate the residual covariance. Each least squares stage estimates its residual variance by dividing the residual sum of squares by the number of observations in that stage.

`TestBNR(test = "Score", ...)` fits the restricted target model by ECME while retaining all surrogate covariates. The fitter stops if estimation fails. Inspect `fit@Diagnostics` for convergence details. Use `InformationBNR(fit)` for regression information and `vcov(fit, inv = TRUE)` for the estimated coefficient covariance. The default `vcov(fit)` continues to return information for compatibility.

Use `WaldBNR(fit, is_zero)` to test several hypotheses on the same fitted model without refitting. For many separate predictors with a complete surrogate, `ScanBNR(t, s, X, G)` tests each column of `G` individually alongside the same fixed covariates `X` in both regressions. Include an intercept in `X` if needed. Predictors must be finite. Group predictors with different missingness patterns by their observed rows and subset all inputs for each group.

## References

- **Bilateral missingness.** McCaw ZR, Gaynor SM, Sun R, Lin X (2023). [Leveraging a surrogate outcome to improve inference on a partially missing target outcome](https://doi.org/10.1111/biom.13629). *Biometrics*.

- **Unilateral target missingness (SynSurr).** McCaw ZR, Gao J, Lin X, Gronsbell J (2024). [Synthetic surrogates improve power for genome-wide association studies of partially missing phenotypes in population biobanks](https://doi.org/10.1038/s41588-024-01793-9). *Nature Genetics*.

- **Gaussian mixture models with missing data.** McCaw ZR, Aschard H, Julienne H (2022). [Fitting Gaussian mixture models on incomplete data](https://doi.org/10.1186/s12859-022-04740-9). See the companion R package [MGMM](https://github.com/zrmacc/MGMM).

## Installation

Install the development version from GitHub. See the [release notes](NEWS.md) for changes in version 0.7.0.

``` r
devtools::install_github("zrmacc/SurrogateRegression")
```

The [package vignette](vignettes/SurrogateRegression.Rmd) covers model specification, estimation and inference. Open it in R with `vignette("SurrogateRegression", package = "SurrogateRegression")`.

## Example

Simulate 1,000 subjects with 20% of target outcomes and 10% of surrogate outcomes missing. Each model has an intercept and one standard normal covariate. The target intercept and slope are both 1, and the surrogate intercept and slope are both -1.

``` r
library(SurrogateRegression)
set.seed(100)

n <- 1000
X <- cbind(1, rnorm(n))
Z <- cbind(1, rnorm(n))
Y <- rBNR(
  X = X,
  Z = Z,
  b = c(1, 1),
  a = c(-1, -1),
  t_miss = 0.2,
  s_miss = 0.1
)

fit <- FitBNR(
  t = Y[, "Target"],
  s = Y[, "Surrogate"],
  X = X,
  Z = Z,
  report = FALSE
)
show(fit)
```

        Outcome Coefficient  Point     SE      L      U         p
    1    Target          x1  0.961 0.0368  0.889  1.030 2.10e-150
    2    Target          x2  0.952 0.0360  0.882  1.020 1.40e-154
    3 Surrogate          z1 -1.020 0.0318 -1.080 -0.954 9.54e-225
    4 Surrogate          z2 -1.100 0.0321 -1.160 -1.040 1.26e-258

            Covariance    Point     SE       L      U
    1           Target  1.08000 0.0542  0.9820 1.2000
    2 Target-Surrogate -0.00478 0.0375 -0.0782 0.0687
    3        Surrogate  0.90800 0.0428  0.8280 0.9960
