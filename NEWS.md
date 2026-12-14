# SurrogateRegression 0.7.0

## Estimation and inference

* Correct the ECME covariance update for bilateral missingness. The conditional residual moments now use the updated regression coefficients. Fits report convergence diagnostics and stop if convergence or estimability checks fail.
* Use maximum likelihood variance estimates in both least squares stages. Standard errors, confidence intervals and test results can change from earlier releases.
* Exclude rows missing both outcomes from estimation while preserving their positions in the residuals. With shared covariates and a complete target, fit the target first when only the surrogate is incomplete.
* Keep the full surrogate design in score tests, correct covariance intervals and validate starting values and model ranks.
* Fix the selection of missing observations in `rBNR()` when only one eligible row remains.

## New functions and performance

* Use `InformationBNR()` to extract information matrices and `WaldBNR()` to test target coefficients in a fitted model.
* Use `ScanBNR()` to test predictors individually with common covariates and a complete surrogate.
* Reuse design and residual cross-products during fitting and testing. Retain direct calculations for numerically sensitive cases.
