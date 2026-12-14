# Each missingness group contains a balanced factorial of independent signs.
balanced_data <- function() {
  d <- expand.grid(x = c(-1, 1), u = c(-1, 1), v = c(-1, 1), group = 1:5)
  d$t <- 0.6 * d$u + 0.8 * d$v
  d$s <- d$x + d$u
  d$t[d$group == 4] <- NA
  d$partial <- d$s
  d$partial[d$group == 5] <- NA
  d
}
