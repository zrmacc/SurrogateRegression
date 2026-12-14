# Center the sufficient statistics at the starting fit. This avoids
# subtracting large fitted sums of squares from raw outcome sums of squares.
cache_moments <- function(part, start) {
  d <- part$Dims
  if (d$n < 4 * (d$p + 2)) return(NULL)
  P <- part$Complete
  U <- part$TMiss
  W <- part$SMiss
  et <- P$t0 - P$X0 %*% start$b
  es <- P$s0 - P$Z0 %*% start$a
  s1 <- U$s1 - U$Z1 %*% start$a
  t2 <- W$t2 - W$X2 %*% start$b
  # Reuse the design blocks. Only products involving the centered
  # outcomes need to be calculated on the original rows.
  ip <- part$IPs
  augment <- function(gram, xy, yy) {
    rbind(cbind(gram, xy), cbind(t(xy), yy))
  }
  gram <- augment(ip$X0tX0, ip$X0tZ0, ip$Z0tZ0)
  E <- cbind(et, es)
  xy <- rbind(crossprod(P$X0, E), crossprod(P$Z0, E))
  list(b = start$b, a = start$a,
       paired = augment(gram, xy, crossprod(E)),
       sonly = augment(ip$Z1tZ1, crossprod(U$Z1, s1), crossprod(s1)),
       tonly = augment(ip$X2tX2, crossprod(W$X2, t2), crossprod(t2)))
}

residual_moments <- function(part, b, a, cache = NULL) {
  if (!is.null(cache)) {
    m <- cachedMoments(cache$paired, cache$sonly, cache$tonly, cache$b - b, cache$a - a)
    if (!is.null(m)) return(m)
  }
  P <- part$Complete
  U <- part$TMiss
  W <- part$SMiss
  E <- cbind(P$t0 - P$X0 %*% b, P$s0 - P$Z0 %*% a)
  list(paired = crossprod(E), sonly = sum((U$s1 - U$Z1 %*% a)^2),
       tonly = sum((W$t2 - W$X2 %*% b)^2))
}
