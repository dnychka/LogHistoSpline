
# Numerical inverse of a CDF, bracketing outward from the data range
q_from_cdf <- function(cdf, probs, x) {
  lo0 <- min(x); hi0 <- max(x); span <- max(hi0 - lo0, 1e-8)
  sapply(probs, function(pp) {
    lo <- lo0; k <- 0
    while (cdf(lo) > pp && k < 100) { lo <- lo0 - span * 2^k; k <- k + 1 }
    hi <- hi0; k <- 0
    while (cdf(hi) < pp && k < 200) { hi <- hi0 + span * 2^k; k <- k + 1 }
    uniroot(function(q) cdf(q) - pp, c(lo, hi), tol = 1e-10 * max(1, abs(hi)))$root
  })
}
