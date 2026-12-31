
# one univariate slice-sampling step (stepping out), Neal 2003
#slice_1d <- function(x0, logf, w = 1, max_steps = 20) {
#  ly <- logf(x0) + log(runif(1))                            # slice height under the current point
#  L  <- x0 - runif(1) * w; R <- L + w                       # random initial interval around x0
#  j <- max_steps; while (j > 0 && logf(L) > ly) { L <- L - w; j <- j - 1 }   # step out left
#  j <- max_steps; while (j > 0 && logf(R) > ly) { R <- R + w; j <- j - 1 }   # step out right
#  repeat {
#    x1 <- runif(1, L, R)                                    # propose uniformly in the interval
#    if (logf(x1) > ly) return(x1)                           # accept if on the slice
#    if (x1 < x0) L <- x1 else R <- x1                       # otherwise shrink toward x0
#  }
#}

slice_1d <- function(x0, logf, w = 1, max_steps = 20, max_shrink = 200) {
  lf <- function(x) { v <- logf(x); if (is.finite(v)) v else -Inf }   # NaN/Inf -> -Inf: off the slice
  ly <- lf(x0) + log(runif(1))
  L  <- x0 - runif(1) * w; R <- L + w
  j <- max_steps; while (j > 0 && lf(L) > ly) { L <- L - w; j <- j - 1 }
  j <- max_steps; while (j > 0 && lf(R) > ly) { R <- R + w; j <- j - 1 }
  for (i in seq_len(max_shrink)) {
    x1 <- runif(1, L, R)
    if (lf(x1) > ly) return(x1)
    if (x1 < x0) L <- x1 else R <- x1
  }
  x0                                                        # no acceptable point found: keep the current value
}


