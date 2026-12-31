

# Quantile on the original x scale (exp back-transform for log-scale fits).
# Not used by the quantile check (which stays on the fit scale); kept for
# other code that wants x-scale quantiles.
q_x <- function(obj, prob, fit_scale, probTail = FALSE) {
  q <- qsplineDensity(obj, prob, probTail)
  if (fit_scale == "log") exp(q) else q
}
