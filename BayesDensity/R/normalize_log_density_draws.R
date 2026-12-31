
# Internal helper: normalize eta draws into log-density draws on the z grid.
normalize_log_density_draws <- function(eta_draws, binWidth) {
  if (length(binWidth) == 1L) {
    binWidth <- rep(binWidth, nrow(eta_draws))
  }
  stopifnot(length(binWidth) == nrow(eta_draws))
  
  apply(eta_draws, 2, function(eta) {
    m <- max(eta)
    logZ <- m + log(sum(binWidth * exp(eta - m)))
    eta - logZ
  })
}
