
# ------------------------------------------------------------------
# Rebuild eta on the observed bin midpoints from a fit_bayes_logspline()
# result and turn each posterior draw into a splineDensity-style object.
# Observed midpoints: N equally spaced points from zlim_obs[1] to
# zlim_obs[2], with N = nrow(fit$X).
# ------------------------------------------------------------------
#spline_objs_from_fit <- function(fit, threshold = c(FALSE, FALSE), ...) {
#  z_obs <- seq(fit$zlim_obs[1], fit$zlim_obs[2], length.out = nrow(fit$X))
#  eta   <- fit$X %*% t(fit$betaMCMC[fit$keep_idx, , drop = FALSE]) +
#    t(fit$gammaMCMC[fit$keep_idx, , drop = FALSE])
#  objs  <- make_spline_objs(eta, z_obs, threshold = threshold, n_obs = fit$n_eff, ...)
#  attr(objs, "fit_scale") <- fit$fit_scale
#  objs
#}

# ------------------------------------------------------------------
# Posterior draws -> 
# eta of each draw on the bin midpoints -> setupDensityEvaluation()
# ------------------------------------------------------------------
spline_objs_from_fit <- function(fit, threshold = c(TRUE, TRUE)) {
  eta <- fit$X %*% t(fit$betaMCMC[fit$keep_idx, , drop = FALSE]) +      # log density (unnormalized),
    t(fit$gammaMCMC[fit$keep_idx, , drop = FALSE])                      #   midpoints x draws
  lapply(seq_len(ncol(eta)), function(j)
    suppressWarnings(setupDensityEvaluation(eta[, j], fit$z_grid_obs,   # one DWN density object per draw
                                            threshold = threshold)))
}
