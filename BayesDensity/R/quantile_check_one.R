

# ------------------------------------------------------------------
# One fit -> one row per quantile level.
# Posterior quantiles are computed on the FIT SCALE (log x for log fits).
#   scale                 : "log" or "identity"
#   q_true                : true quantile (x scale)
#   est_mean / est_median : posterior mean / median quantile on the fit scale,
#                           back-transformed to x (log fits: exp(mean of log q))
#   ci_lower / ci_upper   : 95% credible interval (x scale)
#   sample_q              : empirical quantile of the data (baseline)
#   lhs_q                 : original LHSpline quantile (package code, same data/scale)
#   mle_q / misspec_q     : correct-family / misspecified MLE quantile (x scale)
#   pct_*                 : exact % difference on x
#   dlog_*                : exact difference in log x (log fits only)
#   n_inf                 : posterior draws dropped for non-finite quantiles
#   thin                  : use every thin-th posterior draw
# ------------------------------------------------------------------

quantile_check_one <- function(fit, x, dist_name, par_set, rep,
                               probs = QUANT_PROBS, thin = 5, level = 0.95) {
  log_fit <- identical(fit$fit_scale, "log")
  to_f    <- if (log_fit) log else identity          # x scale   -> fit scale
  from_f  <- if (log_fit) exp else identity          # fit scale -> x scale
  
  # exact percent difference on x (inputs on the fit scale)
  pct  <- function(est_f, ref_f) 100 * (from_f(est_f) - from_f(ref_f)) / from_f(ref_f)
  # exact difference in log x (log fits only)
  dlog <- function(est_f, ref_f) if (log_fit) est_f - ref_f else rep(NA_real_, length(est_f))
  # absolute error on the fit scale, used only to decide which method is closer
  ferr <- function(est_f, ref_f) if (log_fit) abs(est_f - ref_f) else abs(est_f - ref_f) / abs(ref_f)
  
  # data on the fit scale's support (positive for log fits)
  xs <- if (log_fit) x[is.finite(x) & x > 0] else x[is.finite(x)]
  
  # make sure x is exactly the dataset this fit was built from
  zr <- range(to_f(xs))
  stopifnot(
    "data/fit mismatch: sample size" = fit$n_eff == length(xs),
    "data/fit mismatch: minimum"     = isTRUE(all.equal(fit$zlim_obs[1], zr[1])),
    "data/fit mismatch: maximum"     = isTRUE(all.equal(fit$zlim_obs[2], zr[2]))
  )
  
  fit$keep_idx <- fit$keep_idx[seq(1, length(fit$keep_idx), by = thin)]
  thr  <- default_threshold(dist_name, fit$fit_scale)
  
  # quantile of the density at the posterior mean of eta 
  # eta is linear in beta and gamma, so its posterior mean is X mean(beta) + mean(gamma)
  eta_hat  <- as.vector(fit$X %*% colMeans(fit$betaMCMC[fit$keep_idx, , drop = FALSE]) +
                          colMeans(fit$gammaMCMC[fit$keep_idx, , drop = FALSE]))
  obj_hat  <- suppressWarnings(setupDensityEvaluation(eta_hat, fit$z_grid_obs, threshold = thr))
  etahat_f <- if (!thr[2] && obj_hat$aTail[2] >= 0) rep(NA_real_, length(probs)) else
    as.numeric(LHSpline::qsplineDensity(obj_hat, probs))              # fit scale
  
  objs <- spline_objs_from_fit(fit, threshold = thr)
  if (length(objs) == 0) stop("no posterior draws could be built")
  
  # with a free right tail, setupDensityEvaluation needs a decreasing end slope;
  # draws with a non-negative end slope give a non-decaying tail -> dropped
  rising    <- !thr[2] & sapply(objs, function(o) o$aTail[2] >= 0)
  n_dropped <- sum(rising)
  
  # per-draw quantiles ON THE FIT SCALE, with the LHSpline quantile function
  Qf <- sapply(seq_along(objs), function(j)
    if (rising[j]) rep(NA_real_, length(probs))
    else as.numeric(LHSpline::qsplineDensity(objs[[j]], probs)))       # probs x draws
  if (is.null(dim(Qf))) Qf <- matrix(Qf, nrow = length(probs))
  
  # drop and count draws whose quantiles are non-finite
  bad   <- apply(Qf, 2, function(v) any(!is.finite(v)))
  n_inf <- sum(bad)
  Qf    <- Qf[, !bad, drop = FALSE]
  if (ncol(Qf) == 0) stop("all posterior draws gave non-finite quantiles")
  
  alpha  <- (1 - level) / 2
  q_true <- true_quantile(dist_name, par_set, probs)              # x scale
  true_f <- to_f(q_true)                                           # fit scale
  
  # NEW: common scale for all distributions -- error on the fit scale in % of the true IQR
  #      (location- and scale-free, so exponential and log-Pareto are directly comparable)
  iqr_f <- diff(to_f(true_quantile(dist_name, par_set, c(0.25, 0.75))))   # NEW: true IQR, fit scale
  ierr  <- function(est_f, ref_f) 100 * (est_f - ref_f) / iqr_f           # NEW
  
  # empirical quantile computed on the fit scale
  sample_f <- unname(quantile(to_f(xs), probs, type = 8))
  
  est_mean_f   <- rowMeans(Qf)
  est_median_f <- apply(Qf, 1, median)
  ci_lower_f   <- apply(Qf, 1, quantile, probs = alpha)
  ci_upper_f   <- apply(Qf, 1, quantile, probs = 1 - alpha)
  
  out <- data.frame(
    dist_name  = dist_name,
    rep        = rep,
    prob       = probs,
    scale      = if (log_fit) "log" else "identity",
    q_true     = q_true,
    iqr_f      = iqr_f,                                            # NEW: true IQR used for scaling
    est_mean   = from_f(est_mean_f),
    est_median = from_f(est_median_f),
    ci_lower   = from_f(ci_lower_f),
    ci_upper   = from_f(ci_upper_f),
    sample_q   = from_f(sample_f),
    n_draws    = ncol(Qf),
    n_dropped  = n_dropped,
    n_inf      = n_inf
  )
  
  # original log-histospline (LHSpline package code only),
  # fitted to the same data on the same scale as our model (log x for log fits)
  lhs_f <- tryCatch(
    as.numeric(LHSpline::qsplineDensity(
      LHSpline::splineDensity(to_f(xs), threshold = thr), probs)),
    error = function(e) rep(NA_real_, length(probs)))
  out$lhs_q         <- from_f(lhs_f)
  out$pct_diff_lhs  <- pct(lhs_f, true_f)
  out$dlog_diff_lhs <- dlog(lhs_f, true_f)
  out$iqr_diff_lhs  <- ierr(lhs_f, true_f)                         # NEW
  
  # exact % difference on x
  out$pct_diff        <- pct(est_mean_f,   true_f)
  out$pct_diff_med    <- pct(est_median_f, true_f)
  out$pct_diff_sample <- pct(sample_f,     true_f)
  # exact difference in log x (log fits)
  out$dlog_diff        <- dlog(est_mean_f,   true_f)
  out$dlog_diff_med    <- dlog(est_median_f, true_f)
  out$dlog_diff_sample <- dlog(sample_f,     true_f)
  # NEW: % of the true IQR on the fit scale (comparable across distributions)
  out$iqr_diff         <- ierr(est_mean_f,   true_f)               # NEW
  out$iqr_diff_med     <- ierr(est_median_f, true_f)               # NEW
  out$iqr_diff_sample  <- ierr(sample_f,     true_f)               # NEW
  
  out$etahat_q         <- from_f(etahat_f)
  out$pct_diff_etahat  <- pct(etahat_f, true_f)
  out$dlog_diff_etahat <- dlog(etahat_f, true_f)
  out$iqr_diff_etahat  <- ierr(etahat_f, true_f)                   # NEW
  
  out$covered      <- true_f >= ci_lower_f & true_f <= ci_upper_f
  out$ci_width_pct <- 100 * (out$ci_upper - out$ci_lower) / q_true    # exact, x scale
  out$ci_width_iqr <- 100 * (ci_upper_f - ci_lower_f) / iqr_f         # NEW: CI width, % of true IQR (fit scale)
  
  # parametric comparisons
  mq <- tryCatch(mle_quantiles(dist_name, x, probs),
                 error = function(e) rep(NA_real_, length(probs)))
  ms <- tryCatch(misspec_quantiles(dist_name, x, probs),
                 error = function(e) list(q = rep(NA_real_, length(probs)),
                                          family = NA_character_))
  mle_f <- to_f(mq)
  mis_f <- to_f(ms$q)
  out$mle_q          <- mq
  out$misspec_q      <- ms$q
  out$misspec_family <- ms$family
  
  # each vs truth: exact % on x, and exact difference in log x
  out$pct_diff_mle      <- pct(mle_f, true_f)
  out$pct_diff_misspec  <- pct(mis_f, true_f)
  out$dlog_diff_mle     <- dlog(mle_f, true_f)
  out$dlog_diff_misspec <- dlog(mis_f, true_f)
  out$iqr_diff_mle      <- ierr(mle_f, true_f)                     # NEW
  out$iqr_diff_misspec  <- ierr(mis_f, true_f)                     # NEW
  
  # our model (posterior mean quantile) relative to each MLE, exact % on x
  out$pct_model_vs_mle     <- pct(est_mean_f, mle_f)
  out$pct_model_vs_misspec <- pct(est_mean_f, mis_f)
  out$iqr_model_vs_mle     <- ierr(est_mean_f, mle_f)              # NEW: % of true IQR, fit scale
  out$iqr_model_vs_misspec <- ierr(est_mean_f, mis_f)              # NEW
  
  # TRUE when our model is closer to the true quantile, judged on the fit scale
  out$closer_than_mle     <- ferr(est_mean_f, true_f) < ferr(mle_f, true_f)
  out$closer_than_misspec <- ferr(est_mean_f, true_f) < ferr(mis_f, true_f)
  
  out
}
