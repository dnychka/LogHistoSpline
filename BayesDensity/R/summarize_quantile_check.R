

# ------------------------------------------------------------------
# Summary: one row per distribution x quantile
#   *pct*  : exact % difference on x (all fits)
#   *dlog* : exact difference in log x (log fits; NA for x-scale fits)
#   *iqr*  : error on the fit scale in % of the true IQR (comparable across distributions)  # NEW
#   *_med  : based on the posterior MEDIAN quantile per replicate
#            (robust to a few posterior draws with near-flat tails)
# ------------------------------------------------------------------
summarize_quantile_check <- function(qc) {
  mean_na   <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
  median_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
  
  qc |>
    dplyr::group_by(dist_name, prob) |>
    dplyr::summarise(
      scale               = dplyr::first(scale),
      q_true              = dplyr::first(q_true),
      iqr_f               = dplyr::first(iqr_f),                 # NEW: true IQR on the fit scale
      
      # posterior MEAN quantile
      est_mean            = mean(est_mean),
      mean_pct_diff       = mean(pct_diff),              # signed: + over, - under
      median_pct_diff     = median(pct_diff),
      sd_pct_diff         = sd(pct_diff),
      mean_abs_pct_diff   = mean(abs(pct_diff)),
      mean_dlog_diff      = mean_na(dlog_diff),
      mean_iqr_diff       = mean(iqr_diff),                      # NEW
      median_iqr_diff     = median(iqr_diff),                    # NEW
      sd_iqr_diff         = sd(iqr_diff),                        # NEW
      mean_abs_iqr_diff   = mean(abs(iqr_diff)),                 # NEW
      
      # posterior MEDIAN quantile
      est_median          = median(est_median),
      mean_pct_diff_med   = mean(pct_diff_med),
      median_pct_diff_med = median(pct_diff_med),
      median_abs_pct_med  = median(abs(pct_diff_med)),
      median_dlog_diff_med = median_na(dlog_diff_med),
      mean_iqr_diff_med   = mean(iqr_diff_med),                  # NEW
      median_iqr_diff_med = median(iqr_diff_med),                # NEW
      median_abs_iqr_med  = median(abs(iqr_diff_med)),           # NEW
      
      # NEW: quantile of the posterior-mean eta vs truth
      etahat_pct_diff      = mean_na(pct_diff_etahat),           # NEW
      etahat_median_pct    = median_na(pct_diff_etahat),         # NEW
      etahat_dlog_diff     = mean_na(dlog_diff_etahat),          # NEW
      etahat_iqr_diff      = mean_na(iqr_diff_etahat),           # NEW
      etahat_median_iqr    = median_na(iqr_diff_etahat),         # NEW
      n_etahat_failed      = sum(is.na(etahat_q)),               # NEW
      
      # original LHSpline vs truth
      lhs_pct_diff         = mean_na(pct_diff_lhs),
      lhs_median_pct       = median_na(pct_diff_lhs),
      lhs_abs_pct          = mean_na(abs(pct_diff_lhs)),
      lhs_dlog_diff        = mean_na(dlog_diff_lhs),
      lhs_iqr_diff         = mean_na(iqr_diff_lhs),              # NEW
      lhs_median_iqr       = median_na(iqr_diff_lhs),            # NEW
      lhs_abs_iqr          = mean_na(abs(iqr_diff_lhs)),         # NEW
      n_lhs_failed         = sum(is.na(lhs_q)),
      
      # correct-family MLE vs truth
      mle_pct_diff         = mean(pct_diff_mle, na.rm = TRUE),
      mle_median_pct       = median(pct_diff_mle, na.rm = TRUE),
      mle_abs_pct          = mean(abs(pct_diff_mle), na.rm = TRUE),
      mle_dlog_diff        = mean_na(dlog_diff_mle),
      mle_iqr_diff         = mean_na(iqr_diff_mle),              # NEW
      mle_median_iqr       = median_na(iqr_diff_mle),            # NEW
      mle_abs_iqr          = mean_na(abs(iqr_diff_mle)),         # NEW
      
      # misspecified MLE vs truth
      misspec_family       = misspec_family[!is.na(misspec_family)][1],
      misspec_pct_diff     = mean(pct_diff_misspec, na.rm = TRUE),
      misspec_median_pct   = median(pct_diff_misspec, na.rm = TRUE),
      misspec_abs_pct      = mean(abs(pct_diff_misspec), na.rm = TRUE),
      misspec_dlog_diff    = mean_na(dlog_diff_misspec),
      misspec_iqr_diff     = mean_na(iqr_diff_misspec),          # NEW
      misspec_median_iqr   = median_na(iqr_diff_misspec),        # NEW
      misspec_abs_iqr      = mean_na(abs(iqr_diff_misspec)),     # NEW
      
      # our model vs each MLE
      model_vs_mle_pct     = mean(pct_model_vs_mle, na.rm = TRUE),
      model_vs_misspec_pct = mean(pct_model_vs_misspec, na.rm = TRUE),
      model_vs_mle_iqr     = mean_na(iqr_model_vs_mle),          # NEW
      model_vs_misspec_iqr = mean_na(iqr_model_vs_misspec),      # NEW
      win_vs_mle           = mean(closer_than_mle, na.rm = TRUE),      # share of reps we're closer
      win_vs_misspec       = mean(closer_than_misspec, na.rm = TRUE),
      n_mle_failed         = sum(is.na(mle_q)),
      
      # baseline: empirical quantile of the data
      sample_pct_diff     = mean(pct_diff_sample),
      sample_median_pct   = median(pct_diff_sample),
      sample_abs_pct      = mean(abs(pct_diff_sample)),
      sample_dlog_diff    = mean_na(dlog_diff_sample),
      sample_iqr_diff     = mean(iqr_diff_sample),               # NEW
      sample_median_iqr   = median(iqr_diff_sample),             # NEW
      sample_abs_iqr      = mean(abs(iqr_diff_sample)),          # NEW
      
      coverage            = mean(covered),
      ci_width_pct        = mean(ci_width_pct),
      median_ci_width_pct = median(ci_width_pct),
      ci_width_iqr        = mean(ci_width_iqr),                  # NEW
      median_ci_width_iqr = median(ci_width_iqr),                # NEW
      draws_dropped       = sum(n_dropped),
      draws_inf           = sum(n_inf),
      n_reps              = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      direction = dplyr::case_when(
        abs(median_pct_diff_med) < 5 ~ "on target (<5%)",
        median_pct_diff_med > 0      ~ "over",
        TRUE                         ~ "under"),
      direction_iqr = dplyr::case_when(                          # NEW: same rule on the IQR scale
        abs(median_iqr_diff_med) < 5 ~ "on target (<5% IQR)",
        median_iqr_diff_med > 0      ~ "over",
        TRUE                         ~ "under"))
}
