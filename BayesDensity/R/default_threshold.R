
# ------------------------------------------------------------------
# Tail settings passed to make_spline_objs() (index 1 = left, 2 = right).
# Left: always hard (no mass below the data minimum), matching
#   extend_eta_tails(); small values are handled separately.
# Right: set to hard, to fit to data only
# ------------------------------------------------------------------
default_threshold <- function(dist_name, fit_scale) {
  c(TRUE, FALSE)
}
