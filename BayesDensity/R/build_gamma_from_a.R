# Internal helper: map low-rank coefficients a into the full gamma vector.
#build_gamma_from_a <- function(a, Q2, vecs_k, vals_k, inside_obs = NULL) {
build_gamma_from_a <- function(a, Q2, vecs_k, vals_k) {
  u <- as.vector(vecs_k %*% (sqrt(vals_k) * a))
  
  # Optional boundary mask. If inside_obs is 1 inside the observed z range
  # and 0 outside, this turns off the GP deviation in the extrapolation
  # region so tail behavior is controlled by the polynomial basis.
 
  # if (!is.null(inside_obs)) {
  #  gamma <- gamma * inside_obs
#  }
  gamma <- if (is.null(Q2)) u else as.vector(Q2 %*% u)     # Q2 = NULL: no projection (gamma = B a)
  list(u = u, gamma = gamma)
}
