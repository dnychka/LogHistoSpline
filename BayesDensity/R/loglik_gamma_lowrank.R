
# Internal helper: log-likelihood as a function of low-rank coefficients a.
# Used inside the gamma/a elliptical slice sampler.
loglik_gamma_lowrank <- function(a, beta, X, y, Q2, vecs_k, vals_k,
                              #   n_eff, binWidth, inside_obs = NULL) {
                                 n_eff, binWidth) {
  #tmp <- build_gamma_from_a(a, Q2, vecs_k, vals_k, inside_obs)
  tmp <- build_gamma_from_a(a, Q2, vecs_k, vals_k)
  loglik_counts(beta, tmp$gamma, X, y, n_eff, binWidth)
}
