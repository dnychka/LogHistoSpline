
  # ==================================================================
  # fit_bayes_logspline(): Bayesian log-histospline (LHSpline) with a
  # parametric mean and a Gaussian process (GP) correction.
  #
  # INPUT x: the data on the FITTING scale. The function does not log data.
  #   - original-scale fits (exponential-type tails): pass x as is
  #   - log-scale fits (power-law tails, e.g. paretoI, mixture_gamma_pareto):
  #     pass log(x) (in the simulation_study.R script use z_in)
  #
  # MODEL. Everything is on the standardized scale
  #   u = (z - min z) / R,   R = max z - min z,   so the data span [0, 1].
  #   Bin counts:   y_j ~ Poisson(lambda_j), independent over the N bins
  #   Log mean:     log lambda_j = log(n_eff * binWidth) + eta_j
  #                 (known offset + unnormalized log-density at the bin midpoint)
  #   Log-density:  eta = X beta + gamma
  #     X beta : parametric mean -- 1, u, quadratic, [log term], tail_ramp.
  #              Every column is linear above the 99th sample percentile, so the
  #              fitted tail has a single decay rate (exponential on the fitting
  #              scale; power law in x when the data were logged).
  #     gamma  : GP correction, gamma = Q2B %*% (sigma * a), a ~ N(0, I).
  #              Orthogonal to X (X' gamma = 0) and tapered to exactly 0 above q99,
  #              so it shapes the bulk but never the tail.
  #   Priors:   beta_i ~ N(0, tau_beta), independent;  sigma2 ~ IG(a0, b0).
  #             Same values for every data set
  #
  # MCMC. Each iteration has three updates. None uses Metropolis accept/reject:
  # elliptical slice sampling (ESS) and slice sampling always return a new point,
  # and each update leaves the exact posterior invariant.
  #   1. a      : ESS around a Gaussian approximation of its conditional,
  #               with beta moved together with gamma (shear move)
  #   2. sigma2 : one-dimensional slice sampler on log(sigma) (beta moved with gamma), followed by
  #               an ancillarity–sufficiency interweaving (ASIS) draw. 
  #               sigma is a single scalar with an inverse-gamma prior rather than a Gaussian one, so there is no ellipse to move along.
  #   3. beta   : ESS around the GLM fit given the current gamma
  #
  # OUTPUT. All grids and densities are on the u scale. The back-transform to the
  #   fitting scale z (density / R) and, for log fits, to x (density / x) is done
  #   in the evaluation code (evaluate_quantile.R).
  # ==================================================================

fit_bayes_logspline <- function(x, N = 150, nMCMC = 5000,
                                burn_in_pct = 0.2,
                                expandRange = 1,
                                tau_beta = 100,     # prior variance of every beta (sd 10 on the (0, 1) scale)
                                
                                a0 = 2,             # IG shape on sigma2; > 1 for a finite prior mean
                                b0 = 0.03,          # IG(2, 0.03) 
                                
                                threshold = c(TRUE, FALSE),   # NOT used in the fit; kept so calls match the evaluation code
                                verbose = FALSE,              # print the iteration number every 250 iterations
                                zlim = NULL,                  # optional grid limits on the fitting scale; NULL = from the data
                                
                                fracClip = NULL,    # passed to makeWendlandKernel(); NULL = set from N, expandRange, NThin 
                                NThin = NULL        # spacing between GP kernel centers, in bins; NULL = sample-size rule below
) {
  
  # ---- Argument notes ------------------------------------------------
  # N: number of histogram bins (K in the dissertation text).
  #
  # nMCMC, burn_in_pct: total iterations, and the fraction discarded as burn-in.
  #   All post-burn-in draws are returned; thinning is done in the evaluation code.
  #
  # expandRange: where the grid ends, as a multiple of the data range.
  #   1 (used for all results): the grid ends exactly at the data maximum.
  #   > 1 would add empty bins beyond the maximum. Those zero counts pull the
  #   fitted tail down (a downward bias found earlier), so it is not used.
  #
  # tau_beta = 100: prior variance of each mean coefficient (sd 10). On the (0, 1)
  #   scale this is weakly informative: wide relative to the coefficient values
  #   the data support, but proper. It plays the role of the improper flat prior
  #   on the linear part of the spline in the original LHSpline.
  # --------------------------------------------------------------------
  
  
  burn_in <- floor(nMCMC * burn_in_pct)
  
  # Step 1: histogram on the working scale -- same binning as DWN:
  # N bins with edges exactly at the data minimum and maximum (no padding)
  z <- x[is.finite(x)]
  
  zlim_obs <- range(z)
  
  if( is.null(zlim)){
    zlim <- c(zlim_obs[1], zlim_obs[1] + expandRange * diff(zlim_obs))    # range-based, i.e. 10% of the data's width
  }
  
  brk<-  seq(zlim[1] ,
             zlim[2] ,
             length.out = N + 1)
  
  brk[c(1, N + 1)] <- zlim                          # exact z-scale end points, so hist() counts every point
  
  
  binWidth_z <- (brk[2] - brk[1]) 
  
  histObject <- hist(z, breaks = brk, plot = FALSE)
  
  y <- histObject$counts
  y[min(N, findInterval(zlim_obs[2], brk, rightmost.closed = TRUE))] <- y[min(N, findInterval(zlim_obs[2], brk, rightmost.closed = TRUE))] - 1L   # bin holding the sample maximum
  
  # these are the bin midpoints
  z_grid <- (brk[1:N] + brk[ 2: (N+1)])/2
  n_eff <- sum(y)
  
  # Step 2: polynomial basis and orthogonal complement
  
  # grid midpoints on (0, 1) 
  z_center <- (z_grid - zlim_obs[1]) / diff(zlim_obs)   # data on [0, 1]; grid runs to expandRange
  
  
  binWidth<- z_center[2]- z_center[1]
  
  bw_exp <- rep(binWidth, N)                       # (0, 1) bin width
  
  u_q    <- quantile((z - zlim_obs[1]) / diff(zlim_obs), c(0.90, 0.99), names = FALSE)   # 80th and 90th sample percentiles on (0, 1)
  
  k_tail <- u_q[2]
  
  z_quad <- ifelse(z_center <= k_tail, z_center^2,
                   k_tail^2 + 2 * k_tail * (z_center - k_tail))                         # C1: quadratic below the knot, tangent line above
  
  tail_ramp <- cumsum((pmin(1, pmax(0, (z_center - u_q[1]) / max(u_q[2] - u_q[1], binWidth))))^2 *
                        (3 - 2 * pmin(1, pmax(0, (z_center - u_q[1]) / max(u_q[2] - u_q[1], binWidth))))) * binWidth   # smooth hinge: slope change fades in from q90 to q99
  
  lbound = 0
  
  X <- if (is.finite(lbound) && zlim_obs[1] > lbound) {
    c_log <- (zlim_obs[1] - lbound) / diff(zlim_obs)                            # distance from the support limit to the data minimum, on (0, 1)
    cbind(1, z_center, z_quad,
          ifelse(z_center <= k_tail, log(z_center + c_log),
                 log(k_tail + c_log) + (z_center - k_tail) / (k_tail + c_log)),    # log(z - lbound), tangent line past the knot
          tail_ramp)
  } else cbind(1, z_center, z_quad, tail_ramp)                                   # no known lower limit: no log term
  
  
  p <- ncol(X)
  
  # prior variance per coefficient
  tau_vec <- rep(tau_beta, p)  
  
  
  QR <- qr(X)
  bigQ <- qr.Q(QR, complete = TRUE)
  
  # Q1 <- bigQ[, seq_len(p), drop = FALSE]
  Q2 <- bigQ[, (p + 1):nrow(X), drop = FALSE]
  
  
  # Step 3: GP covariance (Matern or TPS), pinned at the right end and
  # conditioned on X'gamma = 0, so the GP adds only what X cannot represent
  if (is.null(NThin)) NThin <- max(5, round(18 * (1000 / length(z))^(1 / 5)))   # spacing shrinks as n^(-1/5): more kernels as n grows
  
  if (is.null(fracClip)) fracClip <- 1 - (N / expandRange - 3 * NThin) / N     # GP support ends at the data maximum
  
  look <- makeWendlandKernel(z_center, X, fracClip = fracClip, NThin = NThin, overlap = 3 * NThin) # 
  
  B      <- look$GPKernel                                                               # basis functions on the grid (N x m)
  B      <- B * (pmin(1, pmax(0, (u_q[2] - z_center) / max(u_q[2] - u_q[1], binWidth))))^2 *
    (3 - 2 * pmin(1, pmax(0, (u_q[2] - z_center) / max(u_q[2] - u_q[1], binWidth))))   # GP full below q95, fades to 0 at q90
  
  B      <- B[, colSums(B^2) > 0, drop = FALSE]                                 # drop kernels that are zero everywhere after the taper
  B      <- B / sqrt(mean(rowSums((Q2 %*% t(Q2) %*% B)^2)))                     # average prior variance of gamma = 1
  
  vals_k <- rep(1, ncol(B))                                                     # a ~ N(0, I); shape and scale are in B
  
  
  
  vecs_k <- t(Q2) %*% B                                    # in Q2 coordinates (B lies in col(Q2))
  Q2B <- Q2 %*% vecs_k                                       # projected basis Q2 Q2' B, computed once
  
  # Step 4: GLM initialization
  glm_init <- glm(y ~ X - 1+ offset(log(n_eff * bw_exp)), family = poisson())
  #
  beta <- coef(glm_init)
  # expected counts including the offset
  mu_glm <- fitted(glm_init)
  
  # random-walk Metropolis for beta: proposal shaped like the GLM covariance
  # is the inverse Fisher information at the MLE: the shape and correlations of β's likelihood
  V_beta <- vcov(glm_init) # vcov() returns the estimated covariance matrix of the coefficient estimates from a fitted model
  L_beta <- tryCatch(t(chol(V_beta)),                          # lower Cholesky: L L' = Cov(beta_hat)
                     error = function(e) diag(sqrt(pmax(diag(V_beta), 1e-8)), p))  # fallback: diagonal
  
  step_beta <- 2.38 / sqrt(p)                # standard RW scaling for a p-dim Gaussian-like target 
  
  # Step 5: IG prior on the GP sigma2
  
  # the standard continuity correction (Anscombe; Haldane). Adding 0.5 to mu as well keeps the ratio at about 1 when y ~ mu,
  # so bins that already fit well get a residual of about 0
  r0 <- log((y + 0.5) / (mu_glm + 0.5))                     # where the counts sit above/below the X fit, in log units (same as gamma)
  
  c0 <- as.vector(qr.coef(qr(Q2B), r0))
  c0[is.na(c0)] <- 0
  
  if (is.null(b0)) b0 <- m * (a0 - 1)                        # IG mean b0 / (a0 - 1) = m
  
  sigma2 <- b0/(a0-1)                                        # start at the prior mean
  a <- rep(0, ncol(vecs_k))                                  # gamma = 0: chain starts at the GLM fit
  
  tmp <- build_gamma_from_a(a, NULL, Q2B, sigma2 * vals_k)
  u <- tmp$u
  gamma <- tmp$gamma                                         # = B %*% c0
  
  # Step 6: MCMC
  betaMCMC  <- matrix(NA_real_, nMCMC, p)    # keep for interpretability
  gammaMCMC <- matrix(NA_real_, nMCMC, length(y))
  aMCMC <- matrix(NA_real_, nMCMC, length(a))
  sigma2MCMC <- numeric(nMCMC)
  ess_steps_a <- integer(nMCMC)
  ess_steps_beta <- integer(nMCMC)
  acc_beta <- logical(nMCMC)                 # TRUE when the beta proposal was accepted
  
  
  
  lf_beta <- function(b) loglik_counts(b, gamma, X, y, n_eff, bw_exp) - sum(b^2 / (2 * tau_vec)) +
    0.5 * sum(forwardsolve(L_beta, b - beta_ctr)^2)                 # Gaussian factor centered at the GLM fit given gamma
  
  H_w <- solve(crossprod(X * mu_glm, X), t(X * mu_glm))   # p x N: GLM-weighted regression onto X; used only to move beta with a (prior unchanged)
  #H_w <- solve(crossprod(X * (y + 0.5), X), t(X * (y + 0.5)))   # weights from the observed counts (sampler only; prior unchanged)
  Q2B_s <- Q2B - X %*% (H_w %*% Q2B)          # GP basis minus its GLM-weighted X part: what a move in a changes in eta
  
  for (k in seq_len(nMCMC)) {
    if (verbose && k %% 250 == 0) cat(k, "")
    
    # a ~ N(0, I): sigma is outside a now
    G_a  <- sweep(Q2B_s, 2, sqrt(sigma2 * vals_k), "*")                           # eta = X theta + G_a a in this step
    mu   <- n_eff * bw_exp * exp(as.vector(X %*% (beta + H_w %*% gamma)))          # expected counts at a = 0, theta held fixed
    R_a  <- chol(crossprod(G_a * mu, G_a) + diag(length(a)))                       # R'R = G'WG + I: precision of the approximation
    m_a  <- as.vector(backsolve(R_a, forwardsolve(t(R_a), crossprod(G_a, y - mu))))  # its mean: one Newton step from a = 0
    lf_a <- function(a_val, beta_val, gamma_val)
      loglik_counts(beta_val, gamma_val, X, y, n_eff, bw_exp) - sum(beta_val^2 / (2 * tau_vec)) -
      sum(a_val^2) / 2 + 0.5 * sum((R_a %*% (a_val - m_a))^2)                     # exact target / N(a; m_a, (R'R)^-1)
    nu    <- as.vector(backsolve(R_a, rnorm(length(a))))                           # ~ N(0, (R'R)^-1)
    logy  <- lf_a(a, beta, gamma) + log(runif(1))
    theta <- runif(1, 0, 2 * pi)
    theta_min <- theta - 2 * pi
    theta_max <- theta
    n_try <- 0L
    repeat {
      n_try <- n_try + 1L
      a_prop      <- m_a + (a - m_a) * cos(theta) + nu * sin(theta)
      gamma_prop  <- as.vector(Q2B %*% (sqrt(sigma2 * vals_k) * a_prop))
      beta_prop   <- as.vector(beta - H_w %*% (gamma_prop - gamma))                # same shift as before
      loglik_prop <- lf_a(a_prop, beta_prop, gamma_prop)
      if (is.finite(loglik_prop) && loglik_prop >= logy) { a <- a_prop; gamma <- gamma_prop; beta <- beta_prop; break }
      if (theta < 0) theta_min <- theta else theta_max <- theta
      theta <- runif(1, theta_min, theta_max)
    }
    
    
    ess_steps_a[k] <- n_try
    
    
    log_post_ls <- function(ls) {
      gamma_prop <- as.vector(Q2B %*% (exp(ls) * sqrt(vals_k) * a))
      beta_prop  <- as.vector(beta - H_w %*% (gamma_prop - gamma))                 # beta moves with gamma, as in the a step
      loglik_counts(beta_prop, gamma_prop, X, y, n_eff, bw_exp) - sum(beta_prop^2 / (2 * tau_vec)) -
        2 * a0 * ls - b0 * exp(-2 * ls)                                            # IG prior on sigma2 = exp(2 ls), incl. Jacobian
    }
    sigma2     <- exp(2 * slice_1d(0.5 * log(sigma2), log_post_ls))
    gamma_prop <- as.vector(Q2B %*% (sqrt(sigma2 * vals_k) * a))
    beta       <- as.vector(beta - H_w %*% (gamma_prop - gamma))
    gamma      <- gamma_prop
    # interweaving (ASIS): c_coef = sqrt(sigma2) * a is held fixed, so gamma (and beta) do not change
    c_coef <- sqrt(sigma2) * a
    sigma2 <- draw_sigma2(c_coef, a0, b0)
    a      <- c_coef / sqrt(sigma2)
    
    
    beta_ctr <- as.vector(coef(glm_init) - H_w %*% gamma)          # GLM fit given the current gamma (first order)
    
    nu    <- as.vector(L_beta %*% rnorm(p))                                     # ~ N(0, V_beta)
    logy  <- lf_beta(beta) + log(runif(1))
    theta <- runif(1, 0, 2 * pi)
    theta_min <- theta - 2 * pi
    theta_max <- theta
    n_try <- 0L
    repeat {
      n_try <- n_try + 1L
      #  beta_prop   <- as.vector(coef(glm_init) + (beta - coef(glm_init)) * cos(theta) + nu * sin(theta))
      beta_prop   <- as.vector(beta_ctr + (beta - beta_ctr) * cos(theta) + nu * sin(theta))
      loglik_prop <- lf_beta(beta_prop)
      if (is.finite(loglik_prop) && loglik_prop >= logy) { beta <- beta_prop; break }
      if (theta < 0) theta_min <- theta else theta_max <- theta
      theta <- runif(1, theta_min, theta_max)
    }
    ess_steps_beta[k] <- n_try
    
    
    betaMCMC[k, ] <- beta
    gammaMCMC[k, ] <- gamma
    aMCMC[k, ] <- a
    sigma2MCMC[k] <- sigma2
  }
  
  
  idx <- (burn_in + 1):nMCMC
  
  eta_draws_z <- X %*% t(betaMCMC[idx, , drop = FALSE]) +              # log density (unnormalized),
    t(gammaMCMC[idx, , drop = FALSE])                                  #   midpoints x draws
  
  # inside_obs <- as.numeric(z_grid >= zlim_obs[1] & z_grid <= zlim_obs[2])
  inside_obs <- as.numeric(z_center <= 1)
  log_density_draws_z <- normalize_log_density_draws(eta_draws_z, binWidth)
  
  density_draws_z <- exp(log_density_draws_z)
  
  # Posterior point estimate: pointwise posterior MEAN OF THE LOG DENSITY,
  # renormalized to integrate to 1 (exp(E[log f]) / constant).
  post_log_density_z <- as.vector(normalize_log_density_draws(
    matrix(rowMeans(log_density_draws_z), ncol = 1), binWidth))
  
  post_density_z <- exp(post_log_density_z)
  post_density_x <- post_density_z
  #post_density_x <- exp(post_log_density_x)
  
  # posterior predictive density (mean of densities), kept for comparison only
  density_draws_x <- density_draws_z
  x_grid <- z_grid
  pred_density_z <- rowMeans(density_draws_z)
  pred_density_x <- rowMeans(density_draws_x)
  
  
 out<-  list(
    z_grid = z_grid,
    x_grid = z_center,
    brk = (brk - zlim_obs[1]) / diff(zlim_obs),
    binWidth = binWidth,
    y = y,
    n_eff = n_eff,
    z_center = z_center,
    X = X,
    Q2 = Q2,
    vals_k = vals_k,
    vecs_k = vecs_k,
    burn_in = burn_in,
    keep_idx = idx,
    inside_obs = inside_obs,
    zlim_obs = zlim_obs,
    # draws
    density_draws_z = density_draws_z,
    density_draws_x = density_draws_x,
    log_density_draws_z = log_density_draws_z,
    
    # posterior point estimate (mean of log density, renormalized)
    post_density_z     = post_density_z,
    post_density_x     = post_density_x,
    post_log_density_z = post_log_density_z,
    
    
    # posterior predictive (mean of densities)
    pred_density_z = pred_density_z,
    pred_density_x = pred_density_x,
    
    z_grid_obs = z_center,   # bin midpoints of the fitting grid
    brk_obs    = (brk - zlim_obs[1]) / diff(zlim_obs),      # bin edges of the fitting grid (data min ... data max)
    
    # MCMCs
    betaMCMC = betaMCMC,
    gammaMCMC = gammaMCMC,
    aMCMC = aMCMC,
    sigma2MCMC = sigma2MCMC,
    
    # ESS steps
    ess_steps_a = ess_steps_a,
    ess_steps_beta = ess_steps_beta,
    acc_beta = acc_beta,
    #######################################################
    ## DWN add ons for output reporting
    #######################################################
    burn_in_pct = burn_in_pct ,
    expandRange = expandRange ,
    tau_beta = tau_beta,     # prior variance of every beta (sd 10 on the (0, 1) scale)
    a0 = a0,           # IG shape on sigma2; > 1 for a finite prior mean
    b0 = b0,          # IG(2, 0.03) 
    threshold = threshold,   # NOT used in the fit; kept so calls match the evaluation code
    zlim = zlim,                  # optional grid limits on the fitting scale; NULL = from the data
    fracClip =fracClip ,    # passed to makeWendlandKernel(); NULL = set from N, expandRange, NThin 
    NThin = NThin 
  )
 
  return(out)
}

