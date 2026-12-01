#' BayesA (Meuwissen et al. 2001)
#'
#' Each SNP has its own variance with an inverse-chi-square prior:
#'   g_j  ~ N(0, sigma2_j)
#'   sigma2_j ~ Inv-chi2(nu, S)
#'
#' Gibbs sampler, fully conditional updates, no variable selection.
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @param n_iter number of MCMC iterations
#' @param burn_in burn-in iterations (discarded)
#' @param prior character: "Meuwissen" (nu=4.012, S=0.002),
#'                       "Xu" (nu=1, S=0),
#'                       "TeBraak" (nu=0.998, S=0)
#' @return list with g_hat, gvar_hat, mu_hat, vare_hat, samples
bayes_a <- function(X, y, n_iter = 2000, burn_in = 500,
                    prior = "Meuwissen") {
  
  # ---- 1. Dimensions ----
  n <- nrow(X)
  m <- ncol(X)
  
  # ---- 2. Prior hyperparameters ----
  prior_params <- switch(prior,
                         Meuwissen = list(nu = 4.012, S = 0.002),
                         Xu        = list(nu = 1,     S = 0),
                         TeBraak   = list(nu = 0.998, S = 0)
  )
  nu <- prior_params$nu
  S  <- prior_params$S
  
  # ---- 3. Initial values ----
  # These are just starting points for the MCMC chain;
  # the posterior does not depend on them after burn-in.
  g    <- rep(0.01, m)      # SNP effects
  mu   <- mean(y)           # intercept
  gvar <- rep(0.1, m)       # per-SNP variances
  vare <- var(y)            # residual variance
  
  # ---- 4. Storage for MCMC samples ----
  g_store    <- matrix(0, n_iter, m)
  gvar_store <- matrix(0, n_iter, m)
  mu_store   <- numeric(n_iter)
  vare_store <- numeric(n_iter)
  
  # ---- 5. MCMC loop ----
  for (it in 1:n_iter) {
    
    # (a) Update residual variance: vare | rest ~ Inv-chi2(n-2, sum(e^2))
    e    <- as.numeric(y - mu - X %*% g)
    vare <- sum(e^2) / rchisq(1, n - 2)
    
    # (b) Update intercept: mu | rest ~ N(mean(y - Xg), vare/n)
    mu <- rnorm(1, mean(y - X %*% g), sqrt(vare / n))
    
    # (c) Update each SNP variance: sigma2_j | g_j ~ Inv-chi2(nu+1, S + g_j^2)
    gvar <- pmax((S + g^2) / rchisq(m, nu + 1), 1e-10)
    
    # (d) Update each SNP effect via Gibbs with incremental residual update
    ycorr <- as.numeric(y - mu - X %*% g)
    for (j in 1:m) {
      xj      <- X[, j]
      ycorr_j <- ycorr + xj * g[j]              # residual without SNP j
      rhs     <- sum(xj * ycorr_j)              # xj' ycorr_j
      lhs     <- sum(xj^2) + vare / gvar[j]     # xj'xj + vare/gvar_j
      newg    <- rnorm(1, rhs / lhs, sqrt(vare / lhs))
      ycorr   <- ycorr - xj * (newg - g[j])     # incremental update
      g[j]    <- newg
    }
    
    # (e) Store the current state
    g_store[it, ]    <- g
    gvar_store[it, ] <- gvar
    mu_store[it]     <- mu
    vare_store[it]   <- vare
  }
  
  # ---- 6. Posterior summaries (drop burn-in) ----
  keep <- (burn_in + 1):n_iter
  list(
    g_hat    = colMeans(g_store[keep, , drop = FALSE]),
    gvar_hat = colMeans(gvar_store[keep, , drop = FALSE]),
    mu_hat   = mean(mu_store[keep]),
    vare_hat = mean(vare_store[keep]),
    samples  = list(g    = g_store,
                    gvar = gvar_store,
                    mu   = mu_store,
                    vare = vare_store)
  )
}