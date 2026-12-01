#' BayesB (Meuwissen et al. 2001)
#'
#' Like BayesA but each SNP has probability pi = 1 - prop_nonzero
#' of being exactly zero (mixture with a point mass at zero):
#'   g_j | sigma2_j ~ (1-pi) * delta_0 + pi * N(0, sigma2_j)
#'
#' Variable selection via Metropolis-Hastings on sigma2_j.
#' loglik uses the Woodbury matrix identity to avoid ginv(n x n):
#'   det(V) = vare^n * (1 + gv*sxx/vare)
#'   y'V^-1 y = (syy - gv*sxy^2/(vare+gv*sxx)) / vare
#' The residual ycorr is updated incrementally inside the SNP loop,
#' so the per-iteration cost is O(n*m) instead of O(n*m^2).
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @param n_iter number of MCMC iterations
#' @param burn_in burn-in iterations
#' @param prop_nonzero prior probability of a non-zero effect (1 - pi)
#' @param num_MH number of Metropolis-Hastings cycles per SNP
#' @return list with g_hat, gvar_hat, mu_hat, vare_hat, n_zeroed, samples
bayes_b <- function(X, y, n_iter = 2000, burn_in = 500,
                    prop_nonzero = 0.66, num_MH = 2) {
  
  # ---- 1. Dimensions ----
  n <- nrow(X)
  m <- ncol(X)
  
  # ---- 2. Initial values ----
  g    <- rep(0.01, m)
  mu   <- mean(y)
  gvar <- rep(0.1, m)
  vare <- as.numeric(var(y))
  
  # ---- 3. Storage for MCMC samples ----
  g_store    <- matrix(0, n_iter, m)
  gvar_store <- matrix(0, n_iter, m)
  mu_store   <- numeric(n_iter)
  vare_store <- numeric(n_iter)
  
  # ---- 4. MCMC loop ----
  for (it in 1:n_iter) {
    
    # (a) Update residual variance and intercept
    # Xg is computed once and reused for both updates below.
    Xg   <- as.numeric(X %*% g)
    e    <- y - mu - Xg
    vare <- sum(e^2) / rchisq(1, n - 2)
    mu   <- rnorm(1, mean(y - Xg), sqrt(vare / n))
    
    # (b) Full residual with the UPDATED mu.
    # This is computed only ONCE per iteration; inside the SNP loop
    # it is updated incrementally: ycorr <- ycorr - xj * (newg - g[j]).
    ycorr <- y - mu - Xg
    
    # (c) Update each SNP: MH on sigma2_j + Gibbs on g_j
    for (j in 1:m) {
      xj      <- X[, j]
      ycorr_j <- ycorr + xj * g[j]   # residual without SNP j
      
      # Sufficient statistics for SNP j
      sxx <- sum(xj^2)
      sxy <- sum(xj * ycorr_j)
      syy <- sum(ycorr_j^2)
      
      # Marginal log-likelihood of ycorr_j given sigma2_j = gv
      # (Woodbury form; equivalent to the multivariate normal density
      #  of ycorr_j ~ N(0, gv * xj xj' + vare * I))
      loglik <- function(gv) {
        if (gv < 1e-10) {
          return(-0.5 * n * log(2 * pi * vare) - 0.5 * syy / vare)
        }
        log_det <- n * log(vare) + log(1 + gv * sxx / vare)
        quad    <- (syy - gv * sxy^2 / (vare + gv * sxx)) / vare
        -0.5 * n * log(2 * pi) - 0.5 * log_det - 0.5 * quad
      }
      
      logLH1 <- loglik(gvar[j])   # current state
      logLH0 <- loglik(0)         # zero-variance state
      
      # (d) Metropolis-Hastings: propose "on" or "off" for sigma2_j
      for (kk in 1:num_MH) {
        if (runif(1) < prop_nonzero) {
          gv_new <- 1 / rchisq(1, 4.012)
          logLH2 <- loglik(gv_new)
          if (runif(1) < min(exp(logLH2 - logLH1), 1)) {
            gvar[j] <- gv_new
            logLH1  <- logLH2
          }
        } else {
          if (runif(1) < min(exp(logLH0 - logLH1), 1)) {
            gvar[j] <- 0
            logLH1  <- logLH0
          }
        }
      }
      
      # (e) Update g_j conditional on the (possibly updated) sigma2_j
      if (gvar[j] > 1e-10) {
        mu_j <- sxy / (sxx + vare / gvar[j])
        newg <- rnorm(1, mu_j, sqrt(vare / (sxx + vare / gvar[j])))
      } else {
        newg <- 0
      }
      
      # (f) Incremental residual update (the key speed-up)
      ycorr <- ycorr - xj * (newg - g[j])
      g[j]  <- newg
    }
    
    # (g) Store
    g_store[it, ]    <- g
    gvar_store[it, ] <- gvar
    mu_store[it]     <- mu
    vare_store[it]   <- vare
  }
  
  # ---- 5. Posterior summaries ----
  keep <- (burn_in + 1):n_iter
  list(
    g_hat    = colMeans(g_store[keep, , drop = FALSE]),
    gvar_hat = colMeans(gvar_store[keep, , drop = FALSE]),
    mu_hat   = mean(mu_store[keep]),
    vare_hat = mean(vare_store[keep]),
    n_zeroed = sum(colMeans(gvar_store[keep, , drop = FALSE]) < 1e-4),
    samples  = list(g    = g_store,
                    gvar = gvar_store,
                    mu   = mu_store,
                    vare = vare_store)
  )
}