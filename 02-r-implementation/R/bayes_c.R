#' BayesC (Habier et al. 2011)
#'
#' Like BayesB but all active SNPs share ONE common variance:
#'   g_j | delta_j, sigma2_g ~ (1-pi)*delta_0 + pi*N(0, sigma2_g)
#'   sigma2_g ~ Inv-chi2(nu, S)   (scalar, not per-SNP)
#'
#' Because sigma2_g is shared, the marginal likelihood only takes two
#' values (active vs zero) and the Gibbs sampler is exact (no MH).
#' loglik uses the Woodbury identity for O(n) cost, and the residual
#' ycorr is updated incrementally inside the SNP loop, so the
#' per-iteration cost is O(n*m) instead of O(n*m^2).
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @param n_iter number of MCMC iterations
#' @param burn_in burn-in iterations
#' @param pi prior probability that a SNP has zero effect
#' @param prior character: "Meuwissen", "Xu", "TeBraak"
#' @return list with g_hat, delta_hat, gvar_hat, mu_hat, vare_hat,
#'              n_nonzero, samples
bayes_c <- function(X, y, n_iter = 2000, burn_in = 500,
                    pi = 0.34, prior = "Meuwissen") {
  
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
  g     <- rep(0, m)
  delta <- rbinom(m, 1, 1 - pi)     # 1 = active, 0 = zero
  mu    <- mean(y)
  gvar  <- var(y) / m               # SHARED variance (scalar)
  vare  <- var(y)
  
  # ---- 4. Storage for MCMC samples ----
  g_store     <- matrix(0, n_iter, m)
  delta_store <- matrix(0, n_iter, m)
  gvar_store  <- numeric(n_iter)    # scalar per iteration
  mu_store    <- numeric(n_iter)
  vare_store  <- numeric(n_iter)
  
  # ---- 5. MCMC loop ----
  for (it in 1:n_iter) {
    
    # (a) Update residual variance and intercept
    # Xg is computed once and reused for both updates below.
    Xg   <- as.numeric(X %*% g)
    e    <- y - mu - Xg
    vare <- sum(e^2) / rchisq(1, n - 2)
    mu   <- rnorm(1, mean(y - Xg), sqrt(vare / n))
    
    # (b) Update shared sigma2_g from all active SNPs
    k <- sum(delta)
    if (k > 0) {
      gvar <- (S + sum(g[delta == 1]^2)) / rchisq(1, nu + k)
    }
    
    # (c) Full residual with the UPDATED mu (computed once per iteration)
    ycorr <- y - mu - Xg
    
    # (d) Update each SNP: delta_j (Gibbs) + g_j (Gibbs)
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
      
      # Probability SNP j is active (numerically stable softmax)
      log1 <- log(1 - pi) + loglik(gvar)
      log0 <- log(pi)     + loglik(0)
      m1   <- max(log1, log0)
      p1   <- exp(log1 - m1) / (exp(log1 - m1) + exp(log0 - m1))
      delta[j] <- rbinom(1, 1, p1)
      
      # Update g_j conditional on the (possibly updated) delta_j
      if (delta[j] == 1) {
        mu_j <- sxy / (sxx + vare / gvar)
        newg <- rnorm(1, mu_j, sqrt(vare / (sxx + vare / gvar)))
      } else {
        newg <- 0
      }
      
      # Incremental residual update
      ycorr <- ycorr - xj * (newg - g[j])
      g[j]  <- newg
    }
    
    # (e) Store
    g_store[it, ]     <- g
    delta_store[it, ] <- delta
    gvar_store[it]    <- gvar
    mu_store[it]      <- mu
    vare_store[it]    <- vare
  }
  
  # ---- 6. Posterior summaries ----
  keep <- (burn_in + 1):n_iter
  list(
    g_hat     = colMeans(g_store[keep, , drop = FALSE]),
    delta_hat = colMeans(delta_store[keep, , drop = FALSE]),
    gvar_hat  = mean(gvar_store[keep]),
    mu_hat    = mean(mu_store[keep]),
    vare_hat  = mean(vare_store[keep]),
    n_nonzero = sum(colMeans(delta_store[keep, , drop = FALSE]) > 0.5),
    samples   = list(g     = g_store,
                     delta = delta_store,
                     gvar  = gvar_store,
                     mu    = mu_store,
                     vare  = vare_store)
  )
}