#' BayesD (Dirichlet process prior on SNP variances)
#'
#' Generalisation of BayesC: active SNPs are assigned to one of K
#' variance clusters with Dirichlet-distributed mixture weights.
#'
#'   sigma2_j in {v_1, ..., v_K}
#'   (w_1, ..., w_K) ~ Dirichlet(alpha/K, ..., alpha/K)
#'
#' K = 1 recovers BayesC. K = m recovers BayesA.
#' BayesD is the finite-K approximation to the Dirichlet process.
#' The residual ycorr is updated incrementally inside the SNP loop,
#' so the per-iteration cost is O(n*m) instead of O(n*m^2).
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @param n_iter number of MCMC iterations
#' @param burn_in burn-in iterations
#' @param pi prior probability that a SNP is zero
#' @param K number of variance clusters
#' @param alpha Dirichlet concentration parameter
#' @param prior character: "Meuwissen", "Xu", "TeBraak"
#' @return list with g_hat, delta_hat, v_hat, w_hat, mu_hat,
#'              vare_hat, n_nonzero, samples
bayes_d <- function(X, y, n_iter = 2000, burn_in = 500,
                    pi = 0.34, K = 3, alpha = 1,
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
  g     <- rep(0, m)
  delta <- rbinom(m, 1, 1 - pi)
  cls   <- sample(1:K, m, replace = TRUE)   # cluster assignment
  v     <- rep(var(y) / m, K)                # variance per cluster
  w     <- rep(1 / K, K)                     # mixture weights
  mu    <- mean(y)
  vare  <- var(y)
  
  # ---- 4. Storage for MCMC samples ----
  g_store     <- matrix(0, n_iter, m)
  delta_store <- matrix(0, n_iter, m)
  cls_store   <- matrix(0, n_iter, m)
  v_store     <- matrix(0, n_iter, K)
  w_store     <- matrix(0, n_iter, K)
  mu_store    <- numeric(n_iter)
  vare_store  <- numeric(n_iter)
  
  # ---- 5. MCMC loop ----
  for (it in 1:n_iter) {
    
    # (a) Update residual variance and intercept
    Xg   <- as.numeric(X %*% g)
    e    <- y - mu - Xg
    vare <- sum(e^2) / rchisq(1, n - 2)
    mu   <- rnorm(1, mean(y - Xg), sqrt(vare / n))
    
    # (b) Update each cluster variance from its members
    for (k in 1:K) {
      members <- which(delta == 1 & cls == k)
      nk      <- length(members)
      if (nk > 0) {
        v[k] <- (S + sum(g[members]^2)) / rchisq(1, nu + nk)
      }
    }
    
    # (c) Full residual with the UPDATED mu (computed once per iteration)
    ycorr <- y - mu - Xg
    
    # (d) Update each SNP: choose zero or one of the K clusters
    for (j in 1:m) {
      xj      <- X[, j]
      ycorr_j <- ycorr + xj * g[j]
      
      sxx <- sum(xj^2)
      sxy <- sum(xj * ycorr_j)
      syy <- sum(ycorr_j^2)
      
      loglik <- function(gv) {
        if (gv < 1e-10) {
          return(-0.5 * n * log(2 * pi * vare) - 0.5 * syy / vare)
        }
        log_det <- n * log(vare) + log(1 + gv * sxx / vare)
        quad    <- (syy - gv * sxy^2 / (vare + gv * sxx)) / vare
        -0.5 * n * log(2 * pi) - 0.5 * log_det - 0.5 * quad
      }
      
      # log-weight for 0 (inactive) and each of the K clusters
      logw <- c(
        log(pi)     + loglik(0),
        log(1 - pi) + log(w) + sapply(v, loglik)
      )
      m1 <- max(logw)
      p  <- exp(logw - m1); p <- p / sum(p)
      choice <- sample(0:K, 1, prob = p)
      
      if (choice == 0) {
        delta[j] <- 0
        newg     <- 0
      } else {
        delta[j] <- 1
        cls[j]   <- choice
        mu_j     <- sxy / (sxx + vare / v[choice])
        newg     <- rnorm(1, mu_j, sqrt(vare / (sxx + vare / v[choice])))
      }
      
      # Incremental residual update
      ycorr <- ycorr - xj * (newg - g[j])
      g[j]  <- newg
    }
    
    # (e) Update Dirichlet weights from cluster counts
    counts <- tabulate(cls[delta == 1], nbins = K)
    w_new  <- rgamma(K, shape = alpha / K + counts)
    w      <- w_new / sum(w_new)
    
    # (f) Store
    g_store[it, ]     <- g
    delta_store[it, ] <- delta
    cls_store[it, ]   <- cls
    v_store[it, ]     <- v
    w_store[it, ]     <- w
    mu_store[it]      <- mu
    vare_store[it]    <- vare
  }
  
  # ---- 6. Posterior summaries ----
  keep <- (burn_in + 1):n_iter
  list(
    g_hat     = colMeans(g_store[keep, , drop = FALSE]),
    delta_hat = colMeans(delta_store[keep, , drop = FALSE]),
    v_hat     = colMeans(v_store[keep, , drop = FALSE]),
    w_hat     = colMeans(w_store[keep, , drop = FALSE]),
    mu_hat    = mean(mu_store[keep]),
    vare_hat  = mean(vare_store[keep]),
    n_nonzero = sum(colMeans(delta_store[keep, , drop = FALSE]) > 0.5),
    samples   = list(g     = g_store,
                     delta = delta_store,
                     cls   = cls_store,
                     v     = v_store,
                     w     = w_store,
                     mu    = mu_store,
                     vare  = vare_store)
  )
}