#' GBLUP (VanRaden 2008)
#'
#' Model: y = 1*mu + Z*u + e   with   u ~ N(0, G*sigma_u^2)
#' where G is the genomic relationship matrix built from X.
#'
#'   p  = allele frequency per SNP
#'   W  = X - 2p                (centered genotypes)
#'   G  = WW' / (2*sum(p(1-p)))
#'
#' MME (with Z = I when each individual has one record):
#'   [ n      1' ] [mu]   [ 1'y ]
#'   [           ] [  ] = [     ]
#'   [ 1   I+λG⁻¹] [u ]   [  y  ]
#'
#' @param X genotype matrix for training (n x m)
#' @param y phenotype vector for training (n)
#' @param X_test optional genotype matrix for prediction
#' @param lambda ratio of residual to genetic variance
#' @return list with mu, u (individual effects), G, gebv_train, gebv_test
gblup <- function(X, y, X_test = NULL, lambda = 10) {
  
  # ---- 1. Dimensions ----
  n <- nrow(X)
  
  # ---- 2. Build the genomic relationship matrix G ----
  p <- colMeans(X) / 2                     # allele frequency per SNP
  W <- sweep(X, 2, 2 * p, "-")             # centered genotypes
  G <- tcrossprod(W) / (2 * sum(p * (1 - p)))
  
  # Small ridge to avoid singularity:
  #   colSums(W) = 0  ->  G is exactly singular (G * 1 = 0)
  #   Adding 1e-6 on the diagonal makes the MME invertible.
  G <- G + diag(1e-6, n)
  
  # ---- 3. Build the MME coefficient matrix ----
  coeff <- matrix(0, n + 1, n + 1)
  coeff[1, 1]             <- n
  coeff[1, 2:(n+1)]       <- 1
  coeff[2:(n+1), 1]       <- 1
  coeff[2:(n+1), 2:(n+1)] <- diag(n) + MASS::ginv(G) * lambda
  
  # ---- 4. Right-hand side [1'y ; y] (because Z = I) ----
  rhs <- c(sum(y), y)
  
  # ---- 5. Solve ----
  # Use ginv() as an extra safety net in case the matrix is still
  # nearly singular after adding the small ridge.
  sol <- MASS::ginv(coeff) %*% rhs
  u   <- sol[2:(n+1)]
  
  # ---- 6. Prediction on test set (if provided) ----
  gebv_train <- as.numeric(u)
  gebv_test  <- NULL
  if (!is.null(X_test)) {
    W_test  <- sweep(X_test, 2, 2 * p, "-")
    G_cross <- tcrossprod(W_test, W) / (2 * sum(p * (1 - p)))
    gebv_test <- as.numeric(G_cross %*% MASS::ginv(G) %*% u)
  }
  
  # ---- 7. Return ----
  list(
    mu         = sol[1],
    u          = u,
    G          = G,
    gebv_train = gebv_train,
    gebv_test  = gebv_test
  )
}