#' SNP-BLUP (Meuwissen et al. 2001)
#'
#' Solves the Mixed Model Equations (MME) for
#'   y = 1*mu + X*g + e   with an L2 penalty on g.
#'
#'   [ n        1'X   ] [mu]   [ 1'y ]
#'   [                ] [  ] = [     ]
#'   [ X'1    X'X+λI  ] [ g]   [ X'y ]
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @param lambda ridge parameter (default 10)
#' @return list with mu, g (SNP effects), gebv (predicted values)
snp_blup <- function(X, y, lambda = 10) {
  
  # ---- 1. Dimensions ----
  n <- nrow(X)
  m <- ncol(X)
  
  # ---- 2. Build the MME coefficient matrix ----
  coeff <- matrix(0, m + 1, m + 1)
  coeff[1, 1]             <- n                                # 1'1
  coeff[1, 2:(m+1)]       <- colSums(X)                       # 1'X
  coeff[2:(m+1), 1]       <- colSums(X)                       # X'1
  coeff[2:(m+1), 2:(m+1)] <- crossprod(X) + diag(lambda, m)   # X'X + λI
  
  # ---- 3. Right-hand side [1'y ; X'y] ----
  rhs <- c(sum(y), as.numeric(crossprod(X, y)))
  
  # ---- 4. Solve the MME ----
  # lambda > 0 makes the matrix invertible
  sol <- solve(coeff, rhs)
  
  # ---- 5. Return ----
  list(
    mu   = sol[1],
    g    = as.numeric(sol[2:(m+1)]),
    gebv = as.numeric(X %*% sol[2:(m+1)])
  )
}