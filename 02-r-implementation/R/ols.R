#' Ordinary Least Squares (OLS)
#'
#' Closed-form solution:
#'   g_hat = (Xc'Xc)^-1 Xc'yc
#'   mu_hat = mean(y) - colMeans(X) %*% g_hat
#'
#' X and y are centered first so an intercept is implicitly included.
#' Uses MASS::ginv because Xc'Xc is singular when m >= n.
#' Mathematically equivalent to snp_blup(X, y, lambda = 0).
#'
#' @param X genotype matrix (n x m)
#' @param y phenotype vector (n)
#' @return list with mu, g (SNP effects), gebv (predicted values)
ols <- function(X, y) {
  
  # ---- 1. Dimensions ----
  n <- nrow(X)
  m <- ncol(X)
  
  # ---- 2. Center X and y (implicit intercept) ----
  xbar <- colMeans(X)
  ybar <- mean(y)
  Xc   <- sweep(X, 2, xbar, "-")   # subtract column means
  yc   <- y - ybar
  
  # ---- 3. Closed-form ridge solution with lambda = 0 ----
  # ginv() (Moore-Penrose pseudo-inverse) handles rank deficiency
  # when the number of markers m exceeds the number of individuals n.
  g  <- as.numeric(MASS::ginv(crossprod(Xc)) %*% crossprod(Xc, yc))
  
  # ---- 4. Recover the intercept ----
  mu <- ybar - sum(xbar * g)
  
  # ---- 5. Return ----
  list(
    mu   = mu,
    g    = g,
    gebv = mu + as.numeric(X %*% g)
  )
}