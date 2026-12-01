#' Ridge regression — classical form
#'
#' b_hat = (X'X + lambda*I)^{-1} X'y
#'
#' Data are centered first so that an intercept is implicitly included:
#'   Xc = X - colMeans(X),  yc = y - mean(y)
#'   g_hat  = (Xc'Xc + lambda*I)^{-1} Xc'yc
#'   mu_hat = mean(y) - colMeans(X) %*% g_hat
#'
#' Mathematically equivalent to snp_blup(X, y, lambda) (MME form).
#' lambda = 0 gives OLS.
#'
#' @param X genotype matrix
#' @param y phenotype
#' @param lambda ridge parameter
#' @return list(mu, g, gebv)

ridge <- function(X, y, lambda = 10) {
  n <- nrow(X); m <- ncol(X)
  
  xbar <- colMeans(X)
  ybar <- mean(y)
  Xc   <- sweep(X, 2, xbar, "-")
  yc   <- y - ybar
  
  g  <- as.numeric(solve(crossprod(Xc) + diag(lambda, m),
                         crossprod(Xc, yc)))
  mu <- ybar - sum(xbar * g)
  
  list(mu   = mu,
       g    = g,
       gebv = mu + as.numeric(X %*% g))
}