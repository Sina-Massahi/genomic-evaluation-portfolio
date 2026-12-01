# ==============================================================================
# Genomic prediction — comparison of 10 methods
# ==============================================================================
# Run from 02-r-implementation/:
#   setwd("02-r-implementation")
#   source("compare_methods.R")
#
# Inputs  : ../01-simulation/outputs/simulated/
# Outputs : ../03-plots/
# ==============================================================================

# ---- 1. Load data ----
X      <- as.matrix(read.table("../01-simulation/outputs/simulated/xvec_sim.inp"))
y      <- scan("../01-simulation/outputs/simulated/yvec_sim.inp")
X_test <- as.matrix(read.table("../01-simulation/outputs/simulated/xvec_test_sim.inp"))
tbv    <- scan("../01-simulation/outputs/simulated/tbv_test_sim.inp")

# ---- 2. Load methods ----
source("R/snp_blup.R")
source("R/gblup.R")
source("R/ols.R")
source("R/ridge.R")
source("R/bayes_a.R")
source("R/bayes_b.R")
source("R/bayes_c.R")
source("R/bayes_cpi.R")
source("R/bayes_d.R")
source("R/bayes_dpi.R")
source("R/plot_mcmc.R")

set.seed(123)   # reproducibility

# ---- 3. BLUP family (closed form, fast) ----
cat("Fitting OLS...\n")
fit_ols    <- ols(X, y)
gebv_ols   <- fit_ols$mu   + as.numeric(X_test %*% fit_ols$g)

cat("Fitting Ridge...\n")
fit_ridge  <- ridge(X, y, lambda = 10)
gebv_ridge <- fit_ridge$mu + as.numeric(X_test %*% fit_ridge$g)

cat("Fitting SNP-BLUP...\n")
fit_blup   <- snp_blup(X, y, lambda = 10)
gebv_blup  <- fit_blup$mu  + as.numeric(X_test %*% fit_blup$g)

cat("Fitting GBLUP...\n")
fit_gblup  <- gblup(X, y, X_test, lambda = 10)
gebv_gblup <- fit_gblup$gebv_test

# ---- 4. Bayesian family (MCMC) ----
cat("Fitting BayesA...\n")
fit_A   <- bayes_a(X, y, n_iter = 2000, burn_in = 500)
gebv_A  <- fit_A$mu_hat + as.numeric(X_test %*% fit_A$g_hat)

cat("Fitting BayesB...\n")
fit_B   <- bayes_b(X, y, n_iter = 2000, burn_in = 500)
gebv_B  <- fit_B$mu_hat + as.numeric(X_test %*% fit_B$g_hat)

cat("Fitting BayesC...\n")
fit_C   <- bayes_c(X, y, n_iter = 2000, burn_in = 500)
gebv_C  <- fit_C$mu_hat + as.numeric(X_test %*% fit_C$g_hat)

cat("Fitting BayesC-pi...\n")
fit_Cpi <- bayes_cpi(X, y, n_iter = 2000, burn_in = 500)
gebv_Cpi <- fit_Cpi$mu_hat + as.numeric(X_test %*% fit_Cpi$g_hat)

cat("Fitting BayesD...\n")
fit_D   <- bayes_d(X, y, n_iter = 2000, burn_in = 500, K = 3)
gebv_D  <- fit_D$mu_hat + as.numeric(X_test %*% fit_D$g_hat)

cat("Fitting BayesD-pi...\n")
fit_Dpi <- bayes_dpi(X, y, n_iter = 2000, burn_in = 500, K = 3)
gebv_Dpi <- fit_Dpi$mu_hat + as.numeric(X_test %*% fit_Dpi$g_hat)

# ---- 5. Accuracy table ----
acc <- data.frame(
  Method   = c("OLS", "Ridge", "SNP-BLUP", "GBLUP",
               "BayesA", "BayesB", "BayesC", "BayesCpi",
               "BayesD", "BayesDpi"),
  Accuracy = round(c(
    cor(gebv_ols,   tbv),
    cor(gebv_ridge, tbv),
    cor(gebv_blup,  tbv),
    cor(gebv_gblup, tbv),
    cor(gebv_A,     tbv),
    cor(gebv_B,     tbv),
    cor(gebv_C,     tbv),
    cor(gebv_Cpi,   tbv),
    cor(gebv_D,     tbv),
    cor(gebv_Dpi,   tbv)
  ), 4)
)
print(acc)

# ---- 6. Sanity checks ----
cat("\n--- Sanity checks ---\n")
cat("cor(Ridge,  SNP-BLUP) =", round(cor(gebv_ridge, gebv_blup), 4),
    " (expect ~1)\n")
cat("cor(GBLUP,  SNP-BLUP) =", round(cor(gebv_gblup, gebv_blup), 4),
    " (expect ~0.99+)\n")

# ---- 7. MCMC diagnostic plots -> ../03-plots/ ----
cat("\nGenerating MCMC plots -> ../03-plots/\n")
plot_mcmc_all(fit_A,   burn_in = 500, method = "BayesA",   out_dir = "../03-plots")
plot_mcmc_all(fit_B,   burn_in = 500, method = "BayesB",   out_dir = "../03-plots")
plot_mcmc_all(fit_C,   burn_in = 500, method = "BayesC",   out_dir = "../03-plots")
plot_mcmc_all(fit_Cpi, burn_in = 500, method = "BayesCpi", out_dir = "../03-plots")
plot_mcmc_all(fit_D,   burn_in = 500, method = "BayesD",   out_dir = "../03-plots")
plot_mcmc_all(fit_Dpi, burn_in = 500, method = "BayesDpi", out_dir = "../03-plots")