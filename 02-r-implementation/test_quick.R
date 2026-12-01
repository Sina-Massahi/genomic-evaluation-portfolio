# ==============================================================================
# Quick sanity test — run before uploading to GitHub
# ==============================================================================
# Run from 02-r-implementation/:
#   setwd("02-r-implementation")
#   source("test_quick.R")
# ==============================================================================

source("R/snp_blup.R"); source("R/gblup.R")
source("R/ols.R");      source("R/ridge.R")
source("R/bayes_a.R");  source("R/bayes_b.R")
source("R/bayes_c.R");  source("R/bayes_cpi.R")
source("R/bayes_d.R");  source("R/bayes_dpi.R")
source("R/plot_mcmc.R")

X      <- as.matrix(read.table("../01-simulation/outputs/simulated/xvec_sim.inp"))
y      <- scan("../01-simulation/outputs/simulated/yvec_sim.inp")
X_test <- as.matrix(read.table("../01-simulation/outputs/simulated/xvec_test_sim.inp"))
tbv    <- scan("../01-simulation/outputs/simulated/tbv_test_sim.inp")

set.seed(2002)

# ---- 1. Closed-form methods ----
cat("1. Closed-form methods...\n")
fit_ols   <- ols(X, y)
fit_ridge <- ridge(X, y, lambda = 10)
fit_blup  <- snp_blup(X, y, lambda = 10)
fit_gblup <- gblup(X, y, X_test, lambda = 10)
stopifnot(!any(is.na(fit_ols$g)))
stopifnot(!any(is.na(fit_ridge$g)))
stopifnot(!any(is.na(fit_gblup$gebv_test)))
cat("   OK\n")

# ---- 2. BayesA (no ginv, fast) ----
cat("2. BayesA (500 iters)...\n")
fit_A <- bayes_a(X, y, n_iter = 500, burn_in = 100)
stopifnot(length(fit_A$g_hat) == ncol(X))
stopifnot(all(c("g", "gvar", "mu", "vare") %in% names(fit_A$samples)))
cat("   OK\n")

# ---- 3. BayesB (Woodbury, should be fast) ----
cat("3. BayesB (500 iters)...\n")
t0 <- Sys.time()
fit_B <- bayes_b(X, y, n_iter = 500, burn_in = 100)
elapsed <- as.numeric(Sys.time() - t0, units = "secs")
stopifnot(elapsed < 30)
cat("   OK (", round(elapsed, 1), "sec )\n", sep = "")

# ---- 4. BayesC / Cpi / D / Dpi ----
cat("4. BayesC (500 iters)...\n");   fit_C   <- bayes_c  (X, y, 500, 100)
cat("5. BayesCpi (500 iters)...\n"); fit_Cpi <- bayes_cpi(X, y, 500, 100)
cat("6. BayesD (500 iters)...\n");   fit_D   <- bayes_d  (X, y, 500, 100, K = 3)
cat("7. BayesDpi (500 iters)...\n"); fit_Dpi <- bayes_dpi(X, y, 500, 100, K = 3)
cat("   OK\n")

# ---- 5. Equivalence checks ----
cat("\n--- Equivalence checks ---\n")
gebv_ridge <- fit_ridge$mu + as.numeric(X_test %*% fit_ridge$g)
gebv_blup  <- fit_blup$mu  + as.numeric(X_test %*% fit_blup$g)
gebv_gblup <- fit_gblup$gebv_test

# Ridge and SNP-BLUP are exactly equivalent with the same lambda
stopifnot(abs(cor(gebv_ridge, gebv_blup) - 1) < 1e-6)

# GBLUP is equivalent to SNP-BLUP only when lambda is rescaled by
# 2*sum(p*(1-p)); with a fixed lambda the two differ in shrinkage.
# Here we only require that both are positively correlated.
stopifnot(cor(gebv_gblup, gebv_blup) > 0.5)

cat("   Ridge == SNP-BLUP :", isTRUE(all.equal(gebv_ridge, gebv_blup)), "\n")
cat("   GBLUP ~ SNP-BLUP  :", round(cor(gebv_gblup, gebv_blup), 4),
    " (positively correlated; exact equivalence requires scaled lambda)\n")

# ---- 6. Plot generation ----
cat("\n--- Generating plots -> ../03-plots/ ---\n")
plot_mcmc_all(fit_A,   burn_in = 100, method = "BayesA",   out_dir = "../03-plots")
plot_mcmc_all(fit_B,   burn_in = 100, method = "BayesB",   out_dir = "../03-plots")
plot_mcmc_all(fit_Cpi, burn_in = 100, method = "BayesCpi", out_dir = "../03-plots")
plot_mcmc_all(fit_D,   burn_in = 100, method = "BayesD",   out_dir = "../03-plots")

cat("\n========================================\n")
cat("ALL CHECKS PASSED. Ready for GitHub.\n")
cat("========================================\n")
