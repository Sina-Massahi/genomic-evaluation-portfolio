# Genomic Evaluation Portfolio

A from-scratch implementation and comparison of 10 statistical methods
for genomic prediction, from classical BLUP to fully Bayesian shrinkage
models, written in R with MCMC diagnostic plots.

This repository is a learning + portfolio project. Every method is
implemented explicitly (no BGLR / hibayes underneath) so the
algorithmic details are visible and reproducible.


METHODS

Closed-form family:
- OLS:        g_hat = (X'X)^-1 X'y, no penalty
- Ridge:      g_hat = (X'X + lambda*I)^-1 X'y, L2 penalty
- SNP-BLUP:   same as Ridge, via Mixed Model Equations
- GBLUP:      equivalent to SNP-BLUP via G = WW' / (2 * sum(p(1-p)))

Bayesian family:
- BayesA:     per-SNP variance, sigma2_j ~ Inv-chi2(nu, S)
- BayesB:     BayesA + point mass at zero, Metropolis-Hastings
- BayesC:     BayesB with one shared variance, pure Gibbs
- BayesC-pi:  BayesC + pi estimated from the data
- BayesD:     BayesC + K variance clusters (Dirichlet process)
- BayesD-pi:  BayesD + pi estimated from the data

All functions share the same interface:

    fit  <- method(X, y, ...)                    # training
    gebv <- fit$mu_hat + as.numeric(X_test %*% fit$g_hat)   # prediction


REPOSITORY LAYOUT

genomic-evaluation-portfolio/
|
+-- 01-simulation/
|   +-- python/
|   |   +-- simulate_data.py        data generator, seed = 42
|   +-- outputs/
|       +-- simulated/              small dataset, committed
|           +-- xvec_sim.inp        training genotypes   (300 x 500)
|           +-- yvec_sim.inp        training phenotypes  (300)
|           +-- xvec_test_sim.inp   test genotypes       (100 x 500)
|           +-- tbv_train_sim.inp   true breeding values (training)
|           +-- tbv_test_sim.inp    true breeding values (test)
|           +-- metadata.json       seed, h2, QTL indices
|
+-- 02-r-implementation/
|   +-- R/
|   |   +-- snp_blup.R              SNP-BLUP (MME with ridge penalty)
|   |   +-- gblup.R                 GBLUP (VanRaden 2008)
|   |   +-- ols.R                   OLS (closed form, ginv)
|   |   +-- ridge.R                 Ridge regression (closed form)
|   |   +-- bayes_a.R               BayesA
|   |   +-- bayes_b.R               BayesB
|   |   +-- bayes_c.R               BayesC
|   |   +-- bayes_cpi.R             BayesC-pi
|   |   +-- bayes_d.R               BayesD
|   |   +-- bayes_dpi.R             BayesD-pi
|   |   +-- plot_mcmc.R             MCMC diagnostics
|   +-- compare_methods.R           full comparison + plots
|   +-- test_quick.R                sanity check (~45 sec)
|
+-- 03-plots/                       generated MCMC plots (gitignored)
+-- README.md
+-- LICENSE


QUICK START

In R:

    setwd("02-r-implementation")

    # 1. Sanity check (~45 seconds)
    source("test_quick.R")

    # 2. Full comparison + plots (~2 minutes)
    source("compare_methods.R")

Plots are written to ../03-plots/ (four PNGs per Bayesian method).


DATA

The repository ships with a small simulated dataset
(SCALE = "small" in simulate_data.py):

- 300 training + 100 test animals
- 500 SNPs in 10 haplotype blocks (realistic within-block LD)
- 20 QTLs with Gamma-distributed effects
- h2 = 0.3

This is small enough to clone in seconds and demonstrates all 10 methods.

To reproduce the full benchmark used in the report:

1. Open 01-simulation/python/simulate_data.py
2. Set SCALE = "large" (1000 x 10,000, 200 blocks, 100 QTLs)
3. Run: python simulate_data.py

All datasets are reproducible via the fixed seed = 42.


EQUIVALENCES

Several methods are mathematically equivalent under specific conditions.
test_quick.R verifies these automatically.

- snp_blup(X, y, lambda) == ridge(X, y, lambda)
  condition: X, y centered
- snp_blup(X, y, 0) == ols(X, y)
  condition: X, y centered, ginv
- snp_blup(X, y, lambda) == gblup(X, y, X_test, lambda')
  condition: lambda' = lambda / (2 * sum(p(1-p)))
- bayes_d(K = 1) == bayes_c
- bayes_d(K = m) == bayes_b

Note on GBLUP vs SNP-BLUP. The two are mathematically equivalent only
when GBLUP's lambda is rescaled by 2 * sum(p(1-p)). With a fixed lambda
in both implementations, they differ only in the amount of shrinkage
(still positively correlated, cor > 0.5 on the shipped dataset).


MCMC DIAGNOSTICS

For every Bayesian method, plot_mcmc.R writes four PNGs to 03-plots/:

<Method>_trace_params.png    Trace of mu, sigma2e, and shared variance or pi
<Method>_trace_snps.png      Trace of SNP effects (random subset if m > 20)
<Method>_snp_effects.png     Barplot of posterior-mean effects
<Method>_density.png         Posterior densities of mu, sigma2e, and variance/pi

Convergence is judged visually: a well-mixed chain looks like a
"hairy caterpillar" oscillating around a horizontal line, with the
burn-in (red dashed line) discarded before computing posterior means.


PERFORMANCE NOTES

BayesB / C / Cpi / D / Dpi use two optimizations:

1. Woodbury matrix identity in the marginal log-likelihood
   -> O(n) per SNP instead of O(n^3) via ginv(n x n).
2. Incremental residual update inside the SNP loop
   -> per-iteration cost O(n*m) instead of O(n*m^2).

Together these reduce the runtime of the Bayesian methods by roughly
two orders of magnitude on the shipped dataset (n = 300, m = 500:
500 iterations in ~10 seconds per method).

For production-scale data (n > 1000, m > 10,000) the pure-R
implementations will still be slow. Consider:

- BGLR, BayesR, hibayes (C++ backends)
- Parallelization across chromosomes
- Sparse genotype matrices


TESTING

test_quick.R runs a full pipeline on the small dataset and checks:

- no NA / NaN in any output
- Ridge is equivalent to SNP-BLUP (cor = 1)
- GBLUP is positively correlated with SNP-BLUP
- all Bayesian fits return the expected samples structure
- BayesB runs in under 30 seconds (Woodbury check)

Expected output ends with:

    ALL CHECKS PASSED. Ready for GitHub.


REFERENCES

- Meuwissen, T.H.E., Hayes, B.J., Goddard, M.E. (2001).
  Prediction of total genetic value using genome-wide dense marker maps.
  Genetics 157:1819-1829.

- VanRaden, P.M. (2008).
  Efficient methods to compute genomic predictions.
  J Dairy Sci 91:4414-4423.

- Habier, D., Fernando, R.L., Kizilkaya, K., Garrick, D.J. (2011).
  Extension of the Bayesian alphabet for genomic selection.
  BMC Bioinformatics 12:186.

- de los Campos, G., Hickey, J.M., Pong-Wong, R., Daetwyler, H.D.,
  Calus, M.P.L. (2013).
  Whole-genome regression and prediction methods applied to plant
  and animal breeding. Genetics 193:327-345.


LICENSE

MIT - see LICENSE file.