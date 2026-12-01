#' MCMC diagnostic plots for the Bayesian methods
#'
#' Produces:
#'   1. trace of scalar parameters (mu, vare, and variance/pi)
#'   2. trace of SNP effects (up to `max_snps` panels; for m > max_snps
#'      a random subset is shown)
#'   3. barplot of posterior-mean SNP effects
#'   4. posterior density of mu, vare, and variance/pi
#'
#' The functions expect the `samples` element returned by each
#' bayes_* function in this package.

# ---- 1. Trace of a single scalar parameter ----
plot_trace_param <- function(samples, burn_in, title = "", ylab = "value") {
  n_iter <- length(samples)
  plot(seq_len(n_iter), samples, type = "l",
       xlab = "Iteration", ylab = ylab, main = title,
       col = "steelblue", lwd = 1)
  abline(v = burn_in, col = "red", lty = 2, lwd = 2)
  abline(h = mean(samples[(burn_in + 1):n_iter]),
         col = "darkgreen", lty = 3, lwd = 2)
  legend("topright",
         legend = c("end of burn-in", "posterior mean"),
         col = c("red", "darkgreen"), lty = c(2, 3), lwd = 2,
         bty = "n", cex = 0.85)
}

# ---- 2. Trace of SNP effects (subset for large m) ----
plot_trace_g <- function(g_store, burn_in, method = "", max_snps = 20) {
  n_iter <- nrow(g_store)
  m      <- ncol(g_store)
  
  # For large m, only plot a random subset of SNPs
  if (m > max_snps) {
    show <- sort(sample(seq_len(m), max_snps))
  } else {
    show <- seq_len(m)
  }
  k <- length(show)
  
  nc <- min(k, 5)
  nr <- ceiling(k / nc)
  op <- par(no.readonly = TRUE)
  par(mfrow = c(nr, nc), mar = c(2.5, 2.5, 2, 1), oma = c(0, 0, 2, 0))
  for (j in show) {
    plot(seq_len(n_iter), g_store[, j], type = "l",
         xlab = "", ylab = "", main = paste0("SNP ", j),
         col = "steelblue", cex.main = 0.95)
    abline(v = burn_in, col = "red", lty = 2, lwd = 1.5)
    abline(h = mean(g_store[(burn_in + 1):n_iter, j]),
           col = "darkgreen", lty = 3, lwd = 1.5)
  }
  mtext(paste0("Trace of SNP effects — ", method,
               if (m > max_snps) paste0(" (showing ", k, " of ", m, " SNPs)") else ""),
        outer = TRUE, cex = 1.1, font = 2)
  par(op)
}

# ---- 3. Barplot of posterior-mean SNP effects ----
plot_snp_effects <- function(g_hat, title = "", snp_labels = NULL) {
  if (is.null(snp_labels)) snp_labels <- paste0("SNP", seq_along(g_hat))
  barplot(g_hat,
          col = ifelse(g_hat >= 0, "steelblue", "tomato"),
          main = title, xlab = "SNP", ylab = "Posterior mean effect",
          names.arg = snp_labels, las = 2, cex.names = 0.85)
  abline(h = 0, lwd = 1.5)
}

# ---- 4. Convenience wrapper: save all plots as PNGs ----
plot_mcmc_all <- function(fit, burn_in, method, out_dir = "../03-plots") {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  safe_method <- gsub("[^A-Za-z0-9]", "_", method)
  
  if (is.null(fit$samples)) {
    warning("No `samples` in fit object. Make sure the bayes_* ",
            "function returns samples = list(...)")
    return(invisible(NULL))
  }
  
  s <- fit$samples
  
  # (1) trace of mu, vare, and whichever variance is available
  png(file.path(out_dir, paste0(safe_method, "_trace_params.png")),
      width = 1200, height = 800, res = 110)
  par(mfrow = c(3, 1), mar = c(4, 4, 2.5, 1))
  plot_trace_param(s$mu,   burn_in, "Trace of mu",   "mu")
  plot_trace_param(s$vare, burn_in, "Trace of vare", "vare")
  if (!is.null(s$pi)) {
    plot_trace_param(s$pi, burn_in, "Trace of pi", "pi")
  } else if (!is.null(s$gvar) && is.numeric(s$gvar) && length(dim(s$gvar)) < 2) {
    plot_trace_param(s$gvar, burn_in, "Trace of gvar", "gvar")
  } else if (!is.null(s$v) && is.matrix(s$v)) {
    plot_trace_param(s$v[, 1], burn_in, "Trace of v[1]", "v[1]")
  }
  dev.off()
  
  # (2) trace of each SNP (capped at 20 panels)
  png(file.path(out_dir, paste0(safe_method, "_trace_snps.png")),
      width = 1400, height = 900, res = 110)
  plot_trace_g(s$g, burn_in, method, max_snps = 20)
  dev.off()
  
  # (3) final SNP effects
  # For large m, barplot with default labels gets unreadable; keep as is,
  # but thin the x labels.
  png(file.path(out_dir, paste0(safe_method, "_snp_effects.png")),
      width = 1000, height = 600, res = 110)
  m_g <- length(fit$g_hat)
  labs <- if (m_g > 30) rep("", m_g) else paste0("SNP", seq_len(m_g))
  plot_snp_effects(fit$g_hat,
                   paste0("Posterior mean SNP effects — ", method),
                   snp_labels = labs)
  dev.off()
  
  # (4) posterior densities
  png(file.path(out_dir, paste0(safe_method, "_density.png")),
      width = 1200, height = 500, res = 110)
  par(mfrow = c(1, 3))
  keep <- (burn_in + 1):length(s$mu)
  plot(density(s$mu[keep]),   main = "Posterior of mu",   xlab = "mu")
  plot(density(s$vare[keep]), main = "Posterior of vare", xlab = "vare")
  if (!is.null(s$pi)) {
    plot(density(s$pi[keep]), main = "Posterior of pi", xlab = "pi")
  } else if (!is.null(s$gvar) && length(dim(s$gvar)) < 2) {
    plot(density(s$gvar[keep]), main = "Posterior of gvar", xlab = "gvar")
  } else if (!is.null(s$v) && is.matrix(s$v)) {
    plot(density(s$v[keep, 1]), main = "Posterior of v[1]", xlab = "v[1]")
  }
  dev.off()
  
  message("Plots saved in: ", normalizePath(out_dir))
}