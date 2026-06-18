# =============================================================================
# run_sbc.R — Simulation-Based Calibration (SBC)
# Bayesian SIR Epidemic Model | Raihan Research Group
# =============================================================================
# PURPOSE:
#   Verify that the Stan sampler + model are correctly calibrated using the
#   Simulation-Based Calibration method (Talts et al., 2018; Cook et al., 2006).
#
# METHOD:
#   For each of N_sim simulations:
#     1. Draw theta* from the prior.
#     2. Simulate y* from the likelihood given theta*.
#     3. Run Stan on y* with the same prior.
#     4. Record the rank of theta* within its marginal posterior.
#   A well-calibrated model produces uniform rank statistics.
#
# OUTPUTS:
#   plots/sbc_rank_histograms.png   — rank histograms (should be flat)
#   outputs/sbc_results.json        — raw rank statistics
#
# REFERENCE:
#   Talts S et al. (2018). Validating Bayesian inference algorithms with
#   simulation-based calibration. arXiv:1804.06788.
# =============================================================================

suppressPackageStartupMessages({
  library(rstan)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(gridExtra)
  library(jsonlite)
  library(yaml)
})

rstan_options(auto_write = TRUE)
options(mc.cores = min(parallel::detectCores(), 4))

# ── Paths ─────────────────────────────────────────────────────────────────────
proj_dir <- tryCatch(
  normalizePath(file.path(dirname(sys.frame(1)$ofile), ".."), mustWork = TRUE),
  error = function(e) getwd()
)
plots_dir <- file.path(proj_dir, "plots")
out_dir   <- file.path(proj_dir, "outputs")
dir.create(plots_dir, showWarnings = FALSE)
dir.create(out_dir,   showWarnings = FALSE)

# ── Config ────────────────────────────────────────────────────────────────────
config <- yaml::read_yaml(file.path(proj_dir, "config.yml"))
N      <- as.integer(config$population_N)
set.seed(config$seed)

# ── SBC settings ──────────────────────────────────────────────────────────────
N_sim   <- 100    # number of SBC simulations (200+ for publication; 100 for QC)
N_weeks <- 52     # fixed data length matching real dataset
L       <- 99     # rank bins = posterior draws per simulation (must divide evenly)

# Baseline prior hyperparameters (must match sir_model.stan exactly)
baseline_priors <- list(
  R0_mu       = log(2.0), R0_sigma     = 0.3,
  gamma_mu    = log(0.5), gamma_sigma  = 0.3,
  rho_alpha   = 2,        rho_beta     = 10,
  phi_rate    = 0.5,
  I0_mu       = log(1),   I0_sigma     = 2.0,
  lambda_rate = 0.5
)

# ── Compile Stan model ────────────────────────────────────────────────────────
stan_file <- file.path(proj_dir, "code", "sir_model.stan")
cat("Compiling Stan model...\n")
sbc_model <- stan_model(file = stan_file)
cat("Done.\n\n")

# ── Prior draw helper ─────────────────────────────────────────────────────────
draw_prior <- function(bp) {
  list(
    R0     = rlnorm(1, bp$R0_mu,     bp$R0_sigma),
    gamma  = rlnorm(1, bp$gamma_mu,  bp$gamma_sigma),
    rho    = rbeta(1,  bp$rho_alpha,  bp$rho_beta),
    phi    = rexp(1,   bp$phi_rate),
    I0     = max(1.0, rlnorm(1, bp$I0_mu, bp$I0_sigma)),  # respect lower=1 bound
    lambda = rexp(1,   bp$lambda_rate)
  )
}

# ── SIR incidence simulator ───────────────────────────────────────────────────
sim_sir_incidence <- function(R0, gamma, I0, pop, n_weeks) {
  beta  <- R0 * gamma
  S <- pop - I0; I_c <- I0
  inc <- numeric(n_weeks)
  for (t in seq_len(n_weeks)) {
    new_inf  <- beta * S * I_c / pop
    new_rec  <- gamma * I_c
    S        <- S - new_inf
    I_c      <- I_c + new_inf - new_rec
    inc[t]   <- max(new_inf, 1e-6)
  }
  inc
}

# ── SBC loop ──────────────────────────────────────────────────────────────────
cat(sprintf("=== Running %d SBC simulations (L=%d posterior draws each) ===\n",
            N_sim, L))

params_of_interest <- c("R0", "gamma", "rho", "phi", "I0", "lambda")
ranks_mat <- matrix(NA_integer_, nrow = N_sim, ncol = length(params_of_interest),
                    dimnames = list(NULL, params_of_interest))

for (sim in seq_len(N_sim)) {
  cat(sprintf("\r  Simulation %3d / %d ...", sim, N_sim))

  # 1. Draw theta* from prior
  theta_star <- draw_prior(baseline_priors)

  # 2. Simulate y* from likelihood
  inc_star <- sim_sir_incidence(theta_star$R0, theta_star$gamma,
                                theta_star$I0, N, N_weeks)
  mu_star  <- theta_star$rho * inc_star + theta_star$lambda
  y_star   <- rnbinom(N_weeks, size = theta_star$phi,
                      mu = pmax(mu_star, 1e-6))

  # 3. Fit Stan to y*
  stan_data_sbc <- c(
    list(N_weeks = N_weeks,
         cases   = as.integer(y_star),
         pop     = as.double(N)),
    baseline_priors
  )

  fit_sbc <- tryCatch(
    sampling(sbc_model, data = stan_data_sbc,
             chains = 1, iter = (L + 1) * 2, warmup = L + 1,
             seed = config$seed + sim, refresh = 0,
             control = list(adapt_delta = 0.98, max_treedepth = 15)),
    error = function(e) NULL
  )

  if (is.null(fit_sbc)) {
    cat(sprintf("  [WARN] sim %d failed; skipping.\n", sim))
    next
  }

  # 4. Compute rank of theta* within posterior draws
  post_sbc <- rstan::extract(fit_sbc, pars = params_of_interest,
                             permuted = TRUE)
  for (p in params_of_interest) {
    draws <- post_sbc[[p]]
    # Ensure exactly L draws (thin if needed)
    if (length(draws) > L) draws <- draws[seq(1, length(draws), length.out = L)]
    ranks_mat[sim, p] <- sum(draws < theta_star[[p]])
  }
}
cat("\n")

# ── Uniform test (chi-squared) ────────────────────────────────────────────────
cat("\n=== SBC Rank Uniformity Tests ===\n")
cat(sprintf("  %-12s  %8s  %6s  %s\n", "Parameter", "chi2 stat", "df", "p-value"))
cat(sprintf("  %s\n", strrep("-", 48)))
chi2_results <- list()
n_bins <- 10
for (p in params_of_interest) {
  ranks_p <- ranks_mat[, p]
  ranks_p <- ranks_p[!is.na(ranks_p)]
  if (length(ranks_p) < 5) { next }
  breaks  <- seq(0, L, length.out = n_bins + 1)
  obs     <- tabulate(findInterval(ranks_p, breaks, rightmost.closed = TRUE),
                      nbins = n_bins)
  expected <- length(ranks_p) / n_bins
  chi2    <- sum((obs - expected)^2 / expected)
  df      <- n_bins - 1
  pval    <- pchisq(chi2, df, lower.tail = FALSE)
  cat(sprintf("  %-12s  %8.2f  %6d  %.4f%s\n",
              p, chi2, df, pval, if (pval < 0.05) " *" else ""))
  chi2_results[[p]] <- list(chi2 = chi2, df = df, pval = pval,
                             n_valid = length(ranks_p))
}

# ── Plot: rank histograms ─────────────────────────────────────────────────────
ranks_df <- as.data.frame(ranks_mat) %>%
  mutate(sim = row_number()) %>%
  pivot_longer(-sim, names_to = "parameter", values_to = "rank") %>%
  filter(!is.na(rank))

expected_count <- nrow(ranks_mat) / n_bins

plot_list <- lapply(params_of_interest, function(p) {
  df_p <- filter(ranks_df, parameter == p)
  pval <- chi2_results[[p]]$pval
  ggplot(df_p, aes(x = rank)) +
    geom_histogram(bins = n_bins, fill = "gray60", color = "black", linewidth = 0.4) +
    geom_hline(yintercept = expected_count, linetype = "dashed",
               color = "black", linewidth = 0.7) +
    geom_hline(yintercept = expected_count * c(0.5, 1.5), linetype = "dotted",
               color = "gray40", linewidth = 0.5) +
    labs(title = bquote(.(p)),
         subtitle = sprintf("chi2 p = %.3f%s", pval,
                            if (pval < 0.05) " (non-uniform!)" else " (OK)"),
         x = "Rank", y = "Count") +
    theme_minimal(base_family = "serif", base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(size = 8,
                                       color = if (pval < 0.05) "red" else "gray30"))
})

p_sbc <- arrangeGrob(grobs = plot_list, ncol = 3,
                     top = "SBC Rank Histograms — Flat = well-calibrated sampler")
ggsave(file.path(plots_dir, "sbc_rank_histograms.png"),
       plot = p_sbc, width = 12, height = 8, dpi = 200, bg = "white")
cat("\nPlot saved: plots/sbc_rank_histograms.png\n")

# ── Save results ──────────────────────────────────────────────────────────────
sbc_out <- list(
  N_sim            = N_sim,
  L                = L,
  N_weeks          = N_weeks,
  population_N     = N,
  seed             = config$seed,
  params_tested    = params_of_interest,
  chi2_tests       = chi2_results,
  ranks_matrix     = ranks_mat
)
write(toJSON(sbc_out, auto_unbox = TRUE, pretty = TRUE),
      file.path(out_dir, "sbc_results.json"))
cat("Results saved: outputs/sbc_results.json\n")
cat("\n=== SBC complete ===\n")
