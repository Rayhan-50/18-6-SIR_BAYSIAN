# Bayesian SIR Model Analysis — Raihan Research Group
# Epidemic dataset 2025: weekly case counts
# Model: incidence-based SIR + background rate (lambda)
# Cases[t] ~ NegBin(rho * new_infections[t] + lambda, phi)

suppressPackageStartupMessages({
  library(rstan)
  library(loo)
  library(deSolve)
  library(ggplot2)
  library(bayesplot)
  library(gridExtra)
  library(jsonlite)
  library(dplyr)
  library(tidyr)
  library(GGally)
  library(yaml)
})

rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ── Directories ───────────────────────────────────────────────────────────────
proj_dir <- tryCatch(
  normalizePath(file.path(dirname(sys.frame(1)$ofile), ".."), mustWork = TRUE),
  error = function(e) getwd()
)
plots_dir <- file.path(proj_dir, "plots")
out_dir   <- file.path(proj_dir, "outputs")
dir.create(plots_dir, showWarnings = FALSE)
dir.create(out_dir,   showWarnings = FALSE)

save_plot <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(plots_dir, name), plot = p,
         width = w, height = h, dpi = 200, bg = "white")
  invisible(p)
}

bw_theme <- theme_minimal(base_family = "serif") +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    text             = element_text(color = "black"),
    axis.text        = element_text(color = "black"),
    axis.title       = element_text(color = "black"),
    plot.title       = element_text(color = "black", face = "bold"),
    strip.text       = element_text(color = "black")
  )

# ── 1. Load data ──────────────────────────────────────────────────────────────
dat <- read.csv(file.path(proj_dir, "data/clean_epidemic_dataset_2025.csv"),
                stringsAsFactors = FALSE)
dat$date <- as.Date(dat$date)

config <- yaml::read_yaml(file.path(proj_dir, "config.yml"))

N      <- as.integer(config$population_N)
n_wks  <- nrow(dat)
cases  <- dat$cases

cat("=== Dataset Summary ===\n")
cat(sprintf("Weeks       : %d\n",      n_wks))
cat(sprintf("Total cases : %d\n",      sum(cases)))
cat(sprintf("Peak cases  : %d (week %d)\n", max(cases), which.max(cases) - 1))
cat(sprintf("Population N: %d\n\n",    N))

# ── Plot 01: Raw data ─────────────────────────────────────────────────────────
p01 <- ggplot(dat, aes(x = date, y = cases)) +
  geom_point(shape = 19, size = 2.5, color = "black") +
  labs(title = "Weekly Case Counts — 2025 Epidemic",
       x = "Date", y = "Reported cases") +
  bw_theme
save_plot(p01, "01_raw_data.png")
cat("Plot 01 saved.\n")

# ── 2. SIR ODE helper ─────────────────────────────────────────────────────────
# FIX: N is now passed through parms (not captured from global scope),
# preventing silent errors if N changes or in parallel contexts.
sir_ode <- function(t, y, parms) {
  S <- y[1]; I <- y[2]; R <- y[3]
  beta  <- parms["beta"]
  gamma <- parms["gamma"]
  pop   <- parms["N"]       # FIX: read N from parms, not global
  list(c(-beta * S * I / pop,
          beta * S * I / pop - gamma * I,
          gamma * I))
}

solve_sir <- function(beta, gamma, I0 = 1, n = n_wks, pop = N) {
  parms  <- c(beta = beta, gamma = gamma, N = pop)  # FIX: pass pop as N
  y0     <- c(S = pop - I0, I = I0, R = 0)
  times  <- seq(0, n, by = 1)
  ode(y = y0, times = times, func = sir_ode, parms = parms, method = "rk4")
}

# ── Plot 03: Prior predictive check ──────────────────────────────────────────
set.seed(42)
n_prior <- 200
prior_curves <- lapply(seq_len(n_prior), function(i) {
  R0_s     <- rlnorm(1, log(2.0), 0.3)
  gamma_s  <- rlnorm(1, log(0.5), 0.3)
  I0_s     <- max(0.001, rlnorm(1, log(1), 2.0))
  rho_s    <- rbeta(1, 2, 10)
  lambda_s <- rexp(1, 0.5)
  beta_s   <- R0_s * gamma_s
  tryCatch({
    sol_s    <- solve_sir(beta_s, gamma_s, I0 = I0_s)
    sol_df   <- as.data.frame(sol_s)
    S_vec    <- sol_df$S
    inc      <- pmax(c(S_vec[1] - S_vec[2], -diff(S_vec[-1])), 1e-6)
    mu_s     <- rho_s * inc + lambda_s
    data.frame(week = 1:n_wks, mu = mu_s, draw = i)
  }, error = function(e) NULL)
})
prior_df <- bind_rows(Filter(Negate(is.null), prior_curves))

p03 <- ggplot() +
  geom_line(data = prior_df, aes(x = week, y = mu, group = draw),
            color = "gray70", alpha = 0.3, linewidth = 0.3) +
  geom_point(data = data.frame(week = 1:n_wks, cases = cases),
             aes(x = week, y = cases), shape = 19, size = 2, color = "black") +
  coord_cartesian(ylim = c(0, max(cases) * 5)) +
  labs(title = "Prior Predictive Check",
       x = "Week", y = "Expected cases (rho * incidence + lambda)") +
  bw_theme
save_plot(p03, "03_prior_predictive.png")
cat("Plot 03 saved.\n")

# ── 3. Compile and fit Stan model ─────────────────────────────────────────────
cat("\n=== Compiling Stan model ===\n")
stan_file <- file.path(proj_dir, "code/sir_model.stan")

# Baseline prior hyperparameters (must match sir_model.stan documentation)
baseline_priors <- list(
  R0_mu       = log(2.0), R0_sigma     = 0.3,
  gamma_mu    = log(0.5), gamma_sigma  = 0.3,
  rho_alpha   = 2,        rho_beta     = 10,
  phi_rate    = 0.5,
  I0_mu       = log(1),   I0_sigma     = 2.0,
  lambda_rate = 0.5
)

stan_data <- c(
  list(N_weeks = n_wks, cases = cases, pop = as.double(N)),
  baseline_priors
)

fit <- stan(
  file    = stan_file,
  data    = stan_data,
  chains  = 4,
  iter    = 3000,
  warmup  = 1500,
  seed    = config$seed,
  control = list(adapt_delta = 0.98, max_treedepth = 15),
  refresh = 200
)

cat("\n=== Convergence Diagnostics ===\n")
sum_fit  <- summary(fit)$summary
params   <- c("R0", "gamma", "rho", "phi", "beta", "I0", "lambda")
diag_df  <- sum_fit[params, c("mean","sd","2.5%","50%","97.5%","n_eff","Rhat")]
print(round(diag_df, 4))

rhat_vals <- diag_df[,"Rhat"]
neff_vals <- diag_df[,"n_eff"]   # bulk ESS

# FIX: also extract tail ESS (needed for reliable 2.5%/97.5% quantile estimates)
# rstan >= 2.21 exposes n_eff_tail via summary; fall back gracefully if absent.
tail_ess_cols <- grep("n_eff_tail", colnames(sum_fit), value = TRUE)
if (length(tail_ess_cols) > 0) {
  tail_ess_vals <- sum_fit[params, tail_ess_cols[1]]
} else {
  # Approximate tail ESS from bayesplot / posterior package if available
  tail_ess_vals <- tryCatch({
    post_arr <- as.array(fit, pars = params)
    apply(post_arr, 3, function(x) posterior::ess_tail(as.vector(x)))
  }, error = function(e) setNames(rep(NA_real_, length(params)), params))
}

cat("\n--- R-hat check (threshold 1.01, Vehtari et al. 2021) ---\n")
if (all(rhat_vals < 1.01, na.rm = TRUE)) {
  cat("PASS: All R-hat < 1.01\n")
} else if (all(rhat_vals < 1.05, na.rm = TRUE)) {
  warning("WARN: R-hat in [1.01, 1.05) — borderline convergence, consider more iterations")
  print(rhat_vals[rhat_vals >= 1.01])
} else {
  warning("FAIL: Some R-hat >= 1.05 — chains have not converged!")
  print(rhat_vals[rhat_vals >= 1.05])
}
cat("--- Bulk ESS check (min 1000 recommended, Vehtari et al. 2021) ---\n")
if (all(neff_vals > 1000, na.rm = TRUE)) {
  cat("PASS: All bulk n_eff > 1000\n")
} else if (all(neff_vals > 400, na.rm = TRUE)) {
  cat("WARN: Some bulk n_eff in [400, 1000) — adequate but marginal for tails:\n")
  print(neff_vals[neff_vals <= 1000])
} else {
  cat("FAIL: Some bulk n_eff <= 400:\n")
  print(neff_vals[neff_vals <= 400])
}
cat("--- Tail ESS check (needed for reliable 2.5%/97.5% CI; min 400 recommended) ---\n")
if (all(is.na(tail_ess_vals))) {
  cat("INFO: Tail ESS not available (install 'posterior' package for tail ESS)\n")
} else if (all(tail_ess_vals > 400, na.rm = TRUE)) {
  cat("PASS: All tail ESS > 400\n")
} else {
  cat("WARN: Some tail ESS <= 400 — credible interval tails may be unreliable:\n")
  print(tail_ess_vals[!is.na(tail_ess_vals) & tail_ess_vals <= 400])
}

# Check for divergent transitions
n_div <- get_num_divergent(fit)
if (n_div > 0) warning(sprintf("DIVERGENCES: %d divergent transitions detected!", n_div))

# ── 4. Extract posterior samples ──────────────────────────────────────────────
post <- rstan::extract(fit)
beta_post   <- post$beta
gamma_post  <- post$gamma
rho_post    <- post$rho
phi_post    <- post$phi
R0_post     <- post$R0
I0_post     <- post$I0
lambda_post <- post$lambda

beta_med   <- median(beta_post)
gamma_med  <- median(gamma_post)
rho_med    <- median(rho_post)
I0_med     <- median(I0_post)
lambda_med <- median(lambda_post)

cat(sprintf("\nPosterior medians: beta=%.4f  gamma=%.4f  rho=%.4f  I0=%.4f  lambda=%.4f\n",
            beta_med, gamma_med, rho_med, I0_med, lambda_med))

# ── Plot 02: SIR compartments with posterior medians ─────────────────────────
sol <- solve_sir(beta_med, gamma_med, I0 = I0_med)
sol_df <- as.data.frame(sol) %>%
  filter(time >= 1) %>%
  mutate(
    week      = time,
    S_lag     = lag(S, default = N - I0_med),
    incidence = pmax(S_lag - S, 1e-6),
    fitted    = rho_med * incidence + lambda_med
  ) %>%
  rename(Susceptible = S, Infectious = I, Recovered = R) %>%
  select(week, Susceptible, Infectious, Recovered, fitted)

comp_long <- sol_df %>%
  pivot_longer(cols = c(Susceptible, Infectious, Recovered),
               names_to = "Compartment", values_to = "Count")

# FIX: replace hardcoded *10 dual-axis scale with dynamic factor N/max(fitted),
# so observed cases and fitted trajectory are visually comparable to compartments.
axis_scale <- N / max(sol_df$fitted)
p02 <- ggplot() +
  geom_line(data = comp_long,
            aes(x = week, y = Count, linetype = Compartment), linewidth = 0.8) +
  geom_line(data = sol_df,
            aes(x = week, y = fitted * axis_scale),
            linetype = "dotted", linewidth = 1.1, color = "black") +
  geom_point(data = data.frame(week = 1:n_wks, cases = cases),
             aes(x = week, y = cases * axis_scale),
             shape = 1, size = 2, color = "black") +
  scale_y_continuous(
    name = "Compartment count",
    sec.axis = sec_axis(~ . / axis_scale, name = "Cases / fitted(t)")
  ) +
  scale_linetype_manual(values = c(Susceptible = "solid",
                                   Infectious   = "dashed",
                                   Recovered    = "dotdash")) +
  labs(title = "SIR Compartments (posterior medians)",
       x = "Week", linetype = "") +
  bw_theme +
  theme(legend.position = "bottom")
save_plot(p02, "02_sir_compartments.png", w = 8, h = 5)
cat("Plot 02 saved.\n")

# ── Plot 04: Trace plots ──────────────────────────────────────────────────────
posterior_arr <- as.array(fit, pars = c("R0","gamma","rho","phi","I0","lambda"))
color_scheme_set("gray")

p04_trace <- mcmc_trace(posterior_arr,
                         pars = c("R0","gamma","rho","phi","I0","lambda"),
                         facet_args = list(nrow = 6, labeller = label_parsed)) +
  labs(title = "MCMC Trace Plots") +
  bw_theme
save_plot(p04_trace, "04_trace_plots.png", w = 9, h = 10)
cat("Plot 04 saved.\n")

# ── Plot 05: Posterior histograms ─────────────────────────────────────────────
make_hist <- function(x, lab, xlab = lab) {
  med <- median(x); lo <- quantile(x, 0.025); hi <- quantile(x, 0.975)
  ggplot(data.frame(v = x), aes(x = v)) +
    geom_histogram(fill = "gray70", color = "black", bins = 40) +
    geom_vline(xintercept = med, linetype = "solid",  linewidth = 0.8) +
    geom_vline(xintercept = lo,  linetype = "dashed", linewidth = 0.6) +
    geom_vline(xintercept = hi,  linetype = "dashed", linewidth = 0.6) +
    labs(title = lab, x = xlab, y = "Count") + bw_theme
}

h_beta   <- make_hist(beta_post,   expression(beta),      "beta")
h_gamma  <- make_hist(gamma_post,  expression(gamma),     "gamma")
h_rho    <- make_hist(rho_post,    expression(rho),       "rho")
h_phi    <- make_hist(phi_post,    expression(phi),       "phi")
h_R0     <- make_hist(R0_post,     expression(R[0]),      "R0")
h_I0     <- make_hist(I0_post,     expression(I[0]),      "I0")
h_lambda <- make_hist(lambda_post, expression(lambda),    "lambda")

p05 <- grid.arrange(h_beta, h_gamma, h_rho, h_phi, h_R0, h_I0, h_lambda,
                    nrow = 3, ncol = 3,
                    top = "Posterior Distributions (median + 95% CI)")
ggsave(file.path(plots_dir, "05_posterior_histograms.png"),
       plot = p05, width = 12, height = 9, dpi = 200, bg = "white")
cat("Plot 05 saved.\n")

# ── Plot 06: Pair plots ───────────────────────────────────────────────────────
pair_df <- data.frame(beta = beta_post, gamma = gamma_post,
                      rho  = rho_post,  phi   = phi_post)
idx <- sample(nrow(pair_df), min(1000, nrow(pair_df)))
p06 <- ggpairs(pair_df[idx, ],
               upper = list(continuous = wrap("cor", size = 3, color = "black")),
               lower = list(continuous = wrap("points", alpha = 0.15,
                                               size = 0.5, color = "black")),
               diag  = list(continuous = wrap("densityDiag",
                                               fill = "gray70", color = "black"))) +
  labs(title = "Joint Posterior Distributions") + bw_theme
ggsave(file.path(plots_dir, "06_pair_plots.png"),
       plot = p06, width = 9, height = 8, dpi = 200, bg = "white")
cat("Plot 06 saved.\n")

# ── 5. Posterior predictive check ─────────────────────────────────────────────
mu_mat  <- post$mu
mu_med  <- apply(mu_mat, 2, median)
mu_lo50 <- apply(mu_mat, 2, quantile, 0.25)
mu_hi50 <- apply(mu_mat, 2, quantile, 0.75)
mu_lo90 <- apply(mu_mat, 2, quantile, 0.05)
mu_hi90 <- apply(mu_mat, 2, quantile, 0.95)

pp_df <- data.frame(week = 1:n_wks,
                    med  = mu_med, lo50 = mu_lo50, hi50 = mu_hi50,
                    lo90 = mu_lo90, hi90 = mu_hi90, cases = cases)

ss_res <- sum((cases - mu_med)^2)
ss_tot <- sum((cases - mean(cases))^2)
R2 <- 1 - ss_res / ss_tot
cat(sprintf("\nPosterior predictive R² = %.3f  (note: supplementary metric only)\n", R2))

# ── Plot: posterior_predictive.png ────────────────────────────────────────────
# Proper posterior predictive check: full posterior predictive intervals of
# E[cases | theta] integrated over the posterior (mu_mat), plus observed data.
# Shaded bands = 50% and 90% posterior predictive intervals of the mean mu.
# Dots = observed weekly cases.
p_pp <- ggplot(pp_df, aes(x = week)) +
  geom_ribbon(aes(ymin = lo90, ymax = hi90),
              fill = "gray80", alpha = 0.8) +
  geom_ribbon(aes(ymin = lo50, ymax = hi50),
              fill = "gray55", alpha = 0.7) +
  geom_line(aes(y = med), color = "black", linewidth = 1.0) +
  geom_point(aes(y = cases), shape = 19, size = 2.8, color = "black") +
  annotate("label",
           x = 1, y = max(cases) * 0.97,
           label = sprintf(
             "Posterior predictive check\n90%% PI: gray  |  50%% PI: dark gray\nR\u00b2 = %.3f  (supplementary only)",
             R2),
           hjust = 0, vjust = 1, size = 3.5, family = "serif",
           fill = "white", label.size = 0.3,
           label.padding = unit(0.35, "lines")) +
  scale_y_continuous(limits = c(0, max(cases) * 1.12),
                     breaks = pretty_breaks(6)) +
  labs(
    title    = "Posterior Predictive Check — Bayesian SIR Model",
    subtitle = paste0(
      "Black line: posterior median E[cases | \u03b8]  |  ",
      "Bands: 50% and 90% posterior predictive intervals  |  ",
      "Dots: observed"
    ),
    x       = "Week (2025)",
    y       = "Weekly reported cases",
    caption = paste0(
      "Intervals are of E[cases | \u03b8] integrated over the full posterior.\n",
      "They represent uncertainty in the epidemic trajectory, not observation noise.\n",
      "For intervals including NegBin observation noise, see plots/08_posterior_predictive_sim.png"
    )
  ) +
  bw_theme +
  theme(
    plot.caption = element_text(size = 8, color = "gray40", hjust = 0),
    plot.subtitle = element_text(size = 9.5, color = "gray30")
  )
save_plot(p_pp, "posterior_predictive.png", w = 10, h = 6)
cat("Plot saved: posterior_predictive.png\n")

# ── LOO-CV (Vehtari et al. 2017 — primary model evaluation metric) ────────────
cat("\n=== LOO Cross-Validation ===\n")
log_lik_mat <- extract_log_lik(fit, parameter_name = "log_lik", merge_chains = FALSE)
loo_result  <- loo(log_lik_mat, r_eff = relative_eff(exp(log_lik_mat)))
cat("\nLOO summary:\n")
print(loo_result)
loo_elpd    <- loo_result$estimates["elpd_loo", "Estimate"]
loo_se      <- loo_result$estimates["elpd_loo", "SE"]
cat(sprintf("\nELPD_LOO = %.2f (SE = %.2f)\n", loo_elpd, loo_se))

# Flag any Pareto k > 0.7 (unreliable observations)
k_vals  <- loo_result$pointwise[, "influence_pareto_k"]
n_bad_k <- sum(k_vals > 0.7)
if (n_bad_k > 0) {
  cat(sprintf("WARNING: %d observations have Pareto k > 0.7 (weeks: %s)\n",
              n_bad_k, paste(which(k_vals > 0.7), collapse = ", ")))
} else {
  cat("PASS: All Pareto k < 0.7 — LOO estimates reliable\n")
}

# ── (Plot 07 removed due to misleading visualization of CrI on the mean) ──────

# ── Plot 08: Simulated observations ──────────────────────────────────────────
yrep_mat <- post$cases_rep
draw_idx <- sample(nrow(yrep_mat), min(200, nrow(yrep_mat)))
yrep_long <- as.data.frame(t(yrep_mat[draw_idx, ])) %>%
  mutate(week = 1:n_wks) %>%
  pivot_longer(-week, names_to = "draw", values_to = "y")

p08 <- ggplot() +
  geom_line(data = yrep_long, aes(x = week, y = y, group = draw),
            color = "gray70", alpha = 0.2, linewidth = 0.3) +
  geom_point(data = data.frame(week = 1:n_wks, cases = cases),
             aes(x = week, y = cases), shape = 19, size = 2.5, color = "black") +
  labs(title = "Posterior Predictive — Simulated Observations",
       x = "Week", y = "Cases") + bw_theme
save_plot(p08, "08_posterior_predictive_sim.png")
cat("Plot 08 saved.\n")

# ── Plot 09: R0 posterior ─────────────────────────────────────────────────────
p09 <- ggplot(data.frame(R0 = R0_post), aes(x = R0)) +
  geom_histogram(fill = "gray70", color = "black", bins = 50) +
  geom_vline(xintercept = 1.0,             linetype = "dashed", linewidth = 1.0) +
  geom_vline(xintercept = median(R0_post), linetype = "solid",  linewidth = 0.9) +
  annotate("text", x = 1.02, y = Inf, label = "Epidemic\nthreshold",
           hjust = 0, vjust = 1.5, size = 3.5, family = "serif") +
  annotate("text", x = median(R0_post) + 0.02, y = Inf,
           label = sprintf("Median = %.2f", median(R0_post)),
           hjust = 0, vjust = 3.0, size = 3.5, family = "serif") +
  labs(title = expression("Posterior Distribution of " * R[0]),
       x = expression(R[0]), y = "Count") + bw_theme
save_plot(p09, "09_R0_distribution.png")
cat("Plot 09 saved.\n")

# ── Plot 10: Residuals ────────────────────────────────────────────────────────
resid_df <- data.frame(week = 1:n_wks,
                       residual = cases - mu_med, fitted = mu_med)

r10a <- ggplot(resid_df, aes(x = week, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(shape = 19, size = 2) +
  geom_line(linewidth = 0.4, color = "gray50") +
  labs(title = "Residuals Over Time", x = "Week", y = "Residual") + bw_theme

r10b <- ggplot(resid_df, aes(x = fitted, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(shape = 19, size = 2) +
  labs(title = "Residuals vs. Fitted", x = "Fitted", y = "Residual") + bw_theme

p10 <- grid.arrange(r10a, r10b, nrow = 1)
ggsave(file.path(plots_dir, "10_residuals.png"),
       plot = p10, width = 10, height = 4.5, dpi = 200, bg = "white")
cat("Plot 10 saved.\n")

# ── 6. Save results summary ───────────────────────────────────────────────────
q <- function(x, p) quantile(x, p, names = FALSE)

results_list <- list(
  N = N, n_weeks = n_wks,
  total_cases = sum(cases), peak_cases = max(cases),
  peak_week   = which.max(cases) - 1L,
  summary = list(
    # Note: beta and gamma are intentionally omitted as they are perfectly correlated
    # and unidentifiable standalone. Only R0 and infectious period (1/gamma) are reported.
    infectious_period_weeks = list(
                  mean=mean(1/gamma_post), sd=sd(1/gamma_post),
                  q2.5=q(1/gamma_post,.025), q50=q(1/gamma_post,.5), q97.5=q(1/gamma_post,.975)),
    rho    = list(mean=mean(rho_post),   sd=sd(rho_post),
                  q2.5=q(rho_post,.025), q50=q(rho_post,.5),  q97.5=q(rho_post,.975),
                  rhat=diag_df["rho","Rhat"],    ess=diag_df["rho","n_eff"]),
    phi    = list(mean=mean(phi_post),   sd=sd(phi_post),
                  q2.5=q(phi_post,.025), q50=q(phi_post,.5),  q97.5=q(phi_post,.975),
                  rhat=diag_df["phi","Rhat"],    ess=diag_df["phi","n_eff"]),
    I0     = list(mean=mean(I0_post),    sd=sd(I0_post),
                  q2.5=q(I0_post,.025),  q50=q(I0_post,.5),   q97.5=q(I0_post,.975),
                  rhat=diag_df["I0","Rhat"],     ess=diag_df["I0","n_eff"]),
    lambda = list(mean=mean(lambda_post),sd=sd(lambda_post),
                  q2.5=q(lambda_post,.025),q50=q(lambda_post,.5),q97.5=q(lambda_post,.975),
                  rhat=diag_df["lambda","Rhat"], ess=diag_df["lambda","n_eff"])
  ),
  # FIX: R0 Rhat now read from Stan summary (was incorrectly NA before)
  R0  = list(mean=mean(R0_post), sd=sd(R0_post),
             q2.5=q(R0_post,.025), q50=q(R0_post,.5), q97.5=q(R0_post,.975),
             rhat=diag_df["R0","Rhat"], ess=diag_df["R0","n_eff"]),
  fit = list(
    # NOTE: R2 here is a frequentist pseudo-R² applied to posterior medians.
    # It is a supplementary metric only; LOO-ELPD is the primary fit criterion.
    R2   = R2,
    RMSE = sqrt(mean(resid_df$residual^2)),
    elpd_loo = loo_elpd,
    elpd_loo_se = loo_se,
    n_pareto_k_bad = n_bad_k
  )
)

write(toJSON(results_list, auto_unbox = TRUE, pretty = TRUE),
      file.path(out_dir, "results_R.json"))
cat("\nResults saved to outputs/results_R.json\n")
cat("\n=== Analysis complete ===\n")
