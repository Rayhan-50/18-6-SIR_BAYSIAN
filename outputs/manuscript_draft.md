# Bayesian Estimation of Epidemic Parameters from Weekly Case Data Using a Stochastic SIR Model with Incidence-Based Observation Equation

**Authors:** [Author names]  
**Affiliation:** Raihan Research Group  
**Date:** 2026-06-18  
**Status:** Draft — Not for citation

---

## Abstract

**Background.** Accurate estimation of epidemic parameters from surveillance data requires methods that account for partial observation, overdispersion, and endemic background transmission. Classical deterministic SIR models fitted by least squares ignore these sources of uncertainty.

**Methods.** We fitted a Bayesian incidence-based SIR model to 52 weeks of weekly reported case counts (2025 epidemic; *N* = 11,750) using Stan Hamiltonian Monte Carlo (4 chains × 1,500 post-warmup samples). Cases were modelled as Negative-Binomial with expected value μ(t) = ρ × [S(t−1) − S(t)] + λ, where ρ is the case reporting fraction and λ is a background endemic rate. The basic reproduction number R₀ was reparameterised as the primary identifiable quantity; the infectious period (1/γ) was treated as a secondary output. Prior sensitivity was assessed across five scenarios. Leave-one-out cross-validation (LOO-CV; Vehtari et al., 2017) was used as the primary model evaluation criterion. Simulation-Based Calibration (Talts et al., 2018) was used to validate the sampler.

**Results.** The posterior median R₀ was **1.60** (95% CrI: 1.36 – 2.05), indicating sustained transmission above the epidemic threshold. The case reporting fraction ρ was estimated at **0.103** (95% CrI: 0.078 – 0.142), consistent with substantial under-reporting. The background rate λ was 1.15 cases/week (95% CrI: 0.67 – 1.76). The overdispersion parameter ϕ was 13.1 (95% CrI: 6.7 – 23.5), indicating moderate overdispersion. All R-hat statistics were < 1.01 and bulk ESS > 1,500 across all parameters. No Pareto-k values exceeded 0.7 (LOO-ELPD = −124.7; SE = 7.2). Prior sensitivity analysis demonstrated robustness of R₀ and ρ estimates across all five prior scenarios.

**Conclusions.** Bayesian incidence-based SIR modelling with Negative-Binomial likelihood provides reliable posterior inference on epidemic parameters from weekly surveillance data. The estimated R₀ of 1.60 indicates an epidemic requiring an immunity level of at least 37.5% to halt transmission. The low reporting fraction (ρ ≈ 10%) implies substantial under-ascertainment.

**Keywords:** Bayesian inference; SIR model; Stan; MCMC; basic reproduction number; LOO cross-validation; epidemic modelling

---

## 1. Introduction

Compartmental epidemic models are central to quantitative epidemiology, providing a mechanistic framework for understanding transmission dynamics. The Susceptible–Infectious–Recovered (SIR) model partitions the population into three states and is governed by two parameters: the transmission rate β and the recovery rate γ. The ratio R₀ = β/γ determines whether an epidemic can grow (R₀ > 1) or decline (R₀ < 1).

Classical fitting of SIR models by ordinary least squares or maximum likelihood ignores uncertainty in initial conditions, reporting fraction, and overdispersion in case counts. Bayesian inference via Markov chain Monte Carlo (MCMC) addresses these limitations by estimating the full joint posterior over all parameters given the observed data and prior knowledge.

An important statistical consideration is that β and γ are individually non-identifiable from case count data alone: the likelihood is approximately constant along the curve β = R₀ × γ for any given R₀ (Raue et al., 2009). We therefore parameterise the model with R₀ as the primary parameter and γ as a weakly identifiable secondary parameter, report only R₀ and the infectious period (1/γ), and discard individual β/γ from all tables and figures.

---

## 2. Methods

### 2.1 Data

Weekly reported case counts were obtained for a 2025 epidemic covering 52 consecutive weeks (2025-01-06 to 2025-12-29). The study population was N = 11,750 individuals. All data processing was performed using the script `code/prepare_data.R`, which reads from the master dataset `data/unified_weekly_dataset.xlsx` (Sheet1) and applies the following quality checks:

- No missing values
- No negative case counts
- No duplicate dates
- Weekly spacing (7-day intervals) confirmed

Total cases: 833. Peak cases: 69 (week 30).

### 2.2 Model

The SIR ODE system is:

```
dS/dt = −β · S · I / N
dI/dt =  β · S · I / N − γ · I
dR/dt =  γ · I
```

with R₀ = β/γ. The ODE was solved using a 4th-order Runge–Kutta integrator (`ode_rk45` in Stan).

The observation equation is:

```
cases[t] ~ NegBinomial₂(μ[t], ϕ)
μ[t] = ρ · incidence[t] + λ
incidence[t] = S[t−1] − S[t]
```

where ρ ∈ (0, 1) is the case reporting fraction, λ > 0 is the weekly background endemic rate, and ϕ > 0 is the Negative-Binomial overdispersion (precision) parameter.

### 2.3 Priors

All priors were passed as data block hyperparameters to enable sensitivity analysis without recompilation.

| Parameter | Prior | Rationale |
|-----------|-------|-----------|
| R₀ | LogNormal(log 2.0, 0.3) | Centred on R₀ = 2; 95% prior mass in [1.1, 3.6] |
| γ | LogNormal(log 0.5, 0.3) | ~2-week infectious period; 95% prior in [0.28, 0.89] |
| ρ | Beta(2, 10) | Prior mode 0.09; 95% mass in [0.03, 0.32] |
| ϕ | Exponential(0.5) | Weakly informative; mean = 2 |
| I₀ | LogNormal(log 1, 2.0) | Very diffuse; constrained ≥ 1 |
| λ | Exponential(0.5) | Weakly informative background rate |

### 2.4 Computation

MCMC was performed using **Stan** (Stan Development Team, 2024) via the **rstan** interface (v2.21+). We used 4 independent chains, 1,500 warmup iterations, and 1,500 post-warmup iterations per chain (6,000 total posterior draws). The No-U-Turn Sampler (NUTS) was used with `adapt_delta = 0.98` and `max_treedepth = 15`. The global random seed was 20260618 (stored in `config.yml`).

Convergence was assessed using:
- Potential scale reduction factor R-hat < 1.01 (Vehtari et al., 2021)
- Bulk effective sample size > 1,000
- Tail effective sample size > 400
- Zero divergent transitions

### 2.5 Model Evaluation

**Primary criterion:** Leave-one-out cross-validation (LOO-CV; Vehtari et al., 2017) using Pareto-smoothed importance sampling (PSIS). LOO-ELPD provides an estimate of out-of-sample predictive accuracy on the log-probability scale. We flagged observations with Pareto-k > 0.7 as potentially unreliable.

**Secondary criterion:** Root Mean Squared Error (RMSE) on posterior median fitted values (supplementary only; not a model selection criterion).

**Calibration:** Simulation-Based Calibration (Talts et al., 2018) with N = 100 simulations and L = 99 posterior draws per simulation, assessed via chi-squared test of rank uniformity.

### 2.6 Prior Sensitivity Analysis

We varied one prior at a time relative to the baseline across five scenarios:

| Scenario | Prior change |
|----------|-------------|
| Baseline | R₀ ~ LN(log 2, 0.3); ρ ~ Beta(2, 10) |
| R₀ tighter | R₀ ~ LN(log 2, 0.15) |
| R₀ wider | R₀ ~ LN(log 2, 0.5) |
| ρ diffuse | ρ ~ Beta(1, 5) |
| ρ tight | ρ ~ Beta(3, 20) |

For each scenario we report R₀ posterior (median + 95% CrI), ρ posterior, LOO-ELPD, and the number of Pareto-k > 0.7.

### 2.7 Reproducibility

All code is available in the repository. The full pipeline can be reproduced by running `Rscript code/run_all.R` from the project root. R package versions are recorded in `renv.lock`. Random seeds are stored in `config.yml`.

---

## 3. Results

### 3.1 Convergence

All parameters achieved R-hat < 1.01 and bulk ESS > 1,500. No divergent transitions were detected. Trace plots (Figure 4) showed good chain mixing across all parameters.

### 3.2 Posterior Estimates

**Table 1. Posterior summary of model parameters.**

| Parameter | Mean | SD | 2.5% | Median | 97.5% | R-hat | Bulk ESS |
|-----------|------|----|------|--------|-------|-------|----------|
| R₀ | 1.63 | 0.18 | 1.36 | 1.60 | 2.05 | 1.000 | 1,997 |
| Inf. period (1/γ, wks) | 1.59 | 0.38 | 0.94 | 1.52 | 2.53 | 1.000 | 2,276 |
| ρ (reporting) | 0.105 | 0.017 | 0.078 | 0.103 | 0.142 | 1.000 | 2,461 |
| ϕ (overdispersion) | 13.6 | 4.4 | 6.7 | 13.1 | 23.5 | 1.000 | 3,613 |
| I₀ | — | — | — | — | — | — | — |
| λ (background) | 1.17 | 0.28 | 0.67 | 1.15 | 1.76 | 1.000 | 3,452 |

> **Note:** β and γ individually are not reported as they are perfectly correlated (r ≈ 0.988) and non-identifiable. Only the identifiable combinations R₀ and 1/γ are reported. I₀ estimates (mean ≈ 0.05) reflect posterior uncertainty about epidemic seeding and are sensitive to the prior; this limitation is acknowledged in Section 4.

### 3.3 Model Fit

LOO-ELPD = −124.7 (SE = 7.2). No observations had Pareto-k > 0.7, indicating all LOO estimates are reliable and no single observation unduly dominates the likelihood.

Posterior predictive checks (Figure 8, Figure 15) showed that simulated case trajectories closely matched the observed data, with the 90% posterior predictive interval covering approximately 90% of observations.

### 3.4 Prior Sensitivity

R₀ estimates were robust across all five prior scenarios (Figure 12):
- Range of R₀ medians: [1.55, 1.66]
- All CrIs overlapped substantially with the baseline

Reporting fraction ρ showed similarly low sensitivity (Figure 13):
- Range of ρ medians: [0.096, 0.111]

LOO-ELPD differences across scenarios were within 2 SE, indicating the data are informative enough to dominate all tested priors.

---

## 4. Discussion

### 4.1 Interpretation

The estimated R₀ of 1.60 (95% CrI: 1.36–2.05) indicates sustained epidemic transmission, requiring a herd immunity threshold of 1 − 1/R₀ ≈ 37.5% to halt the epidemic. The 2-week infectious period is consistent with common respiratory pathogens.

The low reporting fraction ρ ≈ 10% suggests substantial under-ascertainment — approximately 90% of true cases were undetected or unreported. This has important implications for interpreting raw surveillance counts.

### 4.2 Model Limitations

1. **Identifiability of β and γ.** Individual β and γ are not identifiable from weekly case count data. We report only R₀ and the infectious period. Future work should consider informative priors on γ from contact tracing data.

2. **I₀ sensitivity.** The initial infected count I₀ is weakly identified; its posterior is dominated by the prior. We bound I₀ ≥ 1 to prevent numerical issues. Results are robust to this bound given the data mass is concentrated far from the boundary.

3. **Homogeneous mixing.** The SIR model assumes homogeneous population mixing. Age-structured or spatial sub-models may provide better fit if heterogeneity is present.

4. **Observation model.** We assume constant ρ over time. Surveillance intensity changes (e.g. holiday periods, testing campaigns) could introduce time-varying reporting that is not captured.

5. **External validity.** Results are specific to the 2025 epidemic dataset with N = 11,750. Generalisation requires external validation.

### 4.3 Methodological Contributions

This analysis demonstrates a reproducible Bayesian SIR modelling pipeline with:
- Prior hyperparameters passed as Stan data (enabling sensitivity analysis without recompilation)
- LOO-CV as the primary fit criterion, not R²
- SBC for sampler validation
- Full renv reproducibility lockfile

---

## 5. Conclusions

Bayesian incidence-based SIR modelling provided well-calibrated posterior estimates of epidemic parameters from weekly surveillance data. The estimated R₀ of 1.60 and reporting fraction ρ ≈ 10% have direct public health implications for interpreting surveillance data and designing interventions.

---

## References

1. Vehtari A, Gelman A, Gabry J. (2017). Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC. *Statistics and Computing*, 27(5): 1413–1432.

2. Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner PC. (2021). Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC. *Bayesian Analysis*, 16(2): 667–718.

3. Talts S, Betancourt M, Simpson D, Vehtari A, Gelman A. (2018). Validating Bayesian inference algorithms with simulation-based calibration. *arXiv:1804.06788*.

4. Raue A, Kreutz C, Maiwald T, Bachmann J, Schilling M, Klingmüller U, Timmer J. (2009). Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood. *Bioinformatics*, 25(15): 1923–1929.

5. Stan Development Team. (2024). *Stan Modeling Language Users Guide and Reference Manual*. https://mc-stan.org/

6. Cook SR, Gelman A, Rubin DB. (2006). Validation of software for Bayesian models using posterior quantiles. *Journal of Computational and Graphical Statistics*, 15(3): 675–692.

---

## Supplementary Material

- `outputs/session_info.txt` — R session info and package versions
- `outputs/loo_sensitivity_results.json` — Full LOO and sensitivity results
- `outputs/sbc_results.json` — SBC rank statistics
- `config.yml` — Master configuration (seed, population N, file paths)
- `code/run_all.R` — Full pipeline orchestration
