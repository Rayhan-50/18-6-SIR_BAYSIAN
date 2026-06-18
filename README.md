# Bayesian SIR Epidemic Model

**Raihan Research Group | 2026**  
**Status:** Publication-ready pipeline

A fully reproducible Bayesian workflow for fitting an incidence-based SIR model to weekly epidemic surveillance data. The model uses a Negative-Binomial observation equation with an explicit reporting fraction (ρ) and background endemic rate (λ), fitted via Stan MCMC with full LOO cross-validation and prior sensitivity analysis.

---

## Quick Start

Reproduce the full analysis in one command:

```bash
Rscript code/run_all.R
```

This runs all steps in order, validates outputs, and saves `outputs/session_info.txt`.

---

## Repository Structure

```
├── config.yml                     # Master config: population N, seed, paths
├── README.md                      # This file
│
├── code/
│   ├── run_all.R                  # ★ Master orchestration (run this)
│   ├── prepare_data.R             # Step 1: raw Excel → clean CSV
│   ├── analysis.R                 # Step 2: Stan MCMC → results_R.json + plots 01–10
│   ├── loo_sensitivity.R          # Step 3: LOO-CV + prior sensitivity → plots 11–15
│   ├── plot_fitted.R              # Step 4: publication-quality fitted plots
│   ├── run_sbc.R                  # Step 5: Simulation-Based Calibration
│   └── sir_model.stan             # Bayesian SIR model (Stan)
│
├── data/
│   ├── unified_weekly_dataset.xlsx        # Raw source data (Sheet1)
│   └── clean_epidemic_dataset_2025.csv    # Processed aggregate (52 weeks)
│
├── outputs/
│   ├── results_R.json             # Posterior summaries + LOO fit metrics
│   ├── loo_sensitivity_results.json # Sensitivity scenarios + PPC coverage
│   ├── sbc_results.json           # SBC rank statistics
│   ├── session_info.txt           # R session + package versions
│   └── manuscript_draft.md        # Publication-ready manuscript draft
│
└── plots/
    ├── 01_raw_data.png
    ├── 02_sir_compartments.png
    ├── 03_prior_predictive.png
    ├── 04_trace_plots.png
    ├── 05_posterior_histograms.png
    ├── 06_pair_plots.png
    ├── 08_posterior_predictive_sim.png
    ├── 09_R0_distribution.png
    ├── 10_residuals.png
    ├── 11_loo_pareto_k.png
    ├── 12_sensitivity_R0.png
    ├── 13_sensitivity_rho.png
    ├── 14_elpd_sensitivity.png
    ├── 15_ppc_coverage.png
    ├── fitted_model_presentation.png
    └── fitted_model_with_residuals.png
```

---

## Data Lineage

```
data/unified_weekly_dataset.xlsx  (Sheet1)
        ↓  code/prepare_data.R
data/clean_epidemic_dataset_2025.csv
        ↓  code/analysis.R
outputs/results_R.json
```

`prepare_data.R` will **stop with an error** if:
- `Sheet1` is missing from the Excel file
- There are missing values, negative counts, duplicate dates, or non-weekly spacing

---

## Configuration

All global constants are stored in [`config.yml`](config.yml):

```yaml
population_N: 11750   # study catchment population
seed: 20260618        # master MCMC seed (all scripts use this)
paths:
  raw_data:        data/unified_weekly_dataset.xlsx
  clean_data:      data/clean_epidemic_dataset_2025.csv
  results_json:    outputs/results_R.json
  sensitivity_json: outputs/loo_sensitivity_results.json
  stan_model:      code/sir_model.stan
  plots_dir:       plots/
```

**To change population N or the seed**, edit `config.yml` only — all scripts read from it.

---

## Model Summary

| Component | Specification |
|-----------|--------------|
| ODE solver | RK45 (`ode_rk45` in Stan) |
| Likelihood | Negative-Binomial₂(μ(t), ϕ) |
| μ(t) | ρ · [S(t−1) − S(t)] + λ |
| Primary parameter | R₀ = β/γ (identifiable) |
| Chains | 4 × 1,500 post-warmup samples |
| adapt_delta | 0.98 |
| Model check | LOO-CV (Vehtari et al. 2017) |
| Calibration | SBC (Talts et al. 2018) |

> **Identifiability note:** β and γ individually are **not** reported — only R₀ and the infectious period (1/γ) are identifiable from weekly case counts. See `outputs/manuscript_draft.md` §4.2.

---

## Prior Hyperparameters

All priors are passed as **data block parameters** in `sir_model.stan`, enabling full sensitivity analysis without recompilation.

| Parameter | Baseline prior | 95% prior mass |
|-----------|---------------|----------------|
| R₀ | LN(log 2.0, 0.3) | [1.1, 3.6] |
| γ | LN(log 0.5, 0.3) | [0.28, 0.89] wk⁻¹ |
| ρ | Beta(2, 10) | [0.03, 0.32] |
| ϕ | Exp(0.5) | mean = 2 |
| I₀ | LN(log 1, 2.0), bounded ≥ 1 | very diffuse |
| λ | Exp(0.5) | weakly informative |

---

## R Dependencies

Install with `renv::restore()` (uses `renv.lock`):

```r
# If renv is not installed:
install.packages("renv")
renv::restore()
```

Key packages:
- `rstan` — Stan MCMC interface
- `loo` — LOO cross-validation (Vehtari et al. 2017)
- `deSolve` — ODE solver (R-side, for plots)
- `ggplot2`, `bayesplot`, `GGally`, `gridExtra` — visualisation
- `dplyr`, `tidyr`, `readxl` — data manipulation
- `jsonlite` — JSON I/O
- `yaml` — config loading

---

## Key Results (last run)

| Quantity | Posterior median | 95% CrI |
|----------|-----------------|---------|
| R₀ | 1.60 | [1.36, 2.05] |
| Infectious period (1/γ) | 1.52 wks | [0.94, 2.53] |
| Reporting fraction ρ | 0.103 | [0.078, 0.142] |
| Background rate λ | 1.15 cases/wk | [0.67, 1.76] |
| LOO-ELPD | −124.7 (SE 7.2) | — |
| Pareto-k > 0.7 | 0 | — |

---

## References

1. Vehtari A, Gelman A, Gabry J. (2017). Practical Bayesian model evaluation using LOO-CV and WAIC. *Statistics and Computing*, 27(5):1413–1432.
2. Vehtari A et al. (2021). Rank-normalization, folding, and localization: An improved R-hat. *Bayesian Analysis*, 16(2):667–718.
3. Talts S et al. (2018). Validating Bayesian inference algorithms with SBC. *arXiv:1804.06788*.
4. Stan Development Team. (2024). *Stan Modeling Language Reference Manual*. https://mc-stan.org/
