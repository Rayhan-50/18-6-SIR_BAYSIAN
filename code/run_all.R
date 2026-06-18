# =============================================================================
# run_all.R — Master Orchestration Script
# Bayesian SIR Epidemic Model | Raihan Research Group
# =============================================================================
# PURPOSE:
#   Execute the full analysis pipeline from raw data to final outputs in a
#   single, reproducible run. All intermediate outputs are validated.
#
# EXECUTION ORDER:
#   1. prepare_data.R   — raw Excel → clean CSV
#   2. analysis.R       — Stan MCMC → results_R.json + plots 01-10
#   3. loo_sensitivity.R — LOO-CV + prior sensitivity → plots 11-15
#   4. plot_fitted.R    — publication-quality fitted plots
#   5. run_sbc.R        — Simulation-Based Calibration (if present)
#
# USAGE:
#   Rscript code/run_all.R
#   or: source("code/run_all.R")  from within R with proj_dir set
#
# OUTPUTS:
#   outputs/results_R.json
#   outputs/loo_sensitivity_results.json
#   outputs/session_info.txt
#   plots/*.png
# =============================================================================

suppressPackageStartupMessages(library(yaml))

cat("================================================================\n")
cat("  Bayesian SIR Model — Full Pipeline\n")
cat(sprintf("  Started: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
cat("================================================================\n\n")

# ── Resolve project root ──────────────────────────────────────────────────────
proj_dir <- tryCatch(
  normalizePath(file.path(dirname(sys.frame(1)$ofile), ".."), mustWork = TRUE),
  error = function(e) {
    # Fallback: use working directory if called interactively
    wd <- normalizePath(getwd())
    message("NOTE: Could not detect script path; using working directory: ", wd)
    wd
  }
)
cat(sprintf("Project root : %s\n\n", proj_dir))

# ── Load config ───────────────────────────────────────────────────────────────
config_path <- file.path(proj_dir, "config.yml")
if (!file.exists(config_path))
  stop("config.yml not found at: ", config_path)
config <- yaml::read_yaml(config_path)
cat(sprintf("Population N : %d\n", config$population_N))
cat(sprintf("Master seed  : %d\n\n", config$seed))

# ── Helper: run one script step ───────────────────────────────────────────────
run_step <- function(label, script_rel_path) {
  script_abs <- file.path(proj_dir, script_rel_path)
  if (!file.exists(script_abs)) {
    cat(sprintf("[SKIP] %s — file not found: %s\n\n", label, script_abs))
    return(invisible(FALSE))
  }
  cat(sprintf("── [START] %s ──────────────────────────────────\n", label))
  cat(sprintf("   Script: %s\n", script_rel_path))
  t0 <- proc.time()["elapsed"]
  tryCatch(
    {
      # source() runs the script in its own clean environment but shares
      # the proj_dir lookup mechanism (sys.frame / getwd fallback).
      source(script_abs, local = FALSE, echo = FALSE)
      elapsed <- round(proc.time()["elapsed"] - t0, 1)
      cat(sprintf("── [DONE]  %s (%.1f s) ──────────────────────────\n\n",
                  label, elapsed))
      invisible(TRUE)
    },
    error = function(e) {
      cat(sprintf("── [ERROR] %s\n", label))
      cat(sprintf("   Message: %s\n\n", conditionMessage(e)))
      invisible(FALSE)
    }
  )
}

# ── Pipeline steps ────────────────────────────────────────────────────────────
steps_ok <- logical(0)

steps_ok["prepare_data"]    <- run_step("Step 1: Data Preparation",        "code/prepare_data.R")
steps_ok["analysis"]        <- run_step("Step 2: Bayesian Analysis (Stan)", "code/analysis.R")
steps_ok["loo_sensitivity"] <- run_step("Step 3: LOO + Sensitivity",        "code/loo_sensitivity.R")
steps_ok["plot_fitted"]     <- run_step("Step 4: Publication Fitted Plots", "code/plot_fitted.R")
steps_ok["run_sbc"]         <- run_step("Step 5: Simulation-Based Cal.",    "code/run_sbc.R")

# ── Validate key output files ─────────────────────────────────────────────────
cat("================================================================\n")
cat("  OUTPUT VALIDATION\n")
cat("================================================================\n")

expected_outputs <- c(
  "data/clean_epidemic_dataset_2025.csv",
  "outputs/results_R.json",
  "outputs/loo_sensitivity_results.json",
  "plots/01_raw_data.png",
  "plots/02_sir_compartments.png",
  "plots/03_prior_predictive.png",
  "plots/04_trace_plots.png",
  "plots/05_posterior_histograms.png",
  "plots/06_pair_plots.png",
  "plots/08_posterior_predictive_sim.png",
  "plots/09_R0_distribution.png",
  "plots/10_residuals.png",
  "plots/11_loo_pareto_k.png",
  "plots/12_sensitivity_R0.png",
  "plots/13_sensitivity_rho.png",
  "plots/14_elpd_sensitivity.png",
  "plots/15_ppc_coverage.png",
  "plots/fitted_model_presentation.png",
  "plots/fitted_model_with_residuals.png"
)

all_valid <- TRUE
for (f in expected_outputs) {
  abs_f  <- file.path(proj_dir, f)
  exists <- file.exists(abs_f)
  size   <- if (exists) file.size(abs_f) else NA_integer_
  status <- if (!exists) "MISSING" else if (size == 0) "EMPTY" else "OK"
  if (status != "OK") all_valid <- FALSE
  cat(sprintf("  [%-7s] %s%s\n",
              status, f,
              if (!is.na(size)) sprintf(" (%s bytes)", format(size, big.mark=",")) else ""))
}
cat("\n")
if (all_valid) {
  cat("VALIDATION: PASS — all expected outputs present and non-empty.\n")
} else {
  cat("VALIDATION: WARN — some outputs missing or empty (see above).\n")
}

# ── Session info ──────────────────────────────────────────────────────────────
si_path <- file.path(proj_dir, "outputs", "session_info.txt")
si_text <- capture.output({
  cat("================================================================\n")
  cat("  SESSION INFO\n")
  cat(sprintf("  Pipeline completed: %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
  cat(sprintf("  Population N: %d  |  Seed: %d\n",
              config$population_N, config$seed))
  cat("================================================================\n\n")
  print(sessionInfo())
})
writeLines(si_text, si_path)
cat(sprintf("\nSession info saved to outputs/session_info.txt\n"))

# ── Summary ───────────────────────────────────────────────────────────────────
cat("\n================================================================\n")
cat("  PIPELINE SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  %-30s  %s\n", "Step", "Status"))
cat(sprintf("  %s\n", strrep("-", 40)))
for (nm in names(steps_ok)) {
  cat(sprintf("  %-30s  %s\n", nm,
              if (isTRUE(steps_ok[nm])) "PASS" else if (isFALSE(steps_ok[nm])) "FAIL/SKIP" else "?"))
}
cat(sprintf("\n  Completed: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
cat("================================================================\n")
