# =============================================================================
# Data Preparation Script — Bayesian SIR Epidemic Model
# Raihan Research Group | 2026-06-18
# =============================================================================
# PURPOSE:
#   This script documents how the analysis-ready CSV files were constructed
#   from the unified source data (unified_weekly_dataset.xlsx).
#   Run this script FIRST before any analysis.
#
# INPUTS:
#   data/unified_weekly_dataset.xlsx   — master dataset (all sites + aggregate)
#
# OUTPUTS:
#   data/clean_epidemic_dataset_2025.csv  — aggregate weekly counts (52 weeks)
#
# EXECUTION:
#   Rscript code/prepare_data.R
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(yaml)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
proj_dir <- tryCatch(
  normalizePath(file.path(dirname(sys.frame(1)$ofile), ".."), mustWork = TRUE),
  error = function(e) getwd()
)
data_dir <- file.path(proj_dir, "data")
xlsx_path <- file.path(data_dir, "unified_weekly_dataset.xlsx")

if (!file.exists(xlsx_path)) {
  stop("Source file not found: ", xlsx_path,
       "\nPlace unified_weekly_dataset.xlsx in the data/ directory and re-run.")
}

# ── Load config ───────────────────────────────────────────────────────────────
config <- yaml::read_yaml(file.path(proj_dir, "config.yml"))

cat("=== Data Preparation ===\n")
cat(sprintf("Source: %s\n", xlsx_path))
cat(sprintf("File size: %d bytes\n\n", file.size(xlsx_path)))

# ── Read master workbook ───────────────────────────────────────────────────────
# Sheet structure (document here exactly):
#   Sheet "Sheet1"  : columns [date, cases]   — national/regional aggregate
sheet_names <- excel_sheets(xlsx_path)
cat("Sheets found in xlsx:", paste(sheet_names, collapse = ", "), "\n\n")

# Helper: read one sheet and standardise
read_site_sheet <- function(path, sheet) {
  df <- read_excel(path, sheet = sheet) %>%
    rename_with(tolower) %>%
    select(date = any_of(c("date", "week_date", "week")),
           cases = any_of(c("cases", "count", "n_cases"))) %>%
    mutate(date = as.Date(date)) %>%
    arrange(date) %>%
    mutate(week_index = row_number() - 1L)
  df
}

# ── Population assumptions ─────────────────────────────────────────────────────
# IMPORTANT: N values below must be verified against the study protocol.
# These are the values used in analysis.R.
#
N_aggregate <- config$population_N
cat("=== Population Assumptions ===\n")
cat(sprintf("  N_aggregate : %d (loaded from config.yml)\n\n", N_aggregate))

# ── Process aggregate dataset ─────────────────────────────────────────────────
cat("--- Processing: Aggregate ---\n")
# Sheet1 covers 2025-01-06 to 2025-12-29 (52 weeks, week_index 0-51)
if ("Sheet1" %in% sheet_names) {
  agg <- read_site_sheet(xlsx_path, "Sheet1")
} else {
  stop("Sheet 'Sheet1' not found in the raw excel file. Data lineage is broken.")
}

cat(sprintf("  Rows: %d | Date range: %s to %s\n",
            nrow(agg), min(agg$date), max(agg$date)))
cat(sprintf("  Total cases: %d | Peak: %d at week %d\n",
            sum(agg$cases), max(agg$cases), which.max(agg$cases) - 1L))

# Data quality checks
stopifnot("No missing values" = !anyNA(agg))
stopifnot("No negative cases" = all(agg$cases >= 0))
stopifnot("No duplicate dates" = !anyDuplicated(agg$date))
stopifnot("Dates ascending"    = all(diff(as.numeric(agg$date)) == 7))
cat("  Quality checks: PASS\n")

out_agg <- agg %>% select(week_index, date, cases)
write.csv(out_agg, file.path(data_dir, "clean_epidemic_dataset_2025.csv"),
          row.names = FALSE, quote = FALSE)
cat("  Written: data/clean_epidemic_dataset_2025.csv\n\n")

# ── Temporal alignment summary ─────────────────────────────────────────────────
cat("=== Temporal Alignment Summary ===\n")
cat(sprintf("  clean_epidemic_dataset_2025.csv: week 0 = %s  (%d rows)\n\n",
            out_agg$date[1], nrow(out_agg)))

# ── Session info ───────────────────────────────────────────────────────────────
cat("=== Session Info ===\n")
print(sessionInfo())
cat("\n=== Data preparation complete ===\n")
