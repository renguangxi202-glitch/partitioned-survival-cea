# ============================================================================
# run_all.R
# One-command pipeline for the partitioned-survival cost-effectiveness model
# (NCCTG colon-cancer adjuvant trial, survival::colon).
# Run from the repository root:   Rscript R/run_all.R
#   01_prepare_data.R       reshape survival::colon, derive OS / PFS (years)
#   02_fit_survival.R       fit 6 parametric survival families per arm/endpoint
#   03_partitioned_survival.R  PSM (3 states), base case, scenarios, OWS
#   04_figures.R            four figures (PNG)
# Outputs: outputs/tables/*.csv and outputs/figures/*.png
# ============================================================================

if (!file.exists("R") && !file.exists("data")) {
  stop("Run this script from the repository root (the folder that contains R/).")
}

scripts <- c(
  "R/01_prepare_data.R",
  "R/02_fit_survival.R",
  "R/03_partitioned_survival.R",
  "R/04_figures.R"
)

for (s in scripts) {
  message("\n>>> Running ", s)
  t0 <- Sys.time()
  source(s, echo = FALSE)
  message(sprintf("<<< Finished %s in %.1f s", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

message("\nAll done. Tables: outputs/tables/ ; figures: outputs/figures/")