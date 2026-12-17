# ============================================================================
# tests/check_outputs.R
# Lightweight sanity checks for the generated outputs of the PSM project.
# Run from the repository root:   Rscript tests/check_outputs.R
# ============================================================================

ok <- TRUE
check <- function(desc, cond) {
  passed <- isTRUE(cond)
  cat(sprintf("[%s] %s\n", if (passed) "PASS" else "FAIL", desc))
  if (!passed) ok <<- FALSE
}

## --- Analytic dataset -------------------------------------------------------
dat <- read.csv(file.path("data", "colon_adjuvant_analytic.csv"), stringsAsFactors = FALSE)
check("Analytic cohort has 619 patients (Obs + Lev+5FU)", nrow(dat) == 619)
check("Two arms: Obs 315, Lev+5FU 304",
      sum(dat$rx == "Obs") == 315 && sum(dat$rx == "Lev+5FU") == 304)
check("Survival times are positive and PFS <= OS in every patient",
      all(dat$os_time > 0) && all(dat$pfs_time > 0) && all(dat$pfs_time <= dat$os_time + 1e-9))
check("Events are coded 0/1", all(dat$os_event %in% 0:1) && all(dat$pfs_event %in% 0:1))
check("PFS event count >= OS event count in each arm",
      all(tapply(dat$pfs_event, dat$rx, sum) >= tapply(dat$os_event, dat$rx, sum)))

## --- Sample flow ------------------------------------------------------------
flow <- read.csv(file.path("outputs", "tables", "sample_flow.csv"))
check("Sample flow starts from 929 and ends at 619",
      flow$n[1] == 929 && flow$n[2] == 619)

## --- Kaplan-Meier summary ---------------------------------------------------
km <- read.csv(file.path("outputs", "tables", "km_summary.csv"))
check("KM summary has 4 rows (2 arms x 2 endpoints)", nrow(km) == 4)
check("5-year survival point estimates lie inside their 95% CIs",
      all(km$surv_5y_lcl < km$surv_5y & km$surv_5y < km$surv_5y_ucl))
check("Lev+5FU improves 5-year survival vs Obs for both endpoints",
      all(km$surv_5y[km$arm == "Lev+5FU"] > km$surv_5y[km$arm == "Obs"]))
check("RMST is positive and below the 5-year horizon", all(km$rmst_5y_years > 0 & km$rmst_5y_years < 5))

## --- Parametric fits --------------------------------------------------------
fit <- read.csv(file.path("outputs", "tables", "model_fit_comparison.csv"))
sel <- read.csv(file.path("outputs", "tables", "selected_models.csv"))
check("Model comparison covers 2 arms x 2 endpoints x 6 families = 24 rows", nrow(fit) == 24)
check("AIC is smaller for the selected model in every stratum",
      all(fit$delta_AIC >= 0) && nrow(sel) == 4)

## --- Partitioned survival model --------------------------------------------
base <- read.csv(file.path("outputs", "tables", "psm_base_case.csv"))
inc  <- read.csv(file.path("outputs", "tables", "psm_incremental.csv"))
check("Base-case table has 2 arms", nrow(base) == 2)
check("Total QALYs are between 0 and the 10-year horizon", all(base$total_qaly > 0 & base$total_qaly < 10))
check("Total QALYs do not exceed undiscounted QALYs", all(base$total_qaly <= base$qaly_undisc + 1e-6))
check("Discounted costs do not exceed undiscounted costs", all(base$total_cost <= base$cost_undisc + 1e-6))
check("Lev+5FU yields more QALYs than Obs", base$total_qaly[base$arm == "Lev+5FU"] > base$total_qaly[base$arm == "Obs"])
check("Incremental cost and QALYs are positive in the base case", inc$dcost > 0 && inc$dqaly > 0)
check("Base-case ICER equals dcost / dqaly (to 1e-6)",
      abs(inc$icer - inc$dcost / inc$dqaly) < 1e-6)
check("NMB at $100,000/QALY equals dqaly * 100000 - dcost (to 1e-4)",
      abs(inc$nmb_100k - (inc$dqaly * 100000 - inc$dcost)) < 1e-4)
check("ICER is positive and cost-effective at the $100,000 threshold",
      inc$icer > 0 && inc$icer < 100000 && isTRUE(inc$cost_effective_100k))

## --- Scenario and one-way sensitivity --------------------------------------
sc <- read.csv(file.path("outputs", "tables", "scenario_analysis.csv"))
ows <- read.csv(file.path("outputs", "tables", "one_way_sensitivity.csv"))
check("Scenario table has at least 10 scenarios", nrow(sc) >= 10)
check("All scenario ICERs are finite and positive",
      all(is.finite(sc$icer) & sc$icer > 0))
check("One-way table has 8 parameters", nrow(ows) == 8)
check("Every one-way range is non-negative and equals |nmb_high - nmb_low|",
      all(ows$nmb_range >= 0) &&
        max(abs(ows$nmb_range - abs(ows$nmb_high - ows$nmb_low))) < 1e-3)
check("Base-case ICER falls between the low and high ICER of every OWS parameter",
      all(inc$icer >= pmin(ows$icer_low, ows$icer_high) - 1e-3) &&
        all(inc$icer <= pmax(ows$icer_low, ows$icer_high) + 1e-3))

## --- Extrapolated survival curves ------------------------------------------
ext <- read.csv(file.path("outputs", "tables", "extrapolated_survival.csv"))
check("Extrapolated survival curves stay in [0, 1]", all(ext$s_os >= 0 & ext$s_os <= 1) && all(ext$s_pfs >= 0 & ext$s_pfs <= 1))
check("PFS never exceeds OS in the extrapolation (monotonicity constraint)",
      all(ext$s_pfs <= ext$s_os + 1e-6))

## --- Figures ----------------------------------------------------------------
figs <- c("fig1_km_parametric_fits.png", "fig2_state_occupancy.png",
          "fig3_scenario_icer.png", "fig4_one_way_tornado.png")
for (f in figs) {
  p <- file.path("outputs", "figures", f)
  check(paste("Figure exists and is non-trivial:", f), file.exists(p) && file.info(p)$size > 20000)
}

cat(if (ok) "\nAll checks passed.\n" else "\nSome checks FAILED.\n")
if (!ok) quit(status = 1)