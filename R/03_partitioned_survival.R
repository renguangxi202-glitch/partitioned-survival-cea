# ============================================================================
# 03_partitioned_survival.R
# Partitioned survival model (PSM) for adjuvant Levamisole + 5-FU vs
# Observation in resected colon cancer.
#
#   - Three alive/dead states: progression-free (PFS), post-progression (PF),
#     dead. State membership comes from the parametric survival curves:
#         P(PFS)  = S_PFS(t)
#         P(PF)   = S_OS(t) - S_PFS(t)   (clamped at 0 when curves cross)
#         P(Dead) = 1 - S_OS(t)
#   - Monthly cycles, half-cycle correction (mid-cycle evaluation),
#     horizon 10 years, costs and QALYs discounted at 3% per year
#   - Base case: AIC-selected survival model per arm x endpoint (02_*)
#   - Scenarios: common parametric families (Weibull, log-logistic, log-normal,
#     exponential, Gompertz), alternative horizons and discount rates, cost
#     and utility changes
#   - One-way sensitivity analysis on incremental NMB at $100,000/QALY
#
# All cost and utility inputs are illustrative (see README).
# Run from the repository root:   Rscript R/03_partitioned_survival.R
# ============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(flexsurv)
})

data_dir  <- "data"
table_dir <- file.path("outputs", "tables")
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

dat  <- read.csv(file.path(data_dir, "colon_adjuvant_analytic.csv"), stringsAsFactors = FALSE)
sel  <- read.csv(file.path(table_dir, "selected_models.csv"), stringsAsFactors = FALSE)
fits <- readRDS(file.path(data_dir, "fits.rds"))$fits

arms <- c("Obs", "Lev+5FU")

## --- Base-case parameters (illustrative) ------------------------------------
p0 <- list(
  horizon      = 10,        # years
  cycle        = 1 / 12,    # monthly cycles
  discount     = 0.03,      # annual discount rate for costs and QALYs
  c_treat_month = 2500,     # adjuvant Lev+5FU, USD per month on treatment
  treat_months  = 12,       # duration of adjuvant therapy
  c_pfs        = 2000,      # follow-up / surveillance, USD per year (PFS)
  c_post       = 45000,     # post-progression care, USD per year
  u_pfs        = 0.80,      # utility, progression-free
  u_post       = 0.55,      # utility, post-progression
  wtp          = 100000     # willingness-to-pay, USD per QALY
)

## --- Survival prediction helper ---------------------------------------------
surv_at <- function(fit, times) {
  as.numeric(summary(fit, t = times, type = "survival")[[1]]$est)
}

## --- Distance spec: named list arm -> list(OS = , PFS = ) -------------------
dists_from_selection <- function(sel) {
  out <- list()
  for (a in arms) {
    out[[a]] <- list(
      OS  = sel$dist[sel$arm == a & sel$endpoint == "OS"],
      PFS = sel$dist[sel$arm == a & sel$endpoint == "PFS"]
    )
  }
  out
}
dists_same <- function(dist) {
  out <- list()
  for (a in arms) out[[a]] <- list(OS = dist, PFS = dist)
  out
}

## --- One arm of the partitioned survival model ------------------------------
run_arm <- function(arm, dists, p) {
  fit_os  <- fits[[arm]][["OS"]][[dists[[arm]][["OS"]]]]
  fit_pfs <- fits[[arm]][["PFS"]][[dists[[arm]][["PFS"]]]]

  n    <- as.integer(round(p$horizon / p$cycle))
  tmid <- (seq_len(n) - 0.5) * p$cycle      # half-cycle correction
  disc <- (1 + p$discount)^(-tmid)

  S_os  <- pmin(pmax(surv_at(fit_os,  tmid), 0), 1)
  S_pfs <- pmin(pmax(surv_at(fit_pfs, tmid), 0), 1)
  S_pfs <- pmin(S_pfs, S_os)                # PFS cannot exceed OS

  pfs  <- S_pfs
  post <- S_os - S_pfs
  dead <- 1 - S_os

  # Treatment cost: Lev+5FU arm only, monthly during the first treat_months
  treat <- if (arm == "Lev+5FU" & p$treat_months > 0) {
    p$c_treat_month * as.numeric(seq_len(n) <= p$treat_months)
  } else rep(0, n)

  cost_cycle <- treat + p$cycle * (p$c_pfs * pfs + p$c_post * post)
  qaly_cycle <- p$cycle * (p$u_pfs * pfs + p$u_post * post)

  trace <- data.frame(
    arm = arm, cycle = seq_len(n), time = tmid,
    pfs = pfs, post = post, dead = dead, s_os = S_os, s_pfs = S_pfs,
    cost = cost_cycle, qaly = qaly_cycle, discount_factor = disc,
    stringsAsFactors = FALSE
  )
  totals <- c(
    cost = sum(cost_cycle * disc),
    qaly = sum(qaly_cycle * disc),
    life_years = sum(S_os * p$cycle * disc),
    cost_undisc = sum(cost_cycle),
    qaly_undisc = sum(qaly_cycle)
  )
  list(trace = trace, totals = totals)
}

## --- Full model: both arms + incremental results ----------------------------
run_psm <- function(dists, p = p0) {
  res <- lapply(arms, function(a) run_arm(a, dists, p))
  names(res) <- arms
  co <- res$Obs$totals; cl <- res[["Lev+5FU"]]$totals
  inc <- c(
    dcost = unname(cl["cost"] - co["cost"]),
    dqaly = unname(cl["qaly"] - co["qaly"]),
    dlife = unname(cl["life_years"] - co["life_years"])
  )
  inc["icer"] <- unname(inc["dcost"] / inc["dqaly"])
  inc["nmb"]  <- unname(inc["dqaly"] * p$wtp - inc["dcost"])
  list(arms = res, inc = inc)
}

base_dists <- dists_from_selection(sel)
base <- run_psm(base_dists, p0)

## --- Base-case tables --------------------------------------------------------
base_tab <- do.call(rbind, lapply(arms, function(a) {
  tt <- base$arms[[a]]$totals
  data.frame(arm = a, total_cost = tt["cost"], total_qaly = tt["qaly"],
             life_years = tt["life_years"], cost_undisc = tt["cost_undisc"],
             qaly_undisc = tt["qaly_undisc"], row.names = NULL, stringsAsFactors = FALSE)
}))
write.csv(base_tab, file.path(table_dir, "psm_base_case.csv"), row.names = FALSE)

inc_tab <- data.frame(
  comparison = "Lev+5FU vs Obs", dcost = base$inc["dcost"], dqaly = base$inc["dqaly"],
  dlife = base$inc["dlife"], icer = base$inc["icer"], nmb_100k = base$inc["nmb"],
  cost_effective_100k = base$inc["nmb"] > 0, row.names = NULL
)
write.csv(inc_tab, file.path(table_dir, "psm_incremental.csv"), row.names = FALSE)

## --- Trace (state occupancy, costs, QALYs by cycle) --------------------------
trace <- rbind(base$arms$Obs$trace, base$arms[["Lev+5FU"]]$trace)
write.csv(trace, file.path(table_dir, "psm_state_occupancy.csv"), row.names = FALSE)

## --- Extrapolated survival curves (selected models) --------------------------
tgrid <- seq(0.05, max(10, p0$horizon), by = 0.05)
ext <- do.call(rbind, lapply(arms, function(a) {
  d <- base_dists[[a]]
  s_os  <- surv_at(fits[[a]][["OS"]][[d$OS]], tgrid)
  s_pfs_raw <- surv_at(fits[[a]][["PFS"]][[d$PFS]], tgrid)
  data.frame(arm = a, time = tgrid,
             s_os  = s_os,
             s_pfs = pmin(s_pfs_raw, s_os),
             s_pfs_unclipped = s_pfs_raw,
             stringsAsFactors = FALSE)
}))
write.csv(ext, file.path(table_dir, "extrapolated_survival.csv"), row.names = FALSE)

## --- Scenario analysis -------------------------------------------------------
mk_row <- function(label, r, p) {
  data.frame(
    scenario = label,
    cost_obs = r$arms$Obs$totals["cost"], qaly_obs = r$arms$Obs$totals["qaly"],
    cost_lev = r$arms[["Lev+5FU"]]$totals["cost"], qaly_lev = r$arms[["Lev+5FU"]]$totals["qaly"],
    dcost = r$inc["dcost"], dqaly = r$inc["dqaly"], icer = r$inc["icer"],
    nmb_100k = r$inc["nmb"],
    stringsAsFactors = FALSE, row.names = NULL
  )
}

scen <- list()
scen[["Base case (AIC-selected models, 10 y, 3% discount)"]] <- mk_row("Base case (AIC-selected models, 10 y, 3% discount)", base, p0)
scen[["Weibull for all survival curves"]] <- mk_row("Weibull for all survival curves", run_psm(dists_same("weibull"), p0), p0)
scen[["Log-logistic for all survival curves"]] <- mk_row("Log-logistic for all survival curves", run_psm(dists_same("llogis"), p0), p0)
scen[["Log-normal for all survival curves"]] <- mk_row("Log-normal for all survival curves", run_psm(dists_same("lnorm"), p0), p0)
scen[["Exponential for all survival curves"]] <- mk_row("Exponential for all survival curves", run_psm(dists_same("exp"), p0), p0)
scen[["Gompertz for all survival curves"]] <- mk_row("Gompertz for all survival curves", run_psm(dists_same("gompertz"), p0), p0)

p5  <- p0; p5$horizon <- 5
p15 <- p0; p15$horizon <- 15
p0d <- p0; p0d$discount <- 0
p5d <- p0; p5d$discount <- 0.05
pct2 <- p0; pct2$c_treat_month <- 2 * p0$c_treat_month
plow <- p0; plow$u_pfs <- 0.70; plow$u_post <- 0.45

scen[["5-year horizon"]] <- mk_row("5-year horizon", run_psm(base_dists, p5), p5)
scen[["15-year horizon"]] <- mk_row("15-year horizon", run_psm(base_dists, p15), p15)
scen[["No discounting (0%)"]] <- mk_row("No discounting (0%)", run_psm(base_dists, p0d), p0d)
scen[["5% discount rate"]] <- mk_row("5% discount rate", run_psm(base_dists, p5d), p5d)
scen[["Treatment cost doubled (USD 5,000/month)"]] <- mk_row("Treatment cost doubled (USD 5,000/month)", run_psm(base_dists, pct2), pct2)
scen[["Lower utilities (PFS 0.70, post-progression 0.45)"]] <- mk_row("Lower utilities (PFS 0.70, post-progression 0.45)", run_psm(base_dists, plow), plow)

scen_tab <- do.call(rbind, scen)
rownames(scen_tab) <- NULL
write.csv(scen_tab, file.path(table_dir, "scenario_analysis.csv"), row.names = FALSE)

## --- One-way sensitivity analysis on incremental NMB -------------------------
ows_spec <- list(
  list(name = "Treatment cost per month (USD)",        low = 1250,  high = 3750,  set = function(p, v) { p$c_treat_month <- v; p }),
  list(name = "Post-progression cost per year (USD)",  low = 22500, high = 67500, set = function(p, v) { p$c_post <- v; p }),
  list(name = "Utility: progression-free",             low = 0.70,  high = 0.90,  set = function(p, v) { p$u_pfs <- v; p }),
  list(name = "Utility: post-progression",             low = 0.45,  high = 0.65,  set = function(p, v) { p$u_post <- v; p }),
  list(name = "Horizon (years)",                        low = 5,     high = 15,    set = function(p, v) { p$horizon <- v; p }),
  list(name = "Discount rate",                          low = 0,     high = 0.05,  set = function(p, v) { p$discount <- v; p }),
  list(name = "Follow-up cost per year (USD)",          low = 1000,  high = 4000,  set = function(p, v) { p$c_pfs <- v; p }),
  list(name = "Treatment duration (months)",            low = 6,     high = 12,    set = function(p, v) { p$treat_months <- v; p })
)
ows <- do.call(rbind, lapply(ows_spec, function(s) {
  rl <- run_psm(base_dists, s$set(p0, s$low))
  rh <- run_psm(base_dists, s$set(p0, s$high))
  data.frame(
    parameter = s$name, low_value = s$low, high_value = s$high,
    icer_low = rl$inc["icer"], icer_high = rh$inc["icer"],
    nmb_low = rl$inc["nmb"], nmb_high = rh$inc["nmb"],
    nmb_range = abs(rh$inc["nmb"] - rl$inc["nmb"]),
    stringsAsFactors = FALSE, row.names = NULL
  )
}))
ows <- ows[order(-ows$nmb_range), ]
write.csv(ows, file.path(table_dir, "one_way_sensitivity.csv"), row.names = FALSE)

## --- Console summary ---------------------------------------------------------
cat("\n=== Base-case partitioned survival model ===\n")
print(base_tab, digits = 4, row.names = FALSE)
cat("\nIncremental (Lev+5FU - Obs):\n")
print(round(inc_tab[, c("dcost", "dqaly", "dlife", "icer", "nmb_100k")], 2))
cat("\n=== Scenario analysis ===\n")
print(data.frame(scenario = scen_tab$scenario,
                 dcost = round(scen_tab$dcost), dqaly = round(scen_tab$dqaly, 2),
                 icer = round(scen_tab$icer), nmb = round(scen_tab$nmb_100k)),
      row.names = FALSE)
cat("\n=== One-way sensitivity (top 4 by NMB range) ===\n")
print(head(ows, 4), digits = 3, row.names = FALSE)
cat("\nTables written to ", table_dir, "\n", sep = "")