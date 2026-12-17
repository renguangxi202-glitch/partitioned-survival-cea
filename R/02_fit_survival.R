# ============================================================================
# 02_fit_survival.R
# Parametric survival modelling for economic evaluation:
#   - Kaplan-Meier summaries (median, 5-year survival, restricted mean
#     survival time) for overall survival (OS) and progression-free survival
#     (PFS), by treatment arm
#   - Six parametric distributions fitted to each arm x endpoint with
#     flexsurv::flexsurvreg (exponential, Weibull, Gompertz, log-logistic,
#     log-normal, generalised gamma)
#   - Model comparison by AIC / BIC; the AIC-best model per arm and endpoint
#     is carried forward to the partitioned survival model (03_*)
#
# Run from the repository root:   Rscript R/02_fit_survival.R
# ============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(flexsurv)
})

data_dir  <- "data"
table_dir <- file.path("outputs", "tables")
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

dat <- read.csv(file.path(data_dir, "colon_adjuvant_analytic.csv"),
                stringsAsFactors = FALSE)
dat$rx <- factor(dat$rx, levels = c("Obs", "Lev+5FU"))

arms      <- levels(dat$rx)
endpoints <- c("OS", "PFS")
dists     <- c("exp", "weibull", "gompertz", "llogis", "lnorm", "gengamma")

## --- Kaplan-Meier summaries --------------------------------------------------
km_summary <- list()
km_objs <- list()

for (ep in endpoints) {
  for (arm in arms) {
    dd <- dat[dat$rx == arm, ]
    tt <- if (ep == "OS") dd$os_time  else dd$pfs_time
    ee <- if (ep == "OS") dd$os_event else dd$pfs_event
    sf <- survfit(Surv(tt, ee) ~ 1)
    km_objs[[paste(arm, ep)]] <- sf

    med <- unname(summary(sf)$table["median"])
    s5  <- summary(sf, times = 5, extend = TRUE)

    # Restricted mean survival time over 5 years (trapezoid rule on KM curve)
    grid <- seq(0, 5, length.out = 2001)
    sg   <- summary(sf, times = grid, extend = TRUE)
    rmst <- sum(diff(sg$time) * (head(sg$surv, -1) + tail(sg$surv, -1)) / 2)

    km_summary[[paste(arm, ep)]] <- data.frame(
      arm = arm, endpoint = ep, n = nrow(dd), events = sum(ee),
      median_years = med,
      surv_5y = s5$surv, surv_5y_lcl = s5$lower, surv_5y_ucl = s5$upper,
      rmst_5y_years = rmst,
      stringsAsFactors = FALSE
    )
  }
}
km_tab <- do.call(rbind, km_summary)
write.csv(km_tab, file.path(table_dir, "km_summary.csv"), row.names = FALSE)

## --- Parametric models: 2 arms x 2 endpoints x 6 distributions ---------------
fits <- list()
fc_rows <- list()

for (ep in endpoints) {
  for (arm in arms) {
    dd <- dat[dat$rx == arm, ]
    dd$time  <- if (ep == "OS") dd$os_time  else dd$pfs_time
    dd$event <- if (ep == "OS") dd$os_event else dd$pfs_event

    fits[[arm]][[ep]] <- list()
    for (dist in dists) {
      fit <- tryCatch(
        flexsurvreg(Surv(time, event) ~ 1, data = dd, dist = dist),
        error = function(e) NULL
      )
      if (is.null(fit)) next
      fits[[arm]][[ep]][[dist]] <- fit

      k  <- length(coef(fit))
      ll <- fit$loglik
      fc_rows[[length(fc_rows) + 1]] <- data.frame(
        arm = arm, endpoint = ep, dist = dist,
        params = k, loglik = ll,
        AIC = -2 * ll + 2 * k,
        BIC = -2 * ll + log(nrow(dd)) * k,
        stringsAsFactors = FALSE
      )
    }
  }
}

fc <- do.call(rbind, fc_rows)
fc$delta_AIC <- ave(fc$AIC, fc$arm, fc$endpoint, FUN = function(x) x - min(x))
fc <- fc[order(fc$arm, fc$endpoint, fc$AIC), ]
write.csv(fc, file.path(table_dir, "model_fit_comparison.csv"), row.names = FALSE)

## --- Selected model per arm x endpoint (lowest AIC) --------------------------
sel <- do.call(rbind, lapply(split(fc, list(fc$arm, fc$endpoint), drop = TRUE),
                             function(x) x[which.min(x$AIC), ]))
rownames(sel) <- NULL
sel <- sel[order(sel$arm, sel$endpoint), c("arm", "endpoint", "dist", "AIC", "BIC")]
write.csv(sel, file.path(table_dir, "selected_models.csv"), row.names = FALSE)

## --- Parameter estimates of all fitted models --------------------------------
par_rows <- list()
for (arm in arms) for (ep in endpoints) for (dist in names(fits[[arm]][[ep]])) {
  fit <- fits[[arm]][[ep]][[dist]]
  rt  <- as.data.frame(fit$res.t)
  par_rows[[length(par_rows) + 1]] <- data.frame(
    arm = arm, endpoint = ep, dist = dist,
    param = rownames(rt), est = rt$est, se = rt$se,
    l95 = rt$`L95%`, u95 = rt$`U95%`,
    stringsAsFactors = FALSE, row.names = NULL
  )
}
pars <- do.call(rbind, par_rows)
write.csv(pars, file.path(table_dir, "model_parameters.csv"), row.names = FALSE)

saveRDS(list(fits = fits, km = km_objs), file.path(data_dir, "fits.rds"))

## --- Console summary ---------------------------------------------------------
cat("\n=== Kaplan-Meier summary ===\n")
print(km_tab, digits = 3, row.names = FALSE)
cat("\n=== Selected parametric models (lowest AIC) ===\n")
print(sel, row.names = FALSE)
cat("\n=== AIC by arm x endpoint ===\n")
for (arm in arms) for (ep in endpoints) {
  x <- fc[fc$arm == arm & fc$endpoint == ep, ]
  cat(sprintf("%-8s %-3s: %s\n", arm, ep,
              paste(sprintf("%s %.1f", x$dist, x$AIC), collapse = " | ")))
}