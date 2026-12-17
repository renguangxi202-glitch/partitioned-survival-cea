# ============================================================================
# 01_prepare_data.R
# Build the analytic dataset from the NCCTG adjuvant colon-cancer trial
# distributed with the survival package (survival::colon; Moertel et al. 1995).
#
# The dataset stores two rows per patient (etype = 1 recurrence, etype = 2
# death) in long format. This script reshapes it to one row per patient,
# keeps the two modern arms (Observation vs Levamisole + 5-FU) and derives
# overall survival (OS) and progression-free survival (PFS) in years.
#
# Run from the repository root:   Rscript R/01_prepare_data.R
# ============================================================================

suppressPackageStartupMessages(library(survival))

data_dir  <- "data"
table_dir <- file.path("outputs", "tables")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

## --- Load the bundled dataset (lazy-loaded by survival) --------------------
d <- colon
n_all <- length(unique(d$id))

## --- Reshape: one row per patient -------------------------------------------
os <- d[d$etype == 2, c("id", "rx", "sex", "age", "nodes", "extent", "differ",
                        "obstruct", "perfor", "adhere", "surg", "time", "status")]
names(os)[names(os) == "time"]   <- "os_time_days"
names(os)[names(os) == "status"] <- "os_event"

pfs <- d[d$etype == 1, c("id", "time", "status")]
names(pfs) <- c("id", "pfs_time_days", "pfs_status_recurrence")

dat <- merge(os, pfs, by = "id", sort = TRUE)
dat <- dat[dat$rx %in% c("Obs", "Lev+5FU"), ]
dat$rx <- factor(as.character(dat$rx), levels = c("Obs", "Lev+5FU"))

## --- Time scale: years; PFS event = recurrence or death ---------------------
dat$os_time  <- dat$os_time_days  / 365.25
dat$pfs_time <- pmin(dat$pfs_time_days, dat$os_time_days) / 365.25
dat$pfs_event <- as.integer(dat$pfs_status_recurrence == 1 | dat$os_event == 1)
dat$sex <- factor(dat$sex, levels = c(0, 1), labels = c("Female", "Male"))

dat <- dat[order(dat$id),
           c("id", "rx", "sex", "age", "nodes", "extent", "differ", "obstruct",
             "perfor", "adhere", "surg", "os_time", "os_event",
             "pfs_time", "pfs_event")]

write.csv(dat, file.path(data_dir, "colon_adjuvant_analytic.csv"), row.names = FALSE)
saveRDS(dat, file.path(data_dir, "colon_adjuvant_analytic.rds"))

## --- Sample flow -------------------------------------------------------------
flow <- data.frame(
  step = c("Patients in the NCCTG colon-cancer dataset (all three arms)",
           "Randomised to Observation or Levamisole + 5-FU (analytic cohort)",
           "  Observation arm",
           "  Levamisole + 5-FU arm"),
  n = c(n_all, nrow(dat),
        sum(dat$rx == "Obs"), sum(dat$rx == "Lev+5FU")),
  stringsAsFactors = FALSE
)
write.csv(flow, file.path(table_dir, "sample_flow.csv"), row.names = FALSE)

## --- Baseline characteristics by arm -----------------------------------------
pct <- function(x) 100 * mean(x == 1, na.rm = TRUE)
p_bin <- function(x, g) suppressWarnings(stats::chisq.test(table(x, g))$p.value)
p_num <- function(x, g) stats::t.test(x ~ g)$p.value

base <- data.frame(
  characteristic = c("Age, years - mean (SD)",
                     "Male - %",
                     "Positive lymph nodes - mean (SD)",
                     "Extent 3-4 (serosa / adjacent structures) - %",
                     "Poorly differentiated - %",
                     "Bowel obstruction - %",
                     "Perforation - %",
                     "Adherent to adjacent organs - %",
                     "Surgical resection beyond nearest margin - %"),
  Obs = c(sprintf("%.1f (%.1f)", mean(dat$age[dat$rx == "Obs"]), sd(dat$age[dat$rx == "Obs"])),
          sprintf("%.1f", pct(dat$sex[dat$rx == "Obs"] == "Male")),
          sprintf("%.1f (%.1f)", mean(dat$nodes[dat$rx == "Obs"], na.rm = TRUE), sd(dat$nodes[dat$rx == "Obs"], na.rm = TRUE)),
          sprintf("%.1f", pct(dat$extent[dat$rx == "Obs"] >= 3)),
          sprintf("%.1f", pct(dat$differ[dat$rx == "Obs"] == 3)),
          sprintf("%.1f", pct(dat$obstruct[dat$rx == "Obs"])),
          sprintf("%.1f", pct(dat$perfor[dat$rx == "Obs"])),
          sprintf("%.1f", pct(dat$adhere[dat$rx == "Obs"])),
          sprintf("%.1f", pct(dat$surg[dat$rx == "Obs"]))),
  Lev_5FU = c(sprintf("%.1f (%.1f)", mean(dat$age[dat$rx == "Lev+5FU"]), sd(dat$age[dat$rx == "Lev+5FU"])),
              sprintf("%.1f", pct(dat$sex[dat$rx == "Lev+5FU"] == "Male")),
              sprintf("%.1f (%.1f)", mean(dat$nodes[dat$rx == "Lev+5FU"], na.rm = TRUE), sd(dat$nodes[dat$rx == "Lev+5FU"], na.rm = TRUE)),
              sprintf("%.1f", pct(dat$extent[dat$rx == "Lev+5FU"] >= 3)),
              sprintf("%.1f", pct(dat$differ[dat$rx == "Lev+5FU"] == 3)),
              sprintf("%.1f", pct(dat$obstruct[dat$rx == "Lev+5FU"])),
              sprintf("%.1f", pct(dat$perfor[dat$rx == "Lev+5FU"])),
              sprintf("%.1f", pct(dat$adhere[dat$rx == "Lev+5FU"])),
              sprintf("%.1f", pct(dat$surg[dat$rx == "Lev+5FU"]))),
  p_value = sprintf("%.3f", c(
    p_num(dat$age, dat$rx),
    p_bin(dat$sex == "Male", dat$rx),
    p_num(dat$nodes, dat$rx),
    p_bin(dat$extent >= 3, dat$rx),
    p_bin(dat$differ == 3, dat$rx),
    p_bin(dat$obstruct, dat$rx),
    p_bin(dat$perfor, dat$rx),
    p_bin(dat$adhere, dat$rx),
    p_bin(dat$surg, dat$rx))),
  stringsAsFactors = FALSE
)
names(base)[names(base) == "Lev_5FU"] <- "Lev+5FU"
write.csv(base, file.path(table_dir, "baseline_by_arm.csv"), row.names = FALSE)

## --- Console summary ---------------------------------------------------------
cat("\n=== Analytic cohort ===\n")
cat(sprintf("Patients: %d  (Obs %d, Lev+5FU %d)\n", nrow(dat),
            sum(dat$rx == "Obs"), sum(dat$rx == "Lev+5FU")))
for (a in levels(dat$rx)) {
  x <- dat[dat$rx == a, ]
  cat(sprintf("%-8s OS events %3d (%.0f%%) | PFS events %3d (%.0f%%) | median follow-up %.2f y\n",
              a, sum(x$os_event), 100 * mean(x$os_event),
              sum(x$pfs_event), 100 * mean(x$pfs_event), stats::median(x$os_time)))
}
cat("Data written to ", data_dir, "\n", sep = "")