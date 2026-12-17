# ============================================================================
# 04_figures.R
# Figures for the partitioned survival model project:
#   fig1  Kaplan-Meier curves with AIC-selected parametric fits (OS and PFS)
#   fig2  State occupancy of the partitioned survival model by arm
#   fig3  Scenario analysis: ICER across survival-model / horizon / cost
#         assumptions vs willingness-to-pay thresholds
#   fig4  One-way sensitivity analysis (tornado) on incremental NMB
# Run from the repository root:   Rscript R/04_figures.R
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

data_dir  <- "data"
table_dir <- file.path("outputs", "tables")
fig_dir   <- file.path("outputs", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

pal <- c(navy = "#1b3a5c", teal = "#2a9d8f", gold = "#e9c46a",
         coral = "#e76f51", slate = "#6c7a89")

theme_portfolio <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 2),
      plot.subtitle    = element_text(colour = "grey30", lineheight = 1.15),
      plot.caption     = element_text(colour = "grey45", size = base_size - 2.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
      legend.position  = "bottom",
      strip.text       = element_text(face = "bold")
    )
}

dat  <- read.csv(file.path(data_dir, "colon_adjuvant_analytic.csv"), stringsAsFactors = FALSE)
km   <- readRDS(file.path(data_dir, "fits.rds"))$km
sel  <- read.csv(file.path(table_dir, "selected_models.csv"), stringsAsFactors = FALSE)
ext  <- read.csv(file.path(table_dir, "extrapolated_survival.csv"), stringsAsFactors = FALSE)
tr   <- read.csv(file.path(table_dir, "psm_state_occupancy.csv"), stringsAsFactors = FALSE)
sc   <- read.csv(file.path(table_dir, "scenario_analysis.csv"), stringsAsFactors = FALSE)
ow   <- read.csv(file.path(table_dir, "one_way_sensitivity.csv"), stringsAsFactors = FALSE)
inc  <- read.csv(file.path(table_dir, "psm_incremental.csv"), stringsAsFactors = FALSE)

arms       <- c("Obs", "Lev+5FU")
arm_labels <- c(Obs = "Observation", `Lev+5FU` = "Levamisole + 5-FU")
arm_cols   <- c(Obs = pal[["slate"]], `Lev+5FU` = pal[["navy"]])
endpoints  <- c("OS", "PFS")

## ---------------------------------------------------------------------------
## Figure 1: Kaplan-Meier + parametric fits
## ---------------------------------------------------------------------------
km_long <- do.call(rbind, lapply(endpoints, function(ep) {
  do.call(rbind, lapply(arms, function(a) {
    sf <- km[[paste(a, ep)]]
    data.frame(endpoint = ep, arm = a, time = c(0, sf$time), surv = c(1, sf$surv))
  }))
}))
km_long$endpoint <- factor(km_long$endpoint, levels = c("OS", "PFS"))
km_long$arm      <- factor(km_long$arm, levels = arms)

fit_long <- rbind(
  data.frame(endpoint = "OS",  arm = ext$arm, time = ext$time, surv = ext$s_os),
  data.frame(endpoint = "PFS", arm = ext$arm, time = ext$time, surv = ext$s_pfs)
)
fit_long$endpoint <- factor(fit_long$endpoint, levels = c("OS", "PFS"))
fit_long$arm      <- factor(fit_long$arm, levels = arms)

fit_note <- sprintf(
  "AIC-best fits — OS: %s (Obs), %s (Lev+5FU).\nPFS: %s (Obs), %s (Lev+5FU). Dashed lines: 10-year extrapolation.",
  sel$dist[sel$arm == "Obs" & sel$endpoint == "OS"],
  sel$dist[sel$arm == "Lev+5FU" & sel$endpoint == "OS"],
  sel$dist[sel$arm == "Obs" & sel$endpoint == "PFS"],
  sel$dist[sel$arm == "Lev+5FU" & sel$endpoint == "PFS"]
)

fig1 <- ggplot() +
  geom_step(data = km_long, aes(x = time, y = surv, colour = arm, linetype = "Kaplan–Meier"),
            linewidth = 0.7) +
  geom_line(data = fit_long, aes(x = time, y = surv, colour = arm, linetype = "Parametric fit"),
            linewidth = 0.6) +
  facet_wrap(~ endpoint, nrow = 1,
             labeller = as_labeller(c(OS = "Overall survival", PFS = "Progression-free survival"))) +
  scale_colour_manual(values = arm_cols, labels = arm_labels, name = NULL) +
  scale_linetype_manual(values = c("Kaplan–Meier" = "solid", "Parametric fit" = "dashed"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10.2), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
  labs(title = "Colon cancer after resection: observed survival and parametric extrapolation",
       subtitle = fit_note,
       x = "Years since randomisation", y = "Survival probability",
       caption = "Kaplan–Meier estimates from the NCCTG trial (survival::colon); solid steps = observed, dashed = model.") +
  theme_portfolio() +
  theme(panel.grid.major.x = element_blank())

ggsave(file.path(fig_dir, "fig1_km_parametric_fits.png"), fig1,
       width = 10, height = 5.4, dpi = 220, bg = "white")

## ---------------------------------------------------------------------------
## Figure 2: state occupancy
## ---------------------------------------------------------------------------
tr_long <- rbind(
  data.frame(arm = tr$arm, time = tr$time, state = "Progression-free", value = tr$pfs),
  data.frame(arm = tr$arm, time = tr$time, state = "Post-progression", value = tr$post),
  data.frame(arm = tr$arm, time = tr$time, state = "Dead", value = tr$dead)
)
tr_long$state <- factor(tr_long$state, levels = c("Progression-free", "Post-progression", "Dead"))
tr_long$arm   <- factor(tr_long$arm, levels = arms)

fig2 <- ggplot(tr_long, aes(x = time, y = value, fill = state)) +
  geom_area(position = "stack", colour = "white", linewidth = 0.15) +
  facet_wrap(~ arm, nrow = 1, labeller = as_labeller(arm_labels)) +
  scale_fill_manual(values = c("Progression-free" = pal[["teal"]],
                               "Post-progression" = pal[["coral"]],
                               "Dead" = "#cdd2d7"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0.01))) +
  labs(title = "Partitioned survival model: state occupancy over the 10-year horizon",
       subtitle = "State membership derived from the fitted OS and PFS curves; monthly cycles, mid-cycle evaluation.",
       x = "Years since randomisation", y = "Share of cohort") +
  theme_portfolio() +
  theme(panel.grid.major.x = element_blank())

ggsave(file.path(fig_dir, "fig2_state_occupancy.png"), fig2,
       width = 10, height = 5.0, dpi = 220, bg = "white")

## ---------------------------------------------------------------------------
## Figure 3: scenario analysis (ICER vs thresholds)
## ---------------------------------------------------------------------------
sc <- sc[order(sc$icer), ]
sc$scenario <- factor(sc$scenario, levels = sc$scenario)
sc$cost_effective <- ifelse(sc$nmb_100k > 0, "Cost-effective at $100k/QALY", "Not cost-effective at $100k/QALY")

dollar <- function(x) paste0("$", formatC(round(x), format = "d", big.mark = ","))

fig3 <- ggplot(sc, aes(x = icer, y = scenario)) +
  geom_vline(xintercept = c(50000, 100000, 150000), linetype = "dashed", colour = "grey55") +
  geom_segment(aes(x = 0, xend = icer, yend = scenario), colour = "grey70", linewidth = 0.5) +
  geom_point(aes(colour = cost_effective), size = 3.2) +
  geom_text(aes(label = dollar(icer)), hjust = -0.12, size = 3.1, colour = "grey20") +
  annotate("text", x = 50000, y = 0.6, label = "$50k", size = 3.1, colour = "grey40") +
  annotate("text", x = 100000, y = 0.6, label = "$100k", size = 3.1, colour = "grey40") +
  annotate("text", x = 150000, y = 0.6, label = "$150k", size = 3.1, colour = "grey40") +
  scale_colour_manual(values = c("Cost-effective at $100k/QALY" = pal[["teal"]],
                                 "Not cost-effective at $100k/QALY" = pal[["coral"]]), name = NULL) +
  scale_x_continuous(labels = dollar, breaks = c(0, 50000, 100000, 150000),
                     limits = c(0, 175000)) +
  labs(title = "Scenario analysis: incremental cost-effectiveness ratio",
       subtitle = sprintf("Base case ICER = %s per QALY; dashed lines = $50k, $100k and $150k thresholds.",
                          dollar(inc$icer)),
       x = "ICER (USD per QALY gained)", y = NULL) +
  theme_portfolio() +
  theme(panel.grid.major.y = element_blank())

ggsave(file.path(fig_dir, "fig3_scenario_icer.png"), fig3,
       width = 10, height = 5.6, dpi = 220, bg = "white")

## ---------------------------------------------------------------------------
## Figure 4: one-way sensitivity tornado (incremental NMB at $100k/QALY)
## ---------------------------------------------------------------------------
base_nmb <- inc$nmb_100k
ow$parameter <- factor(ow$parameter, levels = rev(ow$parameter))
ow$low  <- pmin(ow$nmb_low, ow$nmb_high)
ow$high <- pmax(ow$nmb_low, ow$nmb_high)

fig4 <- ggplot(ow, aes(y = parameter)) +
  geom_vline(xintercept = base_nmb, linetype = "dashed", colour = "grey45") +
  geom_segment(aes(x = low, xend = high, yend = parameter), colour = pal[["slate"]], linewidth = 1.6) +
  geom_point(aes(x = nmb_low, colour = "Low value"), size = 2.2) +
  geom_point(aes(x = nmb_high, colour = "High value"), size = 2.2) +
  scale_colour_manual(values = c("Low value" = pal[["coral"]], "High value" = pal[["teal"]]), name = NULL) +
  scale_x_continuous(labels = dollar) +
  labs(title = "One-way sensitivity analysis of the partitioned survival model",
       subtitle = sprintf("Incremental net monetary benefit at $100,000/QALY (base case %s); ordered by range.",
                          dollar(base_nmb)),
       x = "Incremental net monetary benefit (USD)", y = NULL) +
  theme_portfolio() +
  theme(panel.grid.major.y = element_blank())

ggsave(file.path(fig_dir, "fig4_one_way_tornado.png"), fig4,
       width = 10, height = 5.4, dpi = 220, bg = "white")

message("Figures written to ", fig_dir)