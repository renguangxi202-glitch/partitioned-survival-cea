# Partitioned Survival Cost-Effectiveness Model: Adjuvant Therapy for Colon Cancer

**A three-state partitioned survival model (PSM) built on patient-level data from the NCCTG colon-cancer adjuvant trial — six parametric survival families, AIC-based model selection, survival extrapolation, and deterministic scenario and one-way sensitivity analysis.**

[English](#english) | [中文](#中文)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
![Design](https://img.shields.io/badge/design-partitioned%20survival-1b3a5c)
![Fits](https://img.shields.io/badge/parametric%20families-6-2a9d8f)
![Horizon](https://img.shields.io/badge/horizon-10%20years-e9c46a)
![Scenarios](https://img.shields.io/badge/scenarios-12-e76f51)
[![Reproduce analysis](https://github.com/renguangxi202-glitch/partitioned-survival-cea/actions/workflows/reproduce.yml/badge.svg)](https://github.com/renguangxi202-glitch/partitioned-survival-cea/actions/workflows/reproduce.yml)

---

## English

### Overview

> **For patients with resected stage III colon cancer, is adjuvant Levamisole + 5-FU worth its cost compared with Observation alone?**

This project implements the classic **partitioned survival model (PSM)** used in health-technology assessment when oncology trials report overall survival (OS) and progression-free survival (PFS) separately. Rather than building a transition model, the PSM partitions a single survival curve into three mutually exclusive health states at each time point:

\[
P(\text{PFS}) = S_{\text{PFS}}(t), \qquad P(\text{Post}) = S_{\text{OS}}(t) - S_{\text{PFS}}(t), \qquad P(\text{Dead}) = 1 - S_{\text{OS}}(t)
\]

Survival beyond the trial follow-up is extrapolated with **parametric survival models** fitted to the reconstructed individual patient data (IPD), with the best-fitting family chosen by AIC.

1. **Real IPD** — 619 patients randomised to Observation (n = 315) or Levamisole + 5-FU (n = 304) in the NCCTG trial distributed with `survival::colon` (Moertel et al. 1995); the third, Levamisole-only arm (n = 310) is excluded.
2. **Two endpoints** — OS and PFS (recurrence or death, whichever first), derived from the long-format dataset in years.
3. **Six parametric families per arm and endpoint** — exponential, Weibull, Gompertz, log-logistic, log-normal, generalised gamma — fitted by maximum likelihood with `flexsurv::flexsurvreg`.
4. **AIC-based model selection** — the lowest-AIC family for each of the four arm × endpoint strata is carried into the base case.
5. **Three-state PSM** — monthly cycles, half-cycle correction, 10-year horizon, 3% annual discounting; PFS is constrained never to exceed OS (\(S_{\text{PFS}} = \min(S_{\text{PFS}}, S_{\text{OS}})\)).
6. **Deterministic sensitivity analyses** — 12 scenarios (alternative survival families, 5/15-year horizon, 0%/5% discounting, doubled treatment cost, lower utilities) and one-way sensitivity analysis (OWS) over 8 parameters.
7. **Fully reproducible** — `Rscript R/run_all.R` regenerates every table and figure; 32 automated integrity checks and a GitHub Actions workflow verify the pipeline.

### Analytic cohort

| Step | n |
|---|---:|
| Patients in the NCCTG colon-cancer dataset (all three arms) | 929 |
| Randomised to Observation or Levamisole + 5-FU (analytic cohort) | 619 |
| — Observation arm | 315 |
| — Levamisole + 5-FU arm | 304 |

Baseline characteristics are balanced between the two arms (all p > 0.05; see `outputs/tables/baseline_by_arm.csv`). Median OS follow-up was 5.1 years in the Observation arm and 5.8 years in the Lev+5FU arm.

### Kaplan–Meier summary (`km_summary.csv`)

| Arm | Endpoint | n | Events | Median (years) | 5-year survival (95% CI) | RMST at 5 years (years) |
|---|---|---:|---:|---:|---|---:|
| Observation | OS | 315 | 168 | 5.70 | 52.6% (47.3–58.4) | 3.67 |
| Lev+5FU | OS | 304 | 123 | not reached | 63.4% (58.2–69.1) | 3.97 |
| Observation | PFS | 315 | 190 | 2.96 | 42.4% (37.3–48.3) | 2.94 |
| Lev+5FU | PFS | 304 | 134 | not reached | 59.2% (53.9–65.0) | 3.56 |

### Parametric survival fits

For each arm and endpoint, six families were fitted to the full follow-up (not truncated at 5 years):

| Arm | Endpoint | AIC-best family | AIC | ΔAIC to next-best | 2nd best |
|---|---|---|---:|---:|---|
| Observation | OS | generalised gamma | 1013.2 | 9.1 | log-normal |
| Observation | PFS | generalised gamma | 964.6 | 18.3 | Gompertz |
| Lev+5FU | OS | log-normal | 854.9 | 1.7 | generalised gamma |
| Lev+5FU | PFS | Gompertz | 836.3 | 7.5 | generalised gamma |

All 24 fits are reported in `outputs/tables/model_fit_comparison.csv`; parameters are in `model_parameters.csv`.

![Kaplan–Meier estimates with AIC-selected parametric extrapolation to 10 years](outputs/figures/fig1_km_parametric_fits.png)

### Model structure and illustrative parameters

| Component | Specification |
|---|---|
| Health states | Progression-free (PFS) → Post-progression → Dead |
| Cycle length | 1 month (half-cycle correction, midpoint discounting) |
| Time horizon | 10 years (base case) |
| Discount rate | 3% per year for costs and QALYs |
| Perspective | Payer; costs in 2025 US dollars (illustrative) |
| Treatment cost | **$2,500/month for 12 months, Lev+5FU arm only** |
| Progression-free cost | $2,000/month |
| Post-progression cost | $45,000/year |
| Utility: PFS | 0.80 |
| Utility: post-progression | 0.55 |
| Willingness-to-pay | $100,000 per QALY gained |

> **Disclaimer:** the trial provides no costs or utilities. All cost and utility inputs are **illustrative** values chosen to demonstrate the method; the headline ICER is therefore a methodological exercise, not a policy or clinical recommendation.

### Base-case results (`psm_base_case.csv`, `psm_incremental.csv`)

| Arm | Total cost | Total QALYs | Life-years | Undiscounted cost | Undiscounted QALYs |
|---|---:|---:|---:|---:|---:|
| Observation | $49,452 | 3.935 | 5.20 | $55,468 | 4.430 |
| Lev+5FU | $62,707 | 4.687 | 6.01 | $66,850 | 5.324 |
| **Incremental (Lev+5FU − Obs)** | **+$13,255** | **+0.752** | **+0.81** | — | — |

- **ICER: $17,624 per QALY gained**; incremental NMB at $100,000/QALY: **+$61,953** → cost-effective at the $100,000 threshold.
- Life-years and QALYs are discounted at 3% per year.

![State occupancy over 10 years](outputs/figures/fig2_state_occupancy.png)

### Scenario analysis (`scenario_analysis.csv`)

| Scenario | ΔCost | ΔQALY | ICER ($/QALY) |
|---|---:|---:|---:|
| Base case (AIC-selected, 10 y, 3%) | 13,255 | 0.752 | **17,624** |
| Exponential for all curves | 11,709 | 0.809 | 14,472 |
| Weibull for all curves | 12,766 | 0.787 | 16,203 |
| Log-logistic for all curves | 11,032 | 0.817 | 13,502 |
| Log-normal for all curves | 11,709 | 0.794 | 14,734 |
| Gompertz for all curves | 14,562 | 0.776 | 18,762 |
| 5-year horizon | 20,019 | 0.299 | 66,910 |
| 15-year horizon | 9,868 | 1.079 | 9,140 |
| No discounting (0%) | 11,382 | 0.894 | 12,726 |
| 5% discount rate | 14,256 | 0.673 | 21,161 |
| Treatment cost doubled ($5,000/month) | 42,816 | 0.752 | 56,930 |
| Lower utilities (PFS 0.70, post 0.45) | 13,255 | 0.671 | 19,751 |

Every scenario stays below $100,000/QALY; the choice of survival family moves the ICER between **$13,502 and $18,762**, i.e. the conclusion is robust to the extrapolation choice in this range.

![Scenario analysis ICERs against the $50k, $100k and $150k thresholds](outputs/figures/fig3_scenario_icer.png)

### One-way sensitivity analysis (`one_way_sensitivity.csv`)

Incremental NMB at $100,000/QALY (base case $61,953), parameters ordered by range:

| Parameter | Low → High | NMB low | NMB high | Range |
|---|---|---:|---:|---:|
| Horizon (years) | 5 → 15 | 9,900 | 98,097 | 88,197 |
| Treatment cost per month | 1,250 → 3,750 | 76,733 | 47,172 | 29,561 |
| Discount rate | 0 → 0.05 | 78,061 | 53,113 | 24,948 |
| Utility: progression-free | 0.70 → 0.90 | 49,686 | 74,219 | 24,534 |
| Post-progression cost per year | 22,500 → 67,500 | 52,573 | 71,332 | 18,759 |
| Treatment duration (months) | 6 → 12 | 76,624 | 61,953 | 14,671 |
| Utility: post-progression | 0.45 → 0.65 | 66,121 | 57,784 | 8,338 |
| Follow-up cost per year | 1,000 → 4,000 | 63,179 | 59,499 | 3,680 |

The decision is most sensitive to the time horizon (which scales the extra QALYs gained from preventing progression) and to the assumed monthly treatment cost; only at the very worst corner (5-year horizon) does the ICER approach $67,000/QALY, and it never crosses $100,000/QALY in this deterministic grid.

![Tornado diagram of incremental NMB](outputs/figures/fig4_one_way_tornado.png)

### Repository layout

```
partitioned-survival-cea/
├── R/
│   ├── 01_prepare_data.R        # reshape survival::colon → one row/patient, OS & PFS in years
│   ├── 02_fit_survival.R        # 6 families × 2 arms × 2 endpoints; AIC selection
│   ├── 03_partitioned_survival.R# PSM, base case, 12 scenarios, one-way sensitivity
│   ├── 04_figures.R             # 4 publication-style figures
│   └── run_all.R                # one-command pipeline
├── data/                        # analytic CSV/RDS + fits.rds (fitted models)
├── outputs/tables/              # 12 CSV tables
├── outputs/figures/             # 4 PNG figures
├── tests/check_outputs.R        # 32 automated integrity checks
└── .github/workflows/reproduce.yml
```

### Reproduce

```bash
# install dependencies (once)
install.packages(c("survival", "flexsurv", "ggplot2", "patchwork"))

Rscript R/run_all.R          # ~12 s; writes outputs/tables and outputs/figures
Rscript tests/check_outputs.R
```

Requires R ≥ 4.1. The only data source is the `survival` package that ships with R — no downloads.

### Limitations

- **Illustrative economics.** Costs and utilities are not from the trial; the ICER is a methods demonstration. Applied work should source country-specific unit costs and EQ-5D / mapped utilities.
- **Historical regimen.** Levamisole + 5-FU is no longer standard adjuvant therapy for colon cancer (modern regimens include FOLFOX / CAPOX), so the comparison is a textbook case rather than current practice.
- **No covariates / subgroups.** Fits use intercept-only parametric models; age, stage, nodes and sex are not modelled as effect modifiers.
- **Extrapolation uncertainty.** Median follow-up is ~5–9 years while the horizon is 10 years; in the Lev+5FU arm the independent PFS extrapolation nearly meets and then exceeds the OS curve around year 10, so \(S_{\text{PFS}}\) is set to \(\min(S_{\text{PFS}}, S_{\text{OS}})\) (the raw unclipped values are kept in `extrapolated_survival.csv` as `s_pfs_unclipped`).
- **Deterministic only.** No probabilistic sensitivity analysis (PSA) or value-of-information analysis is included in this repository.
- **Half-cycle correction and discounting** use cycle midpoints; results may differ by <1% from end-of-cycle conventions.

### References

1. Moertel CG, Fleming TR, Macdonald JS, et al. Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma. *N Engl J Med*. 1990;322(6):352–358.
2. Moertel CG, Fleming TR, Macdonald JS, et al. Fluorouracil plus levamisole as effective adjuvant therapy after resection of stage III colon carcinoma: a final report. *Ann Intern Med*. 1995;122(5):321–326.
3. Jackson CH. flexsurv: a platform for parametric survival modeling in R. *J Stat Softw*. 2016;70(8):1–33.
4. Woods BS, Sideris E, Palmer S, Latimer N, Soares M. Partitioned survival and state transition models for healthcare decision making in oncology: where are we now? *Value Health*. 2017;20(10):1358–1364.

---

## 中文

### 项目简介

> **对于已切除的 III 期结肠癌患者，与单纯观察相比，左旋咪唑 + 5-FU 辅助治疗是否「物有所值」？**

本项目在真实个体数据上实现肿瘤卫生技术评估中最常用的**分区生存模型（Partitioned Survival Model, PSM）**。PSM 不建立状态间转移概率，而是在每个时点把一条生存曲线切分为三个互斥健康状态：

\[
P(\text{无进展}) = S_{\text{PFS}}(t), \qquad P(\text{进展后}) = S_{\text{OS}}(t) - S_{\text{PFS}}(t), \qquad P(\text{死亡}) = 1 - S_{\text{OS}}(t)
\]

试验随访期之外的生存用**参数生存模型**外推，每个「治疗臂 × 终点」组合按 AIC 选择最优分布族。

1. **真实 IPD** —— 使用 `survival::colon` 附带的 NCCTG 结肠癌辅助治疗试验（Moertel 等，1995）：仅保留观察组（n = 315）与左旋咪唑 + 5-FU 组（n = 304），共 619 人；剔除单用左旋咪唑臂（n = 310）。
2. **两个终点** —— 总生存（OS）与无进展生存（PFS，复发或死亡先发生者），由长表数据重排为一人一行、时间单位年。
3. **每个「臂 × 终点」拟合 6 个参数分布** —— 指数、Weibull、Gompertz、log-logistic、log-normal、广义 gamma，极大似然估计（`flexsurv::flexsurvreg`）。
4. **AIC 选模** —— 四个分层各自取 AIC 最低的分布进入基础分析。
5. **三状态 PSM** —— 月度周期、半周期校正、10 年时限、年贴现率 3%；约束无进展生存不超过总生存（\(S_{\text{PFS}} = \min(S_{\text{PFS}}, S_{\text{OS}})\)）。
6. **确定性敏感性分析** —— 12 个情景（替换生存分布、5/15 年时限、0%/5% 贴现、治疗费用翻倍、效用降低）＋ 8 个参数的单因素敏感性分析（OWS）。
7. **一键复现** —— `Rscript R/run_all.R` 重新生成全部表格与图；32 项自动完整性检查 + GitHub Actions 持续验证。

### 纳入人群（`sample_flow.csv`）

| 步骤 | 人数 |
|---|---:|
| NCCTG 结肠癌数据集全部三臂患者 | 929 |
| 随机至观察组或左旋咪唑 + 5-FU 组（分析队列） | 619 |
| —— 观察组 | 315 |
| —— 左旋咪唑 + 5-FU 组 | 304 |

两组基线特征均衡（全部 p > 0.05，见 `baseline_by_arm.csv`）。观察组中位 OS 随访 5.1 年，Lev+5FU 组 5.8 年。

### Kaplan–Meier 汇总（`km_summary.csv`）

| 臂 | 终点 | n | 事件数 | 中位生存（年） | 5 年生存率（95% CI） | 5 年 RMST（年） |
|---|---|---:|---:|---:|---|---:|
| 观察组 | OS | 315 | 168 | 5.70 | 52.6%（47.3–58.4） | 3.67 |
| Lev+5FU | OS | 304 | 123 | 未达到 | 63.4%（58.2–69.1） | 3.97 |
| 观察组 | PFS | 315 | 190 | 2.96 | 42.4%（37.3–48.3） | 2.94 |
| Lev+5FU | PFS | 304 | 134 | 未达到 | 59.2%（53.9–65.0） | 3.56 |

### 参数生存拟合

对每个「臂 × 终点」用完整随访时间（未在 5 年处截断）拟合 6 个分布：

| 臂 | 终点 | AIC 最优分布 | AIC | 与次优的 ΔAIC | 次优 |
|---|---|---|---:|---:|---|
| 观察组 | OS | 广义 gamma | 1013.2 | 9.1 | log-normal |
| 观察组 | PFS | 广义 gamma | 964.6 | 18.3 | Gompertz |
| Lev+5FU | OS | log-normal | 854.9 | 1.7 | 广义 gamma |
| Lev+5FU | PFS | Gompertz | 836.3 | 7.5 | 广义 gamma |

24 个拟合全部见 `model_fit_comparison.csv`，参数见 `model_parameters.csv`。

![Kaplan–Meier 曲线与 AIC 最优参数模型 10 年外推](outputs/figures/fig1_km_parametric_fits.png)

### 模型结构与示意性参数

| 组成 | 设定 |
|---|---|
| 健康状态 | 无进展（PFS）→ 进展后 → 死亡 |
| 周期长度 | 1 个月（半周期校正，中点贴现） |
| 时限 | 10 年（基础分析） |
| 贴现率 | 成本与 QALY 均 3%/年 |
| 研究视角 | 支付方；成本为 2025 年美元（示意值） |
| 治疗费用 | **2,500 美元/月 × 12 个月，仅 Lev+5FU 组** |
| 无进展期费用 | 2,000 美元/月 |
| 进展后费用 | 45,000 美元/年 |
| 效用：无进展 | 0.80 |
| 效用：进展后 | 0.55 |
| 支付意愿阈值 | 100,000 美元/QALY |

> **声明：** 试验本身不含成本与效用数据。所有成本、效用均为**示意值**，仅用于演示方法；所得 ICER 属于方法学练习，不构成政策或临床建议。

### 基础分析结果（`psm_base_case.csv`、`psm_incremental.csv`）

| 臂 | 总成本 | 总 QALY | 生命年 | 未贴现成本 | 未贴现 QALY |
|---|---:|---:|---:|---:|---:|
| 观察组 | $49,452 | 3.935 | 5.20 | $55,468 | 4.430 |
| Lev+5FU 组 | $62,707 | 4.687 | 6.01 | $66,850 | 5.324 |
| **增量（Lev+5FU − 观察组）** | **+$13,255** | **+0.752** | **+0.81** | — | — |

- **ICER：17,624 美元/QALY**；100,000 美元/QALY 阈值下的增量净货币收益（NMB）：**+$61,953** → 在该阈值下具成本效果。

![10 年状态占比](outputs/figures/fig2_state_occupancy.png)

### 情景分析（`scenario_analysis.csv`）

| 情景 | Δ成本 | ΔQALY | ICER（$/QALY） |
|---|---:|---:|---:|
| 基础分析（AIC 选模，10 年，3%） | 13,255 | 0.752 | **17,624** |
| 全部改为指数分布 | 11,709 | 0.809 | 14,472 |
| 全部改为 Weibull 分布 | 12,766 | 0.787 | 16,203 |
| 全部改为 log-logistic 分布 | 11,032 | 0.817 | 13,502 |
| 全部改为 log-normal 分布 | 11,709 | 0.794 | 14,734 |
| 全部改为 Gompertz 分布 | 14,562 | 0.776 | 18,762 |
| 5 年时限 | 20,019 | 0.299 | 66,910 |
| 15 年时限 | 9,868 | 1.079 | 9,140 |
| 不贴现（0%） | 11,382 | 0.894 | 12,726 |
| 5% 贴现率 | 14,256 | 0.673 | 21,161 |
| 治疗费用翻倍（$5,000/月） | 42,816 | 0.752 | 56,930 |
| 低效用（PFS 0.70，进展后 0.45） | 13,255 | 0.671 | 19,751 |

所有情景 ICER 均低于 100,000 美元/QALY；生存分布族的选择使 ICER 在 **13,502～18,762 美元**之间变动，说明在该区间内结论对分布选择稳健。

![情景分析 ICER 与 5 万 / 10 万 / 15 万美元阈值](outputs/figures/fig3_scenario_icer.png)

### 单因素敏感性分析（`one_way_sensitivity.csv`）

100,000 美元/QALY 阈值下的增量 NMB（基础值 $61,953），按变化幅度排序：

| 参数 | 低值 → 高值 | 低值 NMB | 高值 NMB | 极差 |
|---|---|---:|---:|---:|
| 时限（年） | 5 → 15 | 9,900 | 98,097 | 88,197 |
| 治疗费用（美元/月） | 1,250 → 3,750 | 76,733 | 47,172 | 29,561 |
| 贴现率 | 0 → 0.05 | 78,061 | 53,113 | 24,948 |
| 效用：无进展 | 0.70 → 0.90 | 49,686 | 74,219 | 24,534 |
| 进展后费用（美元/年） | 22,500 → 67,500 | 52,573 | 71,332 | 18,759 |
| 治疗时长（月） | 6 → 12 | 76,624 | 61,953 | 14,671 |
| 效用：进展后 | 0.45 → 0.65 | 66,121 | 57,784 | 8,338 |
| 随访费用（美元/年） | 1,000 → 4,000 | 63,179 | 59,499 | 3,680 |

决策对时限（决定通过延缓进展多获得多少 QALY）与月治疗费用最敏感；在本确定性网格中最不利组合（5 年时限）下 ICER 约 67,000 美元/QALY，仍未越过 100,000 美元/QALY。

![增量 NMB 龙卷风图](outputs/figures/fig4_one_way_tornado.png)

### 目录结构

```
partitioned-survival-cea/
├── R/
│   ├── 01_prepare_data.R        # survival::colon 重排 → 一人一行，OS/PFS（年）
│   ├── 02_fit_survival.R        # 6 分布 × 2 臂 × 2 终点；AIC 选模
│   ├── 03_partitioned_survival.R# PSM、基础分析、12 个情景、单因素敏感性
│   ├── 04_figures.R             # 4 张图
│   └── run_all.R                # 一键运行
├── data/                        # 分析数据集 CSV/RDS + fits.rds（拟合对象）
├── outputs/tables/              # 12 张 CSV 表
├── outputs/figures/             # 4 张 PNG 图
├── tests/check_outputs.R        # 32 项自动完整性检查
└── .github/workflows/reproduce.yml
```

### 复现

```bash
# 一次性安装依赖
install.packages(c("survival", "flexsurv", "ggplot2", "patchwork"))

Rscript R/run_all.R          # 约 12 秒；写入 outputs/tables 与 outputs/figures
Rscript tests/check_outputs.R
```

需要 R ≥ 4.1；数据唯一来源为随 R 分发的 `survival` 包，无需任何下载。

### 局限性

- **经济学参数为示意值。** 成本与效用并非来自试验本身，ICER 仅作方法演示；实际应用需替换为目标国家的费用与 EQ-5D（或映射）效用。
- **历史方案。** 左旋咪唑 + 5-FU 已非结肠癌辅助治疗的标准方案（现代方案为 FOLFOX / CAPOX），故本比较属教科书式案例。
- **未纳入协变量/亚组。** 参数模型仅含截距，年龄、分期、淋巴结数、性别未作为效应修饰因子。
- **外推不确定性。** 中位随访约 5–9 年而时限为 10 年；Lev+5FU 组的 PFS 独立外推在约第 10 年逼近并超过 OS 曲线，因此取 \(S_{\text{PFS}} = \min(S_{\text{PFS}}, S_{\text{OS}})\)（未截断原值保留在 `extrapolated_survival.csv` 的 `s_pfs_unclipped` 列）。
- **仅确定性分析。** 本仓库未包含概率敏感性分析（PSA）与价值信息分析。
- **半周期校正与贴现** 采用周期中点；与期末约定相比差异一般 <1%。

### 参考文献

1. Moertel CG, Fleming TR, Macdonald JS, et al. Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma. *N Engl J Med*. 1990;322(6):352–358.
2. Moertel CG, Fleming TR, Macdonald JS, et al. Fluorouracil plus levamisole as effective adjuvant therapy after resection of stage III colon carcinoma: a final report. *Ann Intern Med*. 1995;122(5):321–326.
3. Jackson CH. flexsurv: a platform for parametric survival modeling in R. *J Stat Softw*. 2016;70(8):1–33.
4. Woods BS, Sideris E, Palmer S, Latimer N, Soares M. Partitioned survival and state transition models for healthcare decision making in oncology: where are we now? *Value Health*. 2017;20(10):1358–1364.

---

### Related projects

- [`ldct-lung-screening-cea`](https://github.com/renguangxi202-glitch/ldct-lung-screening-cea) — cost-effectiveness of annual low-dose CT lung-cancer screening: Markov cohort model, PSA, EVPI/EVPPI, budget impact analysis.
- [`nhefs-smoking-cessation-causal`](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal) — target-trial emulation with nine causal estimators.
- [`nhanes-sleep-hypertension`](https://github.com/renguangxi202-glitch/nhanes-sleep-hypertension) — survey-weighted NHANES epidemiology.
- [`bcg-meta-analysis`](https://github.com/renguangxi202-glitch/bcg-meta-analysis) — meta-analysis and meta-regression of BCG vaccine efficacy.