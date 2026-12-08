# Uncertainty and Sensitivity Analysis of the Grounded PanSim Disease Model

**Branch:** `disease-model-grounding`  
**Compute:** 283 GPU simulations executed on the `cl` Slurm cluster (`erdos`/`wald`/`neumann` V100/A100) using `build_gpu_g12/panSim` (GCC 12.3.0 + CUDA 12.3, `sm_70;sm_80`) after all PR #4 review fixes (side-effect-free hash-based tracing, unbiased daytime `E` duration, odds-scale variant severity, corrected Omicron critical/death scaling, HUN-VE 2 death VE without permanent floor, calibrated prior-infection/hybrid waning, non-crossing same-strain protection).  
**Raw summary tables:** [`data/sensitivity_results/`](data/sensitivity_results/) (`r0_calibration_summary.csv`, `oat_sensitivity_summary.csv`, `lhs_envelopes.csv`, `lhs_prcc.csv`, `analysis_summary.json`).

---

## 1. Emergent Naive WT $R_0$ Calibration (`infectionCoefficient`, `-k`)

Using the grounded disease model (`progressions_grounded/`, `parameters_grounded.json`, `grounded_disease_args.json`) on Szeged (`agents1.json`, `locations0.json`, no NPIs, no quarantine, no vaccination, ~250 Day-0 WT index cases, 4 replicates per `-k`):

| `sheddingShape` | `-k` | Emergent $R_{0,\text{idx}}$ (mean ± SD) | Emergent $R_{\text{early}}$ | Offspring $k_{\text{ML}}$ | Gen. Int. (d) | Ser. Int. (d) | Presympt. Share (`I1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0.00` (homog) | `0.00050` | `1.39 ± 0.05` | `1.23` | `5.11` | `6.08` | `6.01` | `47.0%` |
| `0.00` (homog) | `0.00065` | `1.59 ± 0.08` | `1.50` | `5.15` | `5.97` | `5.88` | `50.8%` |
| `0.00` (homog) | `0.00080` | `1.85 ± 0.15` | `1.77` | `4.76` | `6.03` | `5.92` | `50.3%` |
| `0.00` (homog) | `0.00095` | `2.07 ± 0.09` | `1.99` | `5.08` | `5.90` | `5.80` | `52.2%` |
| `0.00` (homog) | `0.00110` | `2.35 ± 0.11` | `2.22` | `4.79` | `5.77` | `5.75` | `53.8%` |
| `0.00` (homog) | **`0.00130`** | **`2.64 ± 0.09`** | **`2.49`** | `4.42` | `5.68` | `5.66` | `55.4%` |
| `0.00` (homog) | `0.00155` | `3.03 ± 0.21` | `2.79` | `4.87` | `5.63` | `5.53` | `56.6%` |
| `0.30` (grounded) | `0.00050` | `1.05 ± 0.02` | `1.06` | `0.32` | `6.31` | `6.34` | `50.0%` |
| `0.30` (grounded) | `0.00065` | `1.37 ± 0.18` | `1.29` | `0.36` | `5.96` | `6.08` | `53.2%` |
| `0.30` (grounded) | `0.00080` | `1.51 ± 0.15` | `1.47` | `0.36` | `6.02` | `5.82` | `54.4%` |
| `0.30` (grounded) | `0.00095` | `1.60 ± 0.16` | `1.72` | `0.35` | `6.01` | `5.89` | `53.5%` |
| `0.30` (grounded) | `0.00110` | `2.15 ± 0.17` | `1.97` | `0.36` | `5.98` | `6.01` | `55.3%` |
| `0.30` (grounded) | `0.00130` | `2.01 ± 0.31` | `2.21` | `0.35` | `5.82` | `5.83` | `55.6%` |
| `0.30` (grounded) | **`0.00155`** | **`2.47 ± 0.33`** | **`2.43`** | **`0.36`** | **`5.87`** | **`5.72`** | **`57.3%`** |

### Key Calibration Takeaways
1. **Overdispersion recalibration effect (+29%)**: Adding grounded Gamma shedding (`sheddingShape = 0.30`) shifts the emergent offspring dispersion from $k_{\text{ML}} \approx 4.8$ to **$k_{\text{ML}} = 0.36$** (consistent with negative-binomial likelihood estimates from empirical offspring counts), and shifts the `-k` required for naive WT $R_0 \approx 2.5$ from **`0.00120`** to **`0.00155`** (+29%), because heavy-tailed mean-1 shedding concentrates mass below 1 and saturates household contacts for extreme shedders.
2. **Naive $R_0 = 2.5$ vs. Hungary Autumn 2020 effective `-k` (Stage 2 behavioural bridge)**: Under Hungary's 2020–2022 NPI schedule (`closureJun6...json`, `--quarantinePolicy 3`, Day 0 = 2020-09-23), realistic Wave 1 scale (~8,000 hospitalized) occurs at **`-k ≈ 0.00083`** — **54% of naive no-NPI `-k = 0.00155`** (corresponding to an effective Day-0 $R_e \approx 1.5$). This factor of ~0.5× represents voluntary distancing, masking, and awareness already present in Hungary in September 2020 that is not yet modeled as explicit behavioural rules in Stage 1.
3. **Emergent timing (after daytime `E` fix)**: With unbiased daytime `E` duration (naturally transmitted WT `E + I1 = 5.00 d`), emergent WT generation interval is **`5.7–6.0 d`**, serial interval is **`5.7–5.9 d`**, and presymptomatic (`I1`) transmission share is **`53–57%`** — all matching European ancestral empirical estimates (`COVID_PARAMETER_REVIEW.md` Sec. 1–2).

---

## 2. Global Uncertainty Propagation (Latin Hypercube, $N = 96$)

All 10 continuous uncertain disease parameters were sampled jointly across their literature plausible intervals from `pansim_parameter_recommendations.csv` around the Hungarian baseline (`base_k = 0.00083`, 102 weeks, 2020-09-23 to 2022-09-05):

- `k_mult` $\in [0.85, 1.25]$ (log-uniform)
- `shedding_shape` $\in [0.15, 0.60]$ (log-uniform)
- `i2_inf` $\in [0.20, 0.70]$ (uniform)
- `child_susc` $\in [0.35, 0.75]$ (uniform)
- `vei_scale` $\in [0.30, 1.60]$ (uniform multiplier on central VEI)
- `sev_scale` $\in [0.75, 1.35]$ (log-uniform multiplier on variant hosp severity)
- `var_trans_scale` $\in [0.85, 1.20]$ (log-uniform multiplier on non-WT transmissibility)
- `omicron_ward_mult` $\in [0.67, 1.33]$ (uniform, spanning Omicron ward stay 4–8 d)
- `hosp_floor` $\in [0.00, 0.40]$ (uniform asymptotic severe-disease VE floor)
- `waning_mult` $\in [0.60, 1.60]$ (log-uniform multiplier on exponential waning rates)

### 2.1 Predictive Uncertainty Envelopes (Scaled to Hungary, 9.97M)

| Output Metric | Mean | SD | 5th pct | Median (50th) | 95th pct | 95th / 5th Ratio | Observed Hungary (`korona_hun.xlsx`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cumulative COVID deaths (2 yr) | 48,492 | 16,415 | 28,899 | 42,463 | 78,263 | **2.7×** | **46,589** |
| Total hospital bed-days (2 yr) | 2.74M | 0.96M | 1.55M | 2.49M | 4.48M | **2.9×** | — |
| Cumulative infections (2 yr) | 9.85M | 2.26M | 7.21M | 9.18M | 14.27M | **2.0×** | — |
| Wave 1 (WT) peak hospitalized | 11,210 | 7,740 | 3,165 | 8,783 | 28,299 | **8.9×** | **8,045** |
| Wave 2 (Alpha) peak hospitalized | 5,139 | 1,994 | 2,886 | 4,628 | 9,438 | **3.3×** | **12,553** |
| Wave 3 (Delta) peak hospitalized | 10,029 | 9,571 | 1,422 | 6,524 | 31,157 | **21.9×** | **7,596** |
| Wave 4 (BA.1/BA.2) peak hospitalized | 17,047 | 5,498 | 10,525 | 16,004 | 28,759 | **2.7×** | **5,291** |
| Wave 5 (BA.5) peak hospitalized | 1,477 | 1,234 | 488 | 1,004 | 3,834 | **7.9×** | **1,593** |

**Diagnostic insight from the envelopes:**
- Observed Hungarian cumulative deaths (`46,589`), Wave 1 WT (`8,045` vs median `8,783`), Wave 3 Delta (`7,596` vs median `6,524`), and Wave 5 BA.5 (`1,593` vs mean `1,477`) all sit **squarely inside the pure-literature 90% prior predictive envelope**!
- **Two clear Stage 2 behavioural/structural residuals:**
  1. Wave 2 (`Alpha`, observed `12,553`) lies above the 95th percentile (`9,438`) of the static-NPI intrinsic ensemble (reflecting spring-2021 compliance fatigue / higher Alpha contact rates in Hungary).
  2. Wave 4 (`BA.1/BA.2`, observed `5,291`) lies **below the 5th percentile (`10,525`)** of the intrinsic-prior ensemble. This confirms quantitatively that intrinsic BA.1/BA.2 severity (`1.0 × WT`) cannot produce Hungary's low early-2022 hospitalization peak without either lower effective Omicron hospitalization risk (~`0.45×`, reflecting admission-threshold shifts, antivirals, or milder clinical presentation) or higher prior/hybrid immunity from a larger Wave 2 (Alpha).

### 2.2 Global Sensitivity Ranking: Partial Rank Correlation Coefficients (PRCC)

Approximate significance threshold at $N = 96, p = 10$ is $|\text{PRCC}| > 0.21$ ($p < 0.05$) and $> 0.27$ ($p < 0.01$).

| Output | `k_mult` | `var_trans` | `shed_k` | `waning` | `i2_inf` | `sev_scale` | `vei_scale` | `child_susc` | `omicron_los` | `hosp_floor` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Total deaths** | **+0.81** | **+0.72** | **+0.71** | **+0.63** | **+0.61** | **+0.52** | **-0.52** | +0.17 | -0.04 | -0.20 |
| **Total hosp bed-days** | **+0.77** | **+0.76** | **+0.65** | **+0.67** | **+0.58** | **+0.54** | **-0.53** | +0.18 | **+0.36** | **-0.29** |
| **Cumulative infections** | **+0.83** | **+0.79** | **+0.67** | **+0.76** | **+0.69** | +0.03 | **-0.66** | **+0.37** | -0.03 | +0.01 |
| **WT peak hosp** | **+0.94** | +0.08 | **+0.81** | -0.05 | **+0.83** | -0.11 | +0.01 | -0.10 | -0.07 | +0.11 |
| **Alpha peak hosp** | **+0.32** | **+0.67** | +0.15 | +0.04 | **+0.27** | **+0.39** | -0.17 | +0.19 | -0.08 | -0.18 |
| **Delta peak hosp** | **+0.53** | **+0.82** | **+0.43** | **+0.80** | **+0.39** | **+0.31** | **-0.65** | +0.12 | +0.13 | **-0.23** |
| **BA.1/BA.2 peak hosp** | **+0.35** | **+0.38** | **-0.37** | **+0.55** | +0.13 | **+0.63** | **-0.43** | **+0.22** | **+0.56** | -0.10 |
| **BA.5 peak hosp** | **+0.23** | +0.09 | +0.15 | **+0.28** | +0.09 | +0.17 | +0.12 | -0.01 | **+0.41** | -0.09 |

---

## 3. One-at-a-Time (OAT) Sensitivity Across All 15 Parameters (33 Arms × 3 Replicates)

Relative % change vs. grounded central arm (`base_k = 0.00083`, `sheddingShape = 0.30`):

| Parameter | Low / Alt Arm | High / Alt Arm | Deaths Δ% (Low / High) | Bed-Days Δ% (Low / High) | Dominant Wave Effect |
|---|---|---|---:|---:|---|
| `infectionCoefficient` (`-k`) | `0.82×` | `1.25×` | `-24.6% / +54.1%` | `-26.5% / +46.4%` | WT `-56% / +142%`, Delta `-49% / +147%` |
| `sheddingShape` ($k$) | `0.10` | `0.60` (`off`) | `-32.1% / +21.8%` (`+60.5%`) | `-29.9% / +18.8%` (`+49.6%`) | WT `-64% / +39%` (`+158%` if off) |
| `waningRate` | `0.6×` | `1.6×` | `-11.5% / +51.6%` | `-13.7% / +51.9%` | **Delta `-69% / +341%`** |
| `VEI` (breakthrough inf.) | `high` (`0.75/0.35`) | `low` (`off`) | `-8.3% / +35.7%` (`+43.4%`) | `-10.8% / +34.5%` (`+46.5%`) | **Delta `-18% / +221%` (`+286%` if off)** |
| `I2.infectious` | `0.20` | `0.75` | `-15.9% / +34.3%` | `-16.6% / +32.8%` | WT `-39% / +57%`, Delta `-51% / +114%` |
| `variantTransmissibility` | lit low | lit high | `-9.4% / +40.0%` | `-10.4% / +38.2%` | Alpha `-28% / +143%`, Delta `-67% / +133%` |
| `vaccineProductMix` | HUN-VE mix | HUN-VE + age65 `0.85` | `+24.3% / +31.0%` | `+23.6% / +30.6%` | **Delta `+121% / +125%`**, BA.1/2 `+9% / +10%` |
| `variantSeverity` | lit low | lit high | `-14.4% / +23.6%` | `-18.6% / +24.9%` | Delta `-32% / +97%`, BA.1/2 `-31% / +6%` |
| `protectionDeathGivenHosp` | `0.00` (off) | `high` | **`+18.4% / -4.8%`** | `+2.8% / +0.8%` | Direct in-hospital CFR lever without altering hospitalizations |
| `childSusceptibility` | `0.35` | `0.75` (`1.00`) | `+4.0% / +4.3%` (`+18.1%`) | `+5.1% / +3.2%` (`+16.0%`) | WT `-8% / +9%` (`+23%` at 1.0), Delta `+83%` at 1.0 |
| `hospProtectionFloor` | `0.25` | `0.40` | `-7.4% / -10.2%` | `-6.0% / -11.3%` | BA.1/2 `-12% / -21%`, BA.5 `-29% / -34%` |
| `omicronWardLOS` | `4.0 d` | `8.0 d` | `-0.5% / -0.1%` | `-13.1% / +10.6%` | **BA.1/2 `-20% / +17%`** (occupancy only, zero deaths effect) |
| `seasonalityFloor` (`trunc`) | `0.47` | `0.75` | `-1.9% / +9.1%` | `-2.0% / +8.5%` | **BA.5 `-56% / +212%`** (summer-only wave!) |
| `omicronCrossProtection` | single class | high escape | `-7.1% / +0.9%` | `-9.0% / +0.8%` | BA.5 `-57%` (single class) / `+13%` (high escape) |
| `omicronSymptScaling` | `0.85` (alt) | `1.00` (central) | `-0.8% / 0.0%` | `-4.0% / 0.0%` | BA.1/2 `-7.5%`, BA.5 `-18.9%` |

*Methodological note on stochastic variance:* Under `sheddingShape = 0.30`, replicate-to-replicate variance in 3-run OAT arms is substantial (~15–25% SD on threshold-sensitive waves like Delta). **Stage 2 calibration must therefore use $\ge 8\text{--}16$ replicates per evaluation point (or common random numbers) whenever `sheddingShape <= 0.5`.**

---

## 4. Actionable Handoff Guide for Stage 2 (Population & Behaviour Optimization)

To make Stage 2 optimization clean and identifiable, we partition PanSim's disease parameters into three tiers based on the PRCC and envelope evidence above:

### Tier A — Keep FIXED at Literature Grounded Values (well-constrained, do NOT fit in Stage 2)
- Strain-specific incubation (`E + I1`: WT/Alpha `5.0`, Delta `4.5`, BA.1 `3.6`, BA.2 `3.9`, BA.5 `3.5 d`, gamma `shape = 2.5`)
- Pre-Omicron ward/ICU durations (`I5_h`, `I6_h`, `R_h`, `maxlength >= 60`, age multipliers `0.6..2.0`)
- Age-specific ancestral IHR / IFR (care-home-inclusive) / `P(ICU|hosp)` / `P(death|ICU)` targets & odds-scale comorbidity HRs (`1.30–1.60`)
- Sex severity ratios (`M/F = 1.30` hosp, `1.35` ICU, `1.11` death) and odds-scale variant severity (`--variantSeverityMode odds`)
- Calibrated immunity anchors: pre-Omicron/Omicron vaccine VE & HUN-VE 2 death VE (`protectionDeathGivenHosp = 0.0/0.50/0.15/0.54/0.30`, no permanent floor), prior-infection/hybrid waning (Carazo, Forecasting Team, Bobrovitz), and graded `7×7` antigenic similarity weights

### Tier B — Top 6 Disease Parameters Requiring Explicit Uncertainty Propagation / Narrow Priors in Stage 2
1. **`infectionCoefficient` (`-k`)** (`PRCC = +0.77..+0.94`): directly confounded with baseline behavioural contact reduction (`~0.54×` gap between naive $R_0 = 2.5$ `-k = 0.00155` and Hungary Wave 1 `-k = 0.00083`). Once Stage 2 adds explicit baseline distancing/adherence, `-k` should move back toward `0.00155`!
2. **Variant transmissibility (`infectiousnessMultiplier`)** (`PRCC = +0.72..+0.82`): keep within intrinsic priors (`Alpha 1.3–1.9`, `Delta 1.5–2.2`, `BA.1 1.7–2.3`, `BA.2 2.2–3.1`, `BA.5 2.6–4.2`) so posterior drift diagnoses unmodeled behavioural relaxation or immune escape.
3. **Immunity waning rate (`waning_mult`)** (`PRCC = +0.63..+0.80`, **`+0.80` on Delta**): largest single driver of Wave 3 (Delta) timing and amplitude.
4. **Overdispersion (`sheddingShape`)** (`PRCC = +0.65..+0.81`): keep at `0.30` (range `0.15–0.60`), ALWAYS co-calibrating `-k` when varied, and using $\ge 8$ replicates.
5. **Asymptomatic infectiousness (`I2.infectious`)** (`PRCC = +0.58..+0.83`): broad literature CI (`0.20–0.75`), tightly interacts with Stage 2 testing/isolation behaviour.
6. **Breakthrough infectiousness reduction (`VEI`)** (`PRCC = -0.52..-0.66`, **`-0.65` on Delta**): strongly regulates Delta & Omicron breakthrough spread.

### Tier C — Stage 2 Population & Behaviour Bugs/Gaps Flagged by This Study
1. **Synthetic population `agents1.json` age-71+ zero-comorbidity artifact** (documented in [`CODE_AUDIT_FINDINGS.md`](CODE_AUDIT_FINDINGS.md)): ages 71–90 have 0% comorbidities while 60–69 have 64.9%. Once Stage 2 fixes synthetic-population comorbidity assignment, **immediately re-run `python3 scripts/generate_grounded_transitions.py --agents <new_agents.json>`** so 70+/80+ severity does not overshoot!
2. **Wave-specific behavioural adherence & testing/quarantine realism**: explaining the 0.54× Sep-2020 baseline transmission reduction, Wave 2 (Alpha) compliance fatigue vs. Wave 3 (Delta) relaxation, and 2022 Omicron hospital admission threshold / care-seeking shifts.
3. **Hungarian vaccine product mix (`--vaccineProductShares` / `--veAge65Multiplier`)**: our OAT runs show Hungary's HUN-VE 1 product mix + 65+ VE drop increases Delta hospital peak by `+121% to +125%` and total deaths by `+24% to +31%` — strongly recommending its retention (and adding age-dependent product allocation) in Hungarian-specific Stage 2 fits.
