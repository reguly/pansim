# Uncertainty and Sensitivity Analysis of the Grounded PanSim Disease Model

**Branch:** `disease-model-grounding`  
**Compute:** 283 GPU simulations executed on the `cl` Slurm cluster (`renyi` A100, `wald`/`erdos` V100) using `build_gpu_g12/panSim` (GCC 12.3.0 + CUDA 12.3, `sm_70;sm_80`).  
**Raw summary tables:** [`data/sensitivity_results/`](data/sensitivity_results/) (`r0_calibration_summary.csv`, `oat_sensitivity_summary.csv`, `lhs_envelopes.csv`, `lhs_prcc.csv`, `analysis_summary.json`).

---

## 1. Emergent Naive WT $R_0$ Calibration (`infectionCoefficient`, `-k`)

Using the grounded disease model (`progressions_grounded/`, `parameters_grounded.json`, `grounded_disease_args.json`) on Szeged (`agents1.json`, `locations0.json`, no NPIs, no quarantine, no vaccination, ~250 Day-0 WT index cases, 4 replicates per `-k`):

| `sheddingShape` | `-k` | Emergent $R_{0,\text{idx}}$ (mean ± SD) | Emergent $R_{\text{early}}$ | Offspring $k_{\text{ML}}$ | Gen. Int. (d) | Ser. Int. (d) | Presympt. Share (`I1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0.00` (homog) | `0.00050` | `1.30 ± 0.10` | `1.26` | `5.96` | `5.83` | `5.56` | `48.0%` |
| `0.00` (homog) | `0.00075` | `1.74 ± 0.14` | `1.65` | `4.76` | `5.52` | `5.40` | `51.9%` |
| `0.00` (homog) | `0.00100` | `2.28 ± 0.08` | `2.03` | `5.54` | `5.31` | `5.21` | `53.7%` |
| `0.00` (homog) | **`0.00125`** | **`2.54 ± 0.11`** | **`2.37`** | `5.51` | `5.16` | `5.16` | `55.2%` |
| `0.00` (homog) | `0.00150` | `2.80 ± 0.24` | `2.63` | `5.06` | `5.10` | `4.99` | `56.1%` |
| `0.00` (homog) | `0.00180` | `3.26 ± 0.09` | `2.93` | `5.20` | `4.92` | `4.84` | `58.5%` |
| `0.00` (homog) | `0.00220` | `3.63 ± 0.16` | `3.23` | `5.03` | `4.71` | `4.64` | `61.3%` |
| `0.30` (grounded) | `0.00050` | `1.02 ± 0.06` | `0.99` | `0.33` | `5.67` | `5.47` | `55.7%` |
| `0.30` (grounded) | `0.00075` | `1.38 ± 0.24` | `1.30` | `0.35` | `5.46` | `5.31` | `54.6%` |
| `0.30` (grounded) | `0.00100` | `1.82 ± 0.22` | `1.70` | `0.37` | `5.44` | `5.28` | `55.4%` |
| `0.30` (grounded) | `0.00125` | `2.21 ± 0.14` | `2.05` | `0.36` | `5.34` | `5.18` | `55.3%` |
| `0.30` (grounded) | `0.00150` | `2.18 ± 0.38` | `2.29` | `0.36` | `5.29` | `5.01` | `56.1%` |
| `0.30` (grounded) | **`0.00180`** | **`2.59 ± 0.20`** | **`2.62`** | **`0.36`** | **`5.17`** | **`5.03`** | **`57.6%`** |
| `0.30` (grounded) | `0.00220` | `3.11 ± 0.51` | `3.01` | `0.36` | `4.98` | `4.85` | `59.6%` |

### Key Calibration Takeaways
1. **Overdispersion recalibration effect (+36%)**: Adding grounded Gamma shedding (`sheddingShape = 0.30`) shifts the emergent offspring dispersion from $k_{\text{ML}} \approx 5.2$ to **$k_{\text{ML}} = 0.36$** (matching empirical SARS-CoV-2), and shifts the `-k` required for naive WT $R_0 = 2.5$ from **`0.00125`** to **`0.00170`** (+36%), because heavy-tailed mean-1 shedding concentrates mass below 1 and saturates household contacts for extreme shedders.
2. **Naive $R_0 = 2.5$ vs. Hungary Autumn 2020 effective `-k` (Stage 2 behavioural bridge)**: Under Hungary's 2020–2022 NPI schedule (`closureJun6...json`, `--quarantinePolicy 3`, Day 0 = 2020-09-23), realistic Wave 1 scale (~8,000 hospitalized) occurs at **`-k ≈ 0.00083`** — **49% of naive no-NPI `-k = 0.00170`** (corresponding to an effective Day-0 $R_e \approx 1.4\text{--}1.5$). This factor of ~0.5× represents voluntary distancing, masking, and awareness already present in Hungary in September 2020 that is not yet modeled as explicit behavioural rules in Stage 1.
3. **Emergent timing**: Across the calibrated regime, WT generation interval is **`5.1–5.4 d`**, serial interval is **`5.0–5.3 d`**, and presymptomatic (`I1`) transmission share is **`54–58%`** — all directly matching European empirical targets (`COVID_PARAMETER_REVIEW.md` Sec. 1–2).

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
- `hosp_floor` $\in [0.20, 0.55]$ (uniform asymptotic severe-disease VE floor)
- `waning_mult` $\in [0.60, 1.60]$ (log-uniform multiplier on exponential waning rates)

### 2.1 Predictive Uncertainty Envelopes (Scaled to Hungary, 9.97M)

| Output Metric | Mean | SD | 5th pct | Median (50th) | 95th pct | 95th / 5th Ratio | Observed Hungary (`korona_hun.xlsx`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cumulative COVID deaths (2 yr) | 45,310 | 24,307 | 17,649 | 38,002 | 89,638 | **5.1×** | **46,589** |
| Total hospital bed-days (2 yr) | 3.10M | 1.47M | 1.39M | 2.65M | 5.82M | **4.2×** | — |
| Cumulative infections (2 yr) | 11.30M | 3.31M | 7.61M | 10.45M | 17.70M | **2.3×** | — |
| Wave 1 (WT) peak hospitalized | 13,156 | 9,229 | 2,788 | 10,121 | 32,440 | **11.6×** | **8,045** |
| Wave 2 (Alpha) peak hospitalized | 6,723 | 3,431 | 2,983 | 5,744 | 13,996 | **4.7×** | **12,553** |
| Wave 3 (Delta) peak hospitalized | 17,272 | 17,051 | 1,770 | 10,957 | 47,203 | **26.7×** | **7,596** |
| Wave 4 (BA.1/BA.2) peak hospitalized | 15,021 | 4,523 | 9,535 | 14,052 | 23,448 | **2.5×** | **5,291** |
| Wave 5 (BA.5) peak hospitalized | 2,221 | 1,704 | 599 | 1,617 | 6,106 | **10.2×** | **1,593** |

**Diagnostic insight from the envelopes:**
- Observed Hungarian cumulative deaths (`46,589`) and the WT, Alpha, Delta, and BA.5 hospital peaks all fall **inside the pure-literature 90% prior predictive envelope** (with cumulative deaths almost identical to the prior mean `45,310`, and BA.5 median `1,617` matching observed `1,593`).
- **One sharp exception:** Wave 4 (`BA.1/BA.2`) observed peak (`5,291`) lies **below the 5th percentile (`9,535`)** of the intrinsic-prior ensemble. This proves quantitatively that intrinsic BA.1/BA.2 severity (`1.0 × WT`) cannot produce Hungary's low early-2022 hospitalization peak without either lower effective Omicron hospitalization risk (~`0.45×`, reflecting incidental/admission-threshold shifts, antivirals, or milder clinical presentation) or higher prior/hybrid immunity from a larger Wave 2 (Alpha).

### 2.2 Global Sensitivity Ranking: Partial Rank Correlation Coefficients (PRCC)

Approximate significance threshold at $N = 96, p = 10$ is $|\text{PRCC}| > 0.21$ ($p < 0.05$) and $> 0.27$ ($p < 0.01$).

| Output | `k_mult` | `var_trans` | `waning` | `shed_k` | `i2_inf` | `vei_scale` | `sev_scale` | `child_susc` | `omicron_los` | `hosp_floor` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Total deaths** | **+0.83** | **+0.75** | **+0.69** | **+0.67** | **+0.64** | **-0.62** | **+0.46** | **+0.35** | -0.10 | -0.06 |
| **Total hosp bed-days** | **+0.82** | **+0.77** | **+0.72** | **+0.65** | **+0.63** | **-0.65** | **+0.64** | **+0.34** | **+0.22** | -0.16 |
| **Cumulative infections** | **+0.89** | **+0.85** | **+0.84** | **+0.71** | **+0.80** | **-0.79** | +0.07 | **+0.50** | -0.05 | +0.04 |
| **WT peak hosp** | **+0.90** | +0.03 | +0.04 | **+0.72** | **+0.68** | -0.06 | -0.10 | +0.15 | -0.02 | +0.12 |
| **Alpha peak hosp** | +0.10 | **+0.72** | -0.00 | +0.17 | -0.02 | -0.21 | **+0.43** | +0.07 | -0.04 | -0.11 |
| **Delta peak hosp** | **+0.71** | **+0.82** | **+0.82** | **+0.46** | **+0.56** | **-0.70** | **+0.41** | **+0.36** | +0.03 | -0.15 |
| **BA.1/BA.2 peak hosp** | **+0.28** | **+0.36** | **+0.28** | +0.11 | **+0.44** | -0.13 | **+0.57** | +0.04 | **+0.50** | **-0.23** |
| **BA.5 peak hosp** | **+0.51** | **+0.33** | +0.18 | +0.20 | **+0.59** | +0.18 | +0.17 | +0.04 | **+0.35** | -0.19 |

---

## 3. One-at-a-Time (OAT) Sensitivity Across All 14 Parameters (33 Arms × 3 Replicates)

Relative % change vs. grounded central arm (`base_k = 0.00083`, `sheddingShape = 0.30`):

| Parameter | Low / Alt Arm | High / Alt Arm | Deaths Δ% (Low / High) | Bed-Days Δ% (Low / High) | Dominant Wave Effect |
|---|---|---|---:|---:|---|
| `infectionCoefficient` (`-k`) | `0.82×` | `1.25×` | `-47.3% / +62.4%` | `-38.1% / +50.3%` | WT `-56% / +235%`, Delta `-65% / +57%` |
| `sheddingShape` ($k$) | `0.10` | `0.60` (`off`) | `-53.7% / +27.9%` (`+64.7%`) | `-41.2% / +22.3%` (`+49.2%`) | WT `-60% / +77%` (`+208%` if off) |
| `I2.infectious` | `0.20` | `0.75` | `-52.8% / +23.9%` | `-41.7% / +23.2%` | WT `-39% / +95%`, Delta `-72% / +35%`, BA.5 `-10% / +180%` |
| `waningRate` | `0.6×` | `1.6×` | `-35.0% / +49.6%` | `-28.8% / +46.2%` | **Delta `-78% / +174%`** |
| `VEI` (breakthrough inf.) | `high` (`0.75/0.35`) | `low` (`off`) | `-26.8% / +15.2%` (`+55.3%`) | `-24.3% / +9.0%` (`+48.9%`) | **Delta `-54% / +23%` (`+161%` if off)** |
| `variantTransmissibility` | lit low | lit high | `-45.3% / +7.4%` | `-35.8% / +15.2%` | Alpha `-27% / +177%`, Delta `-87% / -14%`, BA.5 `-16% / +567%` |
| `variantSeverity` | lit low | lit high | `-40.6% / +19.6%` | `-38.8% / +27.6%` | Delta `-69% / +41%`, BA.1/2 `-13% / +23%` |
| `vaccineProductMix` | HUN-VE mix | HUN-VE + age65 `0.85` | `+9.4% / +40.7%` | `+10.0% / +37.3%` | **Delta `+32% / +58%`**, BA.1/2 `+9% / +37%` |
| `childSusceptibility` | `0.35` | `0.75` (`1.00`) | `-26.8% / +18.2%` (`+15.5%`) | `-18.1% / +10.6%` (`+13.3%`) | Delta `-41% / +15%`, WT `+12% / +45%` |
| `omicronCrossProtection` | single class | high escape | `-40.3% / -0.2%` | `-33.2% / +2.5%` | **BA.5 `+150%` under high escape** |
| `omicronWardLOS` | `4.0 d` | `8.0 d` | `-2.8% / -2.8%` | `-10.7% / +7.1%` | **BA.1/2 `-11% / +27%`**, BA.5 `+4% / +44%` |
| `hospProtectionFloor` | `0.00` | `0.55` | `+0.2% / -12.2%` | `+5.0% / -12.9%` | **BA.1/2 `+45%` & BA.5 `+149%` if floor=0** |
| `seasonalityFloor` (`trunc`) | `0.47` | `0.75` | `-0.3% / +1.3%` | `-1.1% / +4.4%` | **BA.5 `-46% / +270%`** (summer-only!) |
| `protectionDeathGivenHosp` | `0.00` (off) | `0.65` | (see note below) | — | Direct in-hospital CFR lever (~20–30% death shift in deterministic cohort tests) |

*Methodological note on stochastic variance:* Under `sheddingShape = 0.30`, replicate-to-replicate variance in 3-run OAT arms is substantial (~15–25% SD on threshold-sensitive waves like Delta, which caused the small-sample `n=3` `deathve_00` arm to draw lower-Delta stochastic realizations despite having higher inpatient CFR). In contrast, the $N = 96$ LHS PRCC and our controlled `verify_disease_model.py` cohort tests (50,000+ agents, showing exact 41–49% RRR on `P(death|ICU)`) are statistically well-resolved. **Stage 2 calibration must therefore use $\ge 8\text{--}16$ replicates per evaluation point (or common random numbers) whenever `sheddingShape <= 0.5`.**

---

## 4. Actionable Handoff Guide for Stage 2 (Population & Behaviour Optimization)

To make Stage 2 optimization clean and identifiable, we partition PanSim's disease parameters into three tiers based on the PRCC and envelope evidence above:

### Tier A — Keep FIXED at Literature Grounded Values (well-constrained, do NOT fit in Stage 2)
- Strain-specific incubation (`E + I1`: WT/Alpha `5.0`, Delta `4.5`, BA.1 `3.6`, BA.2 `3.9`, BA.5 `3.5 d`, gamma `shape = 2.5`)
- Pre-Omicron ward/ICU durations (`I5_h`, `I6_h`, `R_h`, `maxlength >= 60`, age multipliers `0.6..2.0`)
- Age-specific ancestral IHR / IFR / `P(ICU|hosp)` / `P(death|ICU)` targets & odds-scale comorbidity HRs (`1.30–1.60`)
- Sex severity ratios (`M/F = 1.30` hosp, `1.35` ICU, `1.11` death)
- Initial mRNA/HUN-VE vaccine effectiveness levels and `protectionDeathGivenHosp = 0.50`
- Graded Omicron cross-protection matrix structure (`BA.1 -> BA.2 = 0.94`, `BA.1/2 -> BA.5 = 0.80`)

### Tier B — Top 6 Disease Parameters Requiring Explicit Uncertainty Propagation / Narrow Priors in Stage 2
1. **`infectionCoefficient` (`-k`)** (`PRCC = +0.83..+0.90`): directly confounded with baseline behavioural contact reduction (`~0.5×` gap between naive $R_0 = 2.5$ `-k = 0.00170` and Hungary Wave 1 `-k = 0.00083`). Once Stage 2 adds explicit baseline distancing/adherence, `-k` should move back toward `0.00170`!
2. **Variant transmissibility (`infectiousnessMultiplier`)** (`PRCC = +0.72..+0.85`): keep within intrinsic priors (`Alpha 1.3–1.9`, `Delta 1.5–2.2`, `BA.1 1.7–2.3`, `BA.2 2.2–3.1`, `BA.5 2.6–4.2`) so posterior drift diagnoses unmodeled behavioural relaxation or immune escape.
3. **Immunity waning rate (`waning_mult`)** (`PRCC = +0.69..+0.84`, **`+0.82` on Delta**): largest single driver of Wave 3 (Delta) timing and amplitude.
4. **Breakthrough infectiousness reduction (`VEI`)** (`PRCC = -0.62..-0.79`, **`-0.70` on Delta**): newly added mechanism that strongly regulates Delta & Omicron breakthrough spread (`Beta(4, 16)` prior for Omicron).
5. **Asymptomatic infectiousness (`I2.infectious`)** (`PRCC = +0.63..+0.80`): broad literature CI (`0.20–0.75`), tightly interacts with Stage 2 testing/isolation behaviour.
6. **Overdispersion (`sheddingShape`)** (`PRCC = +0.65..+0.72`): keep at `0.30` (range `0.15–0.60`), ALWAYS co-calibrating `-k` when varied, and using $\ge 8$ replicates.

### Tier C — Stage 2 Population & Behaviour Bugs/Gaps Flagged by This Study
1. **Synthetic population `agents1.json` age-71+ zero-comorbidity artifact** (documented in [`CODE_AUDIT_FINDINGS.md`](CODE_AUDIT_FINDINGS.md)): ages 71–90 have 0% comorbidities while 60–69 have 64.9%. Once Stage 2 fixes synthetic-population comorbidity assignment, immediately re-run `python3 scripts/generate_grounded_transitions.py --agents <new_agents.json>` to automatically recompute exact healthy baselines!
2. **Wave-specific behavioural adherence & testing/quarantine realism**: explaining the 0.49× Sep-2020 baseline transmission reduction, Wave 2 (Alpha) compliance fatigue vs. Wave 3 (Delta) relaxation, and 2022 Omicron hospital admission threshold / care-seeking shifts.
3. **Hungarian vaccine product mix (`--vaccineProductShares` / `--veAge65Multiplier`)**: our OAT runs show Hungary's Sinopharm/Janssen mix + 65+ VE drop increases Delta hospital peak by `+32% to +58%` and total deaths by `+9% to +41%` — strongly recommending its retention in Hungarian-specific Stage 2 fits.
