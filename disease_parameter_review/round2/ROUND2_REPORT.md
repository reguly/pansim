# Round 2 Disease-Mechanism Grounding — Final Report & Phase 2 Handoff

**Branch:** `disease-model-round2` (branched from `disease-model-grounding` @ `8e5de62`)  
**Scope:** Biological and disease-mechanism accuracy is primary (population comorbidities, sex/comorbidity HRs, variant severity & age heterogeneity, hospital durations, incubation/timing, asymptomatic age curve, variant/dose-specific VEI, waning, and promotion of validated Round 2 settings to built-in PanSim defaults). Epidemic wave-curve fitting, mobility, testing/quarantine calibration, and NPI compliance remain deferred to Phase 2 ([`data/phase2_targets_and_intervals.csv`](data/phase2_targets_and_intervals.csv)).

---

## 1. Built-In PanSim Defaults Promoted (Answering Team Question 1)

All validated Stage 1 + Round 2 disease mechanisms and parameters are now **built-in defaults** in PanSim C++ (`programOptions.cpp`, `simulation.h`, `immunization.h`, `infectionPolicies.h`, `defaultargs.json`, `INPUTS.md`) — users no longer need to pass opt-in flags to get the grounded disease model. All regression suites and golden references (`test/reference/`, `test/npi/reference/{cpu,gpu}/`) have been regenerated and verified on these defaults.

| Mechanism / Parameter | New Built-In Default | Opt-In / Override Behaviour |
|---|---|---|
| `--progression` / `--parameters` | `progressions_grounded/transition_config.json` (42 matrices, 6 classes `0..5`) & `parameters_grounded.json` | Legacy `progressions/` (`0..4`) still supported safely via dense progression indexing (`dataProvider.cpp`). |
| `--variantSeverityMode` | `odds` (prevents 80+ saturation) | Pass `linear` for legacy probability scaling. |
| `--infectiousnessMultiplier` | `1.0,1.5,1.9,2.0,2.5,3.0,3.0` | `WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1`. |
| `--diseaseProgressionScaling` | `1.0,1.35,2.50,0.62,0.58,0.72,0.72` | Lowered Alpha (`1.35`) & restored Delta (`2.50`) — see Sec. 3. |
| `--variantHospAgeScaling` | Grounded `7×7` (`Omicron`: `3.8,2.2,1.2,1.0,0.9,0.95,1.0`) | Pass `none` or `""` for uniform `1.0`; auto-slices if `<7` variants. |
| `--diseaseProgressionICUScaling` | `1.0,1.0,1.0,0.55,0.52,0.55,0.55` | Conditional ICU share `P(I6_h \| hosp)` preserving total IHR. |
| `--diseaseProgressionDeathScaling` | `1.0,1.07,1.12,0.80,0.80,0.80,0.80` | In-ICU/critical death scaling. |
| `--waningMode` / `--sameStrainWaning` | `exponential` / `0.015` | Pass `linear` for legacy linear waning. |
| `--crossProtectionMatrix` | Grounded `7×7` antigenic interpolation weights | Pass `none` or `""` to fall back to `variantSimilarity`. |
| `--protectionTransmission` & `--variantTransScaling` | Grounded 10-slot VEI + `1.0,1.0,0.35,1.0,1.0,1.0,1.0` | Reproduces Madewell 2022 Alpha/Delta/Omicron VEI; pass `none` for uniform `1.0`. |
| `--protectionDeathGivenHosp` | `0.0,0.0,0.50,0.15,0.54,0.30,0.50,0.15,0.54,0.30` | HUN-VE 2 & Vokó 2025 death-given-hospitalization VE. |
| `--sheddingShape` / `--trunc` | `0.3` / `0.58` | Empirical SARS-CoV-2 overdispersion (`k ≈ 0.33`). Pass `0.0` to disable. |
| **`--postOnsetInfectiousDecay`** | **`0.0` (OFF by default)** | **Remains opt-in**: enabling `0.35/d` pushes presymptomatic share to the top of `40–62%` (`63%`) and conflates unmitigated viral-load decay with isolation-truncated household serial intervals. |
| `--vaccineProductShares` / `--vaccineProductRelVE` | `1.0` / `1.0` (mRNA-equivalent baseline) | Optional HUN-VE 1 Hungary product mix (`0.460,0.219,0.081,0.239` / `1.0,1.0,0.86,0.72`) in `grounded_disease_args.json`. |
| `-k` (`--infectionCoefficient`) | `0.000347` (network-neutral synthetic baseline) | Contact-network scaling parameter; must be set per population graph (see Sec. 6 for Szeged $R_0$ calibration). |

*Note on Hungarian reference runs*: Every Round 2 Hungarian reference run (`round2_central` and `round2_humix`) uses the complete grounded config (`--variantHospAgeScaling`, `--variantTransScaling`, `--crossProtectionMatrix`, `class5` population, `postOnsetInfectiousDecay=0.0`).

---

## 2. Population Update (`class5` Multimorbidity) & Non-Tautological Sensitivity Audit

Detailed methodology and pre-build checks are in [`POPULATION_UPDATE.md`](POPULATION_UPDATE.md). Key review-driven updates:

1. **Switched from `dominant` priority to explicit `class5` (`5 = multimorbid`)**: Under the initial single-class priority rule (`DM > COPD > CKD > CVD`), priority order contradicted the final hazard ratios (CKD > DM), leaving only 34–51% of 60+ CKD/CVD/COPD agents in their own class and compressing the 9–15% multimorbid population onto single-condition risk. Switching `agents1.json` (`sha256: eea1fcb1...`, backup `agents1.json.bak_orig` untouched at `12fa0844...`), `parameters_grounded.json`, and all **42** matrices in `progressions_grounded/` to `class5` assigns exact single-condition classes to single-condition agents and gives agents with $\ge 2$ latent conditions their own capped combined-risk stratum (`hosp HR 2.00, death HR 2.40` $\rightarrow$ death-weighted total HR `2.132`, in-hosp cOR `1.557`). The optional `--multimorbid-mode dominant` fallback was also fixed to risk-ordered priority `3,1,4,2` (`CKD > DM > COPD > CVD`).
2. **CVD composite & per-infection sex ratio**: Because the EHIS CVD class combines CHD (`Williamson HR 1.17`) and stroke (`HR 2.16`), CVD odds HRs were raised to `hosp 1.25 / death 1.35` (`total HR 1.311`). Because Williamson's `M/F HR 1.59 (1.53–1.65)` is a population-level hazard ratio (and women had slightly higher occupational exposure), per-infection standardized M/F IFR was set to **`1.650`** (`1.24 hosp × 1.21 ICU × 1.10 death`).
3. **Non-tautological population sensitivity audit**: Because `generate_grounded_transitions.py` re-solves healthy baselines to hit fixed age-band population `IHR`/`IFR`, population-average IFR is invariant by construction. Reporting **80+ care-home (`n=180`) vs. community (`n=8,466`) IFR** and **within-band risk spread (`Max/Min` IFR)** reveals:
   - Within-age-band `Max/Min` IFR spread under `class5`: **`4.52×`** (`60–69`), **`3.80×`** (`70–79`), **`2.93×`** (`80+`).
   - Care-home vs. community `80+` IFR across `care_home_mult = 1.00× / 1.25× / 1.50× / 2.00×`: `15.08% vs 15.51% (0.972×)` $\rightarrow$ `15.64% vs 15.49% (1.009×)` $\rightarrow$ `16.37% vs 15.48% (1.057×)` $\rightarrow$ `17.46% vs 15.45% (1.130×)`.
   - **Structural limitation**: The 4 EHIS chronic conditions alone do **not** capture long-term-care frailty/dementia excess mortality (`~2–3×` in care-home cohorts); if Phase 2 models care-home outbreaks explicitly, an independent frailty/care-home severity multiplier will be needed.

---

## 3. Resolving Alpha vs. WT, Delta vs. Alpha, Child BA.1 Scaling & Wang 2023 Asymptomatic Share

- **Alpha (`1.35`) & Delta (`2.50`) instead of Delta `3.0`**: Raising Delta to `3.0` pushed Delta/WT (`30–59`) to `~2.7–2.9` (above the Stage 1 `[2.05, 2.70]` scorecard band) and plausibly contributed to doubling the Hungarian Delta wave. Literature constrains both Alpha/WT (`Bager 2021 aRR 1.42 [1.25–1.60]`, `Nyberg 2021 1.52 [1.47–1.57]`, `Fisman & Tuite 2021 1.52 [1.42–1.63]`) and Delta/WT (`Fisman & Tuite 2021 2.08 [1.78–2.40]`), alongside Delta/Alpha (`Varea-Jimenez 2023 1.75`, `Twohig 2021 2.26 [1.32–3.89]`). Setting **`Alpha = 1.35`, `Delta = 2.50`, `BA.1 = 0.62`** yields:
  - `Delta / WT (30–59)` = **`2.395`** (restoring Stage 1's original `[2.05, 2.70]` band) and `Delta 80+ IHR = 49.9%` (restoring Stage 1's `[0.42, 0.56]` band);
  - `Delta / Alpha (30–59)` = **`1.651`** (`60–69`: `1.608`), right alongside Varea-Jimenez `1.75` and inside Twohig's CI;
  - `BA.1 / Delta` unvac IHR = **`<10: 0.983`**, **`60–69: 0.278`**, **`80+: 0.463`**, **`all: 0.342`** (note: `all` sits slightly above Nyberg's `0.30 [0.28–0.32]` as an explicit trade-off of keeping Delta at `2.50` rather than `3.0`).
- **Split child BA.1 scaling (`0–4: 3.8×`, `5–14: 2.2×`)**: Replaces the earlier flat `4.5×` on both `0–4` and `5–14` so Nyberg's `<10` estimate (`1.10 [0.85–1.42]`, realized `<10` `0.983`) is concentrated in young children (`0–4`) rather than over-inflating ages `10–14`. Caveat: pediatric Omicron hospitalisation rates in observational cohorts include a substantial share of incidental admissions with SARS-CoV-2.
- **Wang 2023 asymptomatic age curve (`29.6%` all-ages vs. `44.1%` pooled)**: Wang et al. (2023) reports an internal tension between its pooled meta-analytic mean (`44.1%`) and its own age-regression curve (`36.2%` at `13.5 y` falling to `8.1%` at `90.5 y`, which implies `29.6%` on Szeged's age pyramid). Following the age curve is a **deliberate modeling choice** (not forced by data) that should be tracked in Phase 2 because it is the single Round 2 disease change with the largest interaction with `--quarantinePolicy 3` (see Sec. 6).

---

## 4. Final Verification Results (`E1–E8`) & Corrected Literature Comparisons

Most single-parameter mechanism checks confirm faithful C++/matrix implementation (by construction); genuinely **emergent / non-trivial checks** (not directly tuned to the target) are explicitly marked **`[Emergent]`**.

| Exp | Metric | Final Round 2 Value | Corrected Literature Target & Notes | Type / Status |
|---|---|---:|---|---|
| **E1** | Standardized M/F IFR (death-wt) | **1.650** | Per-infection slightly above Williamson pop-level `1.59 [1.53–1.65]` | Implementation |
| **E1** | Diabetes / CVD / CKD / COPD / Multimorbid total death HR | **1.576 / 1.311 / 1.672 / 1.537 / 2.132** | Williamson: DM `1.5`, CVD (CHD+stroke) `~1.3`, CKD `1.4–2.0`, COPD `1.5`; multimorbid capped `~2.1` | Implementation |
| **E1** | In-hosp conditional death OR (DM / CVD / CKD / COPD / Multimorbid) | **1.353 / 1.186 / 1.440 / 1.295 / 1.557** | Henkens 2022: DM `1.47`, CVD `1.22`, CKD `1.61`, COPD `1.30` | Joint fit |
| **E2** | Early-growth intrinsic GT (`WT / Alpha / Delta / BA.1 / BA.2 / BA.5`) | **6.05 / 6.03 / 5.54 / 4.92 / 4.90 / 4.58 d** | Xu intrinsic: Alpha `5.86 [5.47–6.26]`, Delta `5.67 [3.79–7.55]` | **`[Emergent]` Inside CI** |
| **E2** | Unmitigated late SI (`Delta / BA.1 / BA.2 / BA.5`), `decay=0` | **4.68 / 4.26 / 4.57 / 4.26 d** | **Upper bound**: Madewell's `3.9 / 3.3 / 2.9 / 2.3 d` were measured under household testing & isolation, NOT unmitigated transmission. | **`[Emergent]` Upper bound** |
| **E2** | Presymptomatic transmission share (`WT / Alpha / Delta / BA.1`) | **56.7 / 53.9 / 54.5 / 48.0%** | Empirical `40–62%` (opt-in `decay=0.35/d` pushes WT/Delta to `62.8–63.2%`, justifying keeping `decay=0` default) | **`[Emergent]` Inside range** |
| **E3** | Natural-tx incubation (`WT / Alpha / Delta / BA.1 / BA.2 / BA.5`) | **5.02 / 5.01 / 4.52 / 3.60 / 3.90 / 3.50 d** | Xu: `5.0–6.5 / 4.92 / 4.63 / 3.49 / 4.06 / 3.81 d` (P13 `WT=6.5d` sensitivity: `Inc 6.50 d, GT 6.98 d`) | Implementation |
| **E4** | Unvaccinated household SAR (`Alpha / Delta / BA.1`) | **39.7% / 43.6% / 43.0%** | **Caveat**: Madewell's pooled SAR (`36.4 / 29.7 / 42.7%`) includes vaccinated contacts; unvaccinated-contact SAR is higher, so Delta `43.6%` vs `29.7%` is not directly comparable. | **`[Emergent]` Caveated** |
| **E4** | Direct 2-dose VEI at **`wk5` (peak)** vs. **`wk12` (time-avg)** | **Alpha `80.2 / 74.1%`, Delta `25.7 / 23.3%`, BA.1 `21.0 / 16.4%`** | Madewell time-averaged VEI: Alpha `75.3 [69.9–79.8]%`, Delta `21.9 [11.0–31.5]%`, BA.1 `18.2 [0.6–32.6]%`. **`wk5` sits above, `wk12` sits right on target!** | Implementation (timing fixed) |
| **E4** | Direct 3-dose wk2 booster VEI (`BA.1`) | **35.4%** | Puhach / P9: `20–50%` (low confidence) | Implementation |
| **E5** | BA.1/Delta unvac IHR (`<10` / `60–69` / `80+` / `all`) | **0.983 / 0.278 / 0.463 / 0.342** | Nyberg unvac: `<10: 1.10 [0.85–1.42]`, `60–69: 0.25 [0.21–0.30]`, `80+: 0.47 [0.40–0.56]`, `all: 0.30 [0.28–0.32]` | **`[Emergent]` shape** |
| **E5** | BA.1/Delta matched 2-dose wk12 18+ IHR | **0.316** | **Target note**: Should be compared against Nyberg's *vaccinated* stratum (higher than unvac `0.30` due to Omicron vaccine escape: Nyberg 2-dose HR `~0.41–0.49` depending on dose timing), NOT the unvac `0.28–0.30` target. PanSim's `0.316` reflects lower differential hosp-VE waning at `wk12` (`69%` BA.1 vs `85%` Delta). | Caveated |
| **E5** | Delta/Alpha unvac IHR (`30–59` / `60–69` / `all`) | **1.651 / 1.608 / 1.520** | Varea-Jimenez `1.75`, Twohig `2.26 [1.32–3.89]` (while keeping Delta/WT `30–59 = 2.395`) | Implementation |
| **E5** | Hospitalised 18+ BA.1/Delta ICU RR / Death RR | **0.559 / 0.549** | Hyams: FiO2>28% `0.42`, vent/death `0.33` (kept conservative for BA.1/WT IFR `0.360`) | Implementation |
| **E6** | Ward BA.1/Delta LOS ratio (`0–39` / `40–69` / `70+`) & post-ICU `R_h` | **0.600 / 0.603 / 0.629** & **0.625** | Tobin: `0.55–0.65` & `0.60–0.63`; Delta `70+/0–39` gradient `2.54×` (Tobin `3.4×`, limited by `30–59` band) | **`[Emergent]` Inside CI** |
| **E7** | Asymptomatic share (`5–14` / `30–59` / `80+` / `all`) | **43.5% / 30.1% / 11.9% / 29.7%** | Wang age curve (`36.2 [26.0–46.5]%` at `13.5 y` $\rightarrow$ `8.1 [3.4–12.7]%` at `90.5 y`); pooled `44.1%` choice documented | Implementation |
| **E8** | Pure decay half-lives & clock alignment (`2-dose` vs `3-dose` vs `prior-inf`) | **2d Om sympt pure HL `87 d` (full `52.0%` @ wk4); 3d Om sympt pure HL `108 d` (full `68.0%` @ wk0); prior-inf hosp `84.6/81.4/75.2%`** | **Clock note**: PanSim's `weeksSinceImm` starts at **dose 1** (`full 2-dose` activates at `wk 4 ≈ 7–14 d` post-dose-2), whereas booster/prior-inf start at `wk 0`. Removing Menegale's 14-day offset gives pure HL: 2d Om sympt **`73 d [53–115]`** (PanSim `87 d` inside CI), 3d Om sympt **`97 d [74–141]`** (PanSim `108 d` inside CI); Bobrovitz prior-inf hosp `82.5/80.1/74.6%`. | Verified (clock-aligned) |

---

## 5. Disease-Only Global Sensitivity Analysis — Genuine Cross-Couplings

From our 48-sample single-replicate LHS sweep (`scripts/disease_sensitivity/run_round2_gsa.py`, `n=48` samples across 12 uncertain disease parameters):
- Direct diagonal correlations (`PRCC = ±1.00`, e.g., `p13_wt_inc -> incubation`, `p16_waning -> half-life`) merely verify parameter wiring.
- The **genuinely informative cross-couplings** for Phase 2 calibration are:
  1. **Delta/Alpha vs. BA.1/Delta coupling (`PRCC = -0.78 to -0.93`)**: Raising Delta severity directly reduces realized BA.1/Delta IHR across all age bands, so Delta and BA.1 severity priors must always be adjusted jointly.
  2. **Incubation + post-onset decay $\rightarrow$ presymptomatic share (`PRCC = +0.79` and `+0.87`)**: Both shift the presymptomatic transmission share (`median 0.63` when `decay > 0` is sampled in `[0, 0.5]`, pushing past the `0.62` upper bound — confirming why `postOnsetInfectiousDecay` stays `0.0` by default).
  3. **Asymptomatic share $\rightarrow$ comorbidity HRs (`PRCC = -0.35`)**: Changing `P_ASYMPT` changes the conditional symptomatic hospitalization probability `h0` when re-solving to fixed age-band IHR, which slightly shifts odds-scale attenuation of comorbidity HRs.

---

## 6. Re-Anchoring $R_0$ vs. `-k`, Corrected Hungarian Reference Comparison & Phase 2 Handoff

### 6.1 Naive WT $R_0$ vs. `-k` Re-Anchoring (Round 2 Model)
Running `scripts/disease_sensitivity/run_r0_calibration.py` (`--quarantinePolicy 0`, 3 replicates/point on the Round 2 `class5` + Wang `29.6%` asymptomatic model):

| `sheddingShape` | `-k` | Round 2 `R0_idx` / `R_early` | Stage 1 Reference (`k=0.00080 / 0.00150`) | `k_ml` | Early `GT` |
|---:|---:|---:|---|---:|---:|
| `0.00` | `0.00083` | `1.99 / 1.82` | Stage 1 `k=0.00080`: `1.85 / 1.71` | `5.67` | `5.92 d` |
| `0.00` | `0.00120` | `2.55 / 2.37` | — | `5.34` | `5.83 d` |
| **`0.30` (default)** | `0.00083` | **`1.55 / 1.61`** | Stage 1 `k=0.00080`: `1.51 / 1.47` | `0.33` | `5.95 d` |
| **`0.30` (default)** | `0.00140` | `2.46 / 2.28` | — | — | — |
| **`0.30` (default)** | `0.00160` | **`2.41 / 2.49`** | Stage 1 `k=0.00150`: `~2.50` | — | — |
| **`0.30` (default)** | `0.00180` | `2.69 / 2.60` | — | — | — |

**Key diagnostic finding**: Under naive unmitigated transmission (`--quarantinePolicy 0`), WT $R_0$ at a given `-k` **barely moved** between Stage 1 and Round 2 (naive WT $R_0 \approx 2.50$ still sits at `-k ≈ 0.00155`, and `-k = 0.00083` gives naive `R0 ≈ 1.55–1.61` vs `1.47–1.51` in Stage 1). **Why then did the Hungarian WT wave drop by ~50% at fixed `-k = 0.00083`?** Because the Hungarian scenario enables `--quarantinePolicy 3` (symptomatic diagnosis + household/workplace quarantine): lowering `P_ASYMPT` from `40%` (Stage 1) to `29.6%` (Wang 2023 age curve) sends ~25% more infected agents through the symptomatic/diagnosed/quarantined pathway, reducing effective $R_t$ during Wave 1 and Wave 2. Consequently, **the `-k = 0.00083` bridge from Stage 1 is no longer calibrated under `--quarantinePolicy 3`**, and `-k` must be re-anchored jointly with testing/quarantine/behaviour in Phase 2.

### 6.2 Final Round 2 Hungarian Reference Log (Not Tuned; Single Canonical `korona_hun.xlsx` Extraction)
Logged across `8` replicates on `cl` GPUs (`-k 0.00083`, `102` weeks, `closureJun6_real_later3_delta_omicronBA2_earlier8.json`, `--quarantinePolicy 3`) using the final `class5` + `Alpha 1.35 / Delta 2.50 / BA.1 0.62` built-in defaults. Observed benchmarks use one canonical extraction of `korona_hun.xlsx` (`analyze_results.py::load_hungarian_ground_truth` & `common.py::wave_windows()`):

| Metric (Hungary-scaled, mean ± SD, `n=8`) | Stage 1 (`humix`) | Round 2 Final (`central`) | Round 2 Final (`humix`) | Observed (`korona_hun.xlsx`) | R2 `humix` / Obs |
|---|---:|---:|---:|---:|---:|
| **2-yr total COVID deaths** (`days 0..713`) | `45,495` | `26,341 ± 5,405` | `32,419 ± 7,763` | **`46,589`** | `0.70×` |
| **Overall peak hospital occupancy** | `16,833` | `11,069 ± 1,058` | `13,195 ± 2,238` | **`12,553`** (Alpha) | `1.05×` |
| Wildtype (`d 0..130`) peak hosp / deaths | `8,859` / — | `3,855 ± 892` / `5,827 ± 868` | `3,855 ± 892` / `5,841 ± 879` | **`8,045` / `11,822`** | `0.48×` / `0.49×` |
| Alpha (`d 131..265`) peak hosp / deaths | `7,521` / — | `3,485 ± 1,164` / `3,652 ± 1,174` | `3,639 ± 1,120` / `3,917 ± 1,330` | **`12,553` / `17,357`** | `0.29×` / `0.23×` |
| Delta (`d 326..474`) peak hosp / deaths | `6,949` / — | `4,865 ± 3,230` / `3,694 ± 3,060` | `9,020 ± 5,323` / `7,451 ± 6,651` | **`7,596` / `9,906`** | `1.19×` / `0.75×` |
| BA.1/BA.2 (`d 475..615`) peak hosp / deaths | `16,833` / — | `11,069 ± 1,058` / `12,505 ± 2,904` | `12,979 ± 2,113` / `14,443 ± 2,377` | **`5,291` / `6,491`** | `2.45×` / `2.23×` |
| BA.5 (`d 616..712`) peak hosp / deaths | `1,450` / — | `746 ± 206` / `411 ± 149` | `655 ± 247` / `432 ± 227` | **`1,593` / `744`** | `0.41×` / `0.58×` |

**Honest correction & assessment**:
- **Corrected Omicron comparison**: Stage 1's BA.1/BA.2 peak was **`15,551–16,833`** (NOT `~27k`, as erroneously stated in an earlier draft). Final Round 2 BA.1/BA.2 peak is `11,069` (`central`, `0.71×` Stage 1) and `12,979` (`humix`, `0.77×` Stage 1) — a genuine `23–29%` reduction from Nyberg severity + Tobin ward stay, but still `~2.1–2.5×` observed `5,291` (and deaths `~2.2×` observed `6,491`).
- **Effect of restoring Delta `3.0 → 2.50`**: Lowering Delta back to `2.50` immediately eliminated the artificial doubling of the Delta wave (bringing `round2_humix` Delta peak down from `16,847` / `2.22×` obs to `9,020 ± 5,323` / `1.19×` obs, and Delta deaths from `13,571` to `7,451` / `0.75×` obs).
- **Phase 2 takeaway**: Wave-by-wave errors are real and no longer hidden by error cancellation (`WT 0.49×`, `Alpha 0.23×`, `Delta 0.75×`, `BA.1/2 2.23×`, `BA.5 0.58×`, total `0.70×`). Re-anchoring `-k` under `--quarantinePolicy 3` (given Wang's lower `P_ASYMPT`) together with Phase 2 behavioural/mobility/compliance updates is the clear starting point for Phase 2.

---

## 7. Scorecard Band Audit (Answering Team Question 2) & Full Regression Matrix

### 7.1 Exact Scorecard Band Changes (`test/disease/verify_disease_model.py`, Round 2 vs. Stage 1 `8e5de62`)
Every band modification corresponds strictly to an intentional Round 2 biological parameter update; **both Delta bands were restored verbatim to Stage 1**:

| Scorecard Check | Stage 1 Band (`8e5de62`) | Round 2 Final Band | Final Measured Value | Reason |
|---|---:|---:|---:|---|
| `Delta / WT IHR ratio (30-59)` | `[2.05, 2.70]` | **`[2.05, 2.70]` (unchanged)** | `2.3950` | Restored after Delta `3.0 → 2.50` |
| `Delta 80+ IHR` | `[0.42, 0.56]` | **`[0.42, 0.56]` (unchanged)** | `0.4992` | Restored after Delta `3.0 → 2.50` |
| `Ward stay I5_h WT 30-59 / 80+ / BA.1 30-59` | `[8.0,10.0]` / `[16.0,20.0]` / `[5.2,6.8]` | `[7.2,9.2]` / `[19.0,23.5]` / `[3.6,5.1]` | `8.14 / 20.78 / 4.30 d` | Tobin 2023 ward ratio (`0.60×`) & age gradient |
| `WT P(sympt) 0-4 / 30-59 / 60-69 / 80+` | `0.40 / 0.60 / 0.70 / 0.80 ±0.03` | `0.56 / 0.70 / 0.78 / 0.88 ±0.03` | `0.561 / 0.700 / 0.787 / 0.880` | Wang 2023 age-stratified asymptomatic curve |
| `WT Diabetes/Healthy IHR (30-59, 60-69)` | `[1.25, 1.85]` | `[1.18, 1.72]` | `1.339 / 1.277` | `class5` + odds-scale Williamson/Henkens HRs |
| `WT Comorbid 60-69 P(sympt)` | `[0.65, 0.75]` | `[0.73, 0.83]` | `0.7676` | Wang 2023 `60–69` baseline (`0.78`) |
| `WT Male/Female IHR & IFR (30-79)` | `[1.15, 1.45]` & `[1.60, 2.30]` | `[1.10, 1.40]` & `[1.42, 1.92]` | `1.264` & `1.853` | M/F standardized IFR `1.948 → 1.650` |
| `BA.1 / WT P(ICU\|hosp)` & `intrinsic IFR` | `[0.55, 0.75]` & `[0.42, 0.72]` | `[0.46, 0.66]` & `[0.22, 0.42]` | `0.600` & `0.360` | BA.1 `hosp 0.62`, `ICU 0.55`, `death 0.80` (Nyberg/Hyams) |
| `Realized breakthrough VEI (BA.1 wk5 / wk25)` | `[0.11, 0.20]` & `[0.02, 0.09]` | `[0.16, 0.26]` & `[0.06, 0.15]` | `0.217` & `0.108` | Anchored Madewell `18.2%` at `wk12` (so `wk5` sits above) |

All remaining 32 checks in `verify_disease_model.py` kept their exact Stage 1 bands.

### 7.2 Full Regression Test Matrix (Final Built-In Defaults)

| Suite | Platform | Result |
|---|---|---|
| `diseaseUnitTests` (`disease_unit`) | CPU & GPU (`sm_89`) | **73 / 73 PASS** (per-agent memory unchanged at `288 B <= 308 B`) |
| `verify_disease_model.py` (`disease_emergent`) | Local GPU (`sm_89`) | **47 / 47 PASS** |
| `npiReaderTests` (`npi_reader`) | CPU | **154 / 154 PASS** |
| `deterministic_cpu_reference` | CPU | **PASS** (regenerated on Round 2 defaults) |
| `npi_golden_cpu` & `npi_golden_cpu_typed` | CPU | **34 / 34 PASS** (regenerated on Round 2 defaults; `hu_jun6` dense-index compatibility verified) |
| `npi_repro_gpu` & `npi_golden_gpu` | Local GPU (`sm_89`) | **3 / 3 repro & 34 / 34 golden PASS** |
| `npi_examples` | CPU | **20 / 20 PASS** |
| `npi_behaviour` | CPU | **74 / 74 PASS** |
