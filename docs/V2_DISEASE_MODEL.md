# PanSim v2.0 — Disease Model Summary & What's Changed

PanSim **v2.0.0** replaces the legacy v1.x COVID-19 disease engine and parameter defaults with a literature-grounded disease model. **v2.0 is intentionally incompatible with v1.x trajectories**: all validated disease mechanisms and parameters are now built-in defaults, and PanSim prints its version and active disease-model settings to `stderr` at startup.

---

## 1. Engine & Bug Fixes

- **Progression & severity bugs fixed**:
  - Decoupled single-step variant hospitalization scaling (`I3/I4 → I5_h/I6_h`, no longer squared at `I1`), with independent `--diseaseProgressionSymptScaling`, `--diseaseProgressionICUScaling` (orthogonal `P(I6_h | hosp)` preserving total IHR), `--diseaseProgressionDeathScaling`, and `--variantHospAgeScaling` (`numVariants × 7` age-band multipliers).
  - Added odds-scale variant severity (`--variantSeverityMode odds`, default) so elevated variants (e.g., Delta `2.50×`) do not saturate `80+` hospitalization probabilities (`~50%` vs `~73%` linear).
  - Fixed boundary-age `ProgressionType` lookup, `MultiBadMatrix` saturation/NaN edge cases, dense `progressionDirectory` indexing (legacy 5-class progression dirs remain loadable), missing-progression error checking, and strict validation of `--boostersPerWeek` age-group vectors (only defaulting empty vectors for scalar booster rates).
  - Fixed daytime exposure (`E`) `-0.5 d` incubation bias via exact Bernoulli day-fraction compensation (zero extra RNG draw for midnight seeding).
- **Duration distributions**:
  - Replaced uncalibrated geometric state lengths with calibrated discrete-gamma durations (`shape = 2.5` for `E`/`I1`, `shape = 2.0` for `R`) and separate fatal vs. survivor `I6_h` stays (`7.5 d` fatal vs `11.0 d` survivor for `80+` WT; `5.25 / 5.5 d` BA.1).
- **Unified immunity model (`include/immunityModel.h`)**:
  - Exponential waning (`--waningMode exponential`, default) without undocumented permanent death floors (`floor = 0.0`).
  - `7×7` antigenic similarity `--crossProtectionMatrix` (interpolation weights in `[0, 1]` between tier `different` and `similar` endpoints) plus exact same-strain protection `max(sameStrainCurve, tierCurve)`.
  - Breakthrough/reinfection infectiousness reduction (`--protectionTransmission`, `--protectionTransmissionWaning`, `--variantTransScaling`), in-hospital death protection (`--protectionDeathGivenHosp`), and optional vaccine-product mix (`--vaccineProductShares`, `--vaccineProductRelVE`) & 65+ VE scaling (`--veAge65Multiplier`).
- **Overdispersion & side-effect-free tracing**:
  - Per-episode Gamma shedding heterogeneity (`--sheddingShape 0.3` default, `k_ml ≈ 0.33`; plus optional persistent `--traitShape` & `--traitSusceptibilityExp`).
  - Side-effect-free `--infectionTrace` / `--episodeTrace` using stateless SplitMix64 infector attribution (verified byte-identical ON vs OFF).
- **Memory & safety**:
  - Per-agent state footprint reduced to **`288 B`** (smaller than v1's `308 B`).
  - Emits a startup warning to `stderr` if a loaded real population's comorbidity-class mix differs from the `populationProvenance` record written into `transition_config.json` by `scripts/generate_grounded_transitions.py` (per age band, total variation above `5%`), whatever the progression directory is called. Configs without that record get a note saying the match cannot be checked.

---

## 2. Built-In v2.0 Disease Parameters & Biological Grounding

All defaults live in `src/runtime/programOptions.cpp`, `include/simulation.h`, `include/immunization.h`, `include/policies/infectionPolicies.h`, `defaultargs.json`, and `INPUTS.md` (with preset copy in `inputConfigFiles/grounded_disease_args.json`).

### 2.1 Progression Matrices, Comorbidities & Sex (`inputConfigFiles/progressions_grounded/`, `parameters_grounded.json`)
- **6 comorbidity classes (`0..5`)** aligned to Hungarian EHIS 2019 age/sex targets (`inputConfigFiles/ehis2019_comorbidity_targets.csv`, regenerated via `scripts/update_agents_comorbidities.py` using a Gaussian copula matched to Ulambayar 2023 $P(\text{CVD}\mid\text{DM})=20.4\%$, i.e. 111 of 545 in Table 1, 2019 column; the 29.4% printed in that table is a misprint, since its components (heart attack 6.9%, stroke 5.9%, coronary disease 11.3%) sum to only 24.1%. Szeged, ages 15+: class `5` 5,457 agents, any condition at 60+ `35.7%`):
  - `0` healthy, `1` diabetes, `2` CVD (CHD/MI + stroke), `3` CKD, `4` COPD, **`5` multimorbid ($\ge 2$ chronic conditions)**.
  - Hypertension is excluded due to strong age inversion in Williamson et al. (2020) (`HR 3.10` at 18–39 falling to `0.73` at 80+).
  - Odds-scale HRs (`hosp: 1.45/1.25/1.50/1.45/2.00`, `death: 1.75/1.35/2.00/1.60/2.40`) yield death-weighted total death HRs **`1.58` (DM), `1.31` (CVD), `1.67` (CKD), `1.54` (COPD), `2.13` (multimorbid)** — matching Williamson et al. (2020) CHD (`1.17`), DM/CKD/COPD, Li et al. (2022, *Neurol Sci*, 47 studies, $N=7.27\text{M}$) stroke-specific adjusted mortality (`1.30 [1.16–1.44]`), and Henkens et al. (2022) in-hospital ORs.
  - Within-band `Max/Min` IFR spread: **`4.52×`** (`60–69`), **`3.80×`** (`70–79`), **`2.93×`** (`80+`).
- **Sex scaling**: `M/F = 1.24 hosp × 1.21 ICU × 1.10 death` $\rightarrow$ standardized per-infection M/F IFR **`1.650`** (above Williamson's population-level `1.59 [1.53–1.65]`).
- **Asymptomatic share (`P_ASYMPT`)**: Wang et al. (2023) age curve (`38%` for `0–14`, `36%` for `15–29`, `33.6%` / `29.9%` / `26.7%` for `30–39` / `40–49` / `50–59` (interpolated, mean `30%`), `22%` for `60–69`, `16%` for `70–79`, `12%` for `80+`; ~`29%` all-ages). Choosing Wang's age regression over its pooled mean (`44.1%`) is a deliberate modelling choice that strongly interacts with `--quarantinePolicy 3` (see Sec. 4).
- **Hospital ward stay (`I5_h`)**: Tobin et al. (2023) Omicron/Delta ward ratio (`0.60×`). WT mean `5.3 d` at `30–39` and `8.5 d` at `40–59` (Tobin's step at age 40; `8.1 d` per admission over `30–59`), `20.72 d` at `80+`.
- **Re-anchoring to other populations**: `progressions_grounded/` (54 matrices: 9 age bands × 6 comorbidity classes) solves healthy baselines against Szeged's EHIS 2019 comorbidity distribution to hit seroprevalence-anchored age-band `IHR` (`0.082%` → `30.35%`) and `IFR` (`0.0004%` → `15.50%`). For any other population file, re-run `scripts/generate_grounded_transitions.py --agents <agents.json> --out <dir>` and point `-P` at `<dir>`. Each run records the population it was solved against (`populationProvenance` in `transition_config.json`), and PanSim warns at startup when the loaded population does not match it.

### 2.2 Variant Severity, Transmissibility & Immunity Defaults (`WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1`)
- **Infectiousness multipliers**: `1.0, 1.5, 1.9, 2.0, 2.5, 3.0, 3.0`.
- **Hospitalization scaling (`odds`)**: **`1.0, 1.48, 2.50, 0.65, 0.60, 0.72, 0.72`**
  - Alpha `1.48` sits inside Bager 2021 (`1.42 [1.25–1.60]`), Nyberg 2021 (`1.52 [1.47–1.57]`), and Fisman & Tuite 2021 (`1.52 [1.42–1.63]`).
  - Delta `2.50` keeps Delta/WT `30–59 = 2.41` (Fisman `2.08 [1.78–2.40]`) and yields Delta/Alpha `~1.63` — an explicit compromise between Fisman's implied `1.37` and direct cohorts (`Varea-Jimenez 1.75`, `Twohig 2.26 [1.32–3.89]`).
  - Omicron `--variantHospAgeScaling`: `[3.8, 2.2, 1.2, 1.0, 1.0, 1.0, 0.9, 0.95, 1.0]` across `[0–4, 5–14, 15–29, 30–39, 40–49, 50–59, 60–69, 70–79, 80+]` (Nyberg 2022 `<10y ~1.0`, `60–69 ~0.28`, `80+ ~0.46`; extrapolated to BA.2/BA.5/XBB without variant-specific age data).
- **Critical/ICU (`I6_h`) & death (`I6_h → D1`) scaling**: **`1.0, 1.0, 1.0, 0.80, 0.76, 0.80, 0.80`** and **`1.0, 1.07, 1.12, 1.0, 1.0, 1.0, 1.0`**
  - Avoids triple-stacking Omicron severity reductions: matches Nyberg 2022 conditional death/admission ratio (`0.31/0.41 ≈ 0.76`), overall `BA.1/Delta IFR ≈ 0.30` (vs Nyberg `0.31 [0.26–0.37]`), and `BA.1/WT 60–79 IFR ≈ 0.54` (inside `[0.42, 0.72]`).
- **Immunity, waning & breakthrough VEI**:
  - Calibrated to Menegale et al. (2023) (accounting for PanSim's dose-1 waning clock where full 2-dose begins at `wk 4` and Menegale's 14-day offset: pure HL 2-dose Omicron sympt `87 d` vs `73 [53–115] d`, 3-dose `108 d` vs `97 [74–141] d`), Bobrovitz et al. (2023), Forecasting Team (2023), HUN-VE 2 (`40%` primary / `82%` booster Omicron death VE), and Madewell et al. (2022) time-averaged 2-dose VEI at `wk 12` (Alpha `74.1%` vs `75.3%`, Delta `23.3%` vs `21.9%`, BA.1 `16.4%` vs `18.2%`; `wk 5` appropriately higher at `80.2 / 25.7 / 21.0%`).
- **Post-onset infectiousness decay**: `--postOnsetInfectiousDecay 0.0` remains **OFF by default** (enabling `0.35/d` pushes presymptomatic share to `63%`, at the top of `40–62%`).

---

## 3. Verified Emergent & Unit Test Results (`v2.0.0`)

| Test Suite | Result | Key Verified Metrics (with 95% CIs where stochastic) |
|---|---|---|
| `diseaseUnitTests` (`CPU` & `GPU`) | **73 / 73 PASS** | Duration moments, fatal vs survivor `I6_h`, odds-scale `selectNext`, exponential waning, `7×7` cross-protection, VEI (`wk12`), HUN-VE 2 death VE, `288 B` footprint. |
| `verify_disease_model.py` (`GPU`) | **50 / 50 PASS** | Natural-tx incubation `WT 5.01 d` / `BA.1 3.63 d`; `k_ml = 0.330` (vs `5.78` ungrounded); WT/BA.1 GT `5.84 / 4.80 d`; presympt share `52.3%`; child/adult AR `0.555`; **Alpha/WT 30–59 IHR `1.56 [1.43–1.70]`**; **Delta/WT 30–59 IHR `2.41 [2.22–2.61]`**; **Delta 80+ IHR `0.501`**; **BA.1/WT 60–79 IFR `0.545 [0.46–0.64]`**; **BA.1/Delta all-age IFR `0.304 [0.28–0.33]`**; trace invariance **PASS**. |
| `npiReaderTests` / `deterministic_cpu_reference` | **154 / 154 & PASS** | Deterministic CPU reference refreshed on v2.0 defaults. |
| `npi_golden_cpu` / `typed` / `gpu` / `repro_gpu` | **34/34, 34/34, 34/34, 3/3 PASS** | All CPU & GPU (`sm_89`) golden references refreshed and verified bit-identical on v2.0 defaults. |
| `npi_examples` / `npi_behaviour` | **20 / 20 & 74 / 74 PASS** | All typed/legacy NPI interventions pass unchanged under v2.0 defaults. |

---

## 4. Known Limitations & Phase 2 Handoff Notes

1. **`-k` (`--infectionCoefficient`) is network- and quarantine-dependent**: Default `-k = 0.000347` is a synthetic-fixture baseline, **not** calibrated to real city graphs. On Szeged (`agents1.json` + `locations0.json`) with `--quarantinePolicy 0`, naive WT $R_0 \approx 2.5$ sits near `-k ≈ 0.00155`, whereas enabling `--quarantinePolicy 3` at `-k = 0.00083` suppresses Wave 1 nearly `7×` (`28,959 → 4,294` peak hospitalized, `33,588 → 7,528` deaths across 3 replicates) because Wang's lower `P_ASYMPT` routes more infections into symptomatic diagnosis/quarantine. Re-anchor `-k` jointly with Phase 2 mobility, testing, and NPI compliance.
2. **Care-home frailty**: Even under a `2.0×` chronic-disease multiplier for the 440 nursing-home residents, `80+` care-home IFR is only `1.13×` community (`1.009×` at `1.25×` baseline). Capturing long-term-care excess mortality (`~2–3×`) requires a separate frailty/dementia modifier rather than the 4 EHIS conditions alone.
3. **2-dose Omicron/Delta hospitalization ratio & pediatric incidental admissions**: Under PanSim's waning curves, differential Omicron escape on `VE_inf` and `VE_hosp` nearly offset in the conditional ratio `(1 - VE_h)/(1 - VE_i)`, keeping 2-dose conditional `BA.1/Delta IHR|inf ≈ 0.32–0.33` across `12–26` weeks post-dose-2. Pediatric BA.1 age scaling (`0–4: 3.8×`, `5–14: 2.2×`) reflects observational cohorts that include incidental pediatric admissions.
4. **BA.2 / BA.5 / XBB age profiles**: The Nyberg BA.1 age-scaling profile is applied uniformly to all Omicron sublineages (`BA.1..XBB`) for lack of sublineage-specific age-stratified intrinsic severity data.

---

## 5. Input Handling and Engine Fixes (GATV Port Notes)

The following input-validation and engine correctness fixes (from GATV's line-by-line Python port audit of PanSim) are included in v2.0.0 without changing any disease-model parameters or progression matrices (items 3, 4, 10, 12, and 17 were already resolved in the v2.0 disease overhaul):

| Item | Summary | Commit |
|---|---|---|
| **A** | Make `IOAgentTypes` exceptions publicly inherit `AgentTypesInputError` (`CustomErrors`), fix base message & typo | `45e71d8` |
| **1** | Reject overlapping schedules for the same `(agentType, WB, day)` slot in `AgentList::initAgentTypes` | `a515982` |
| **2 (+14)** | Strip CRLF, skip empty/`#` lines, read only first data line in `readWeeklyRatesFile`, and throw on missing/empty rate or booster files | `27dabf9` |
| **5** | Default-initialize `parser::Agents::Person::diagnosed = false` for file-loaded agents | `69c5faf` |
| **6** | Strictly validate legacy `Curfew` `HHMM-HHMM` parameter (length 9, digits, `-`, `<24h`, `<60m`) in reader & policy | `adf3911` |
| **7** | Add `work` parameter to `checkUnderageAtHome` and pass `(home, school, work)` instead of `classroom` in midnight lookups | `c7e3300` |
| **8** | Compute `Timehandler::getDay()` and `runSimulation()` duration from step counter, removing system-clock/DST dependence (+ golden refresh) | `b2fb8b5`, `3fe0443` |
| **9** | Count living `stayedHome` (`HOM`) agents directly via `getWBState() != WBStates::D` instead of subtracting columns `10` and `11` | `8209ace` |
| **11** | Upper-case location `state` in place with `std::transform` so lowercase `"open"`/`"on"`/`"off"`/`"closed"` load | `d6d7601` |
| **13** | Validate `h.mm` schedule `start`/`end`/`duration` values (`minutes < 60` or `-1`) on host load | `e5951d2` |
| **15** | Decode `Int64`/`Uint64` JSON numbers in string fields with exact `std::to_string` digits | `c8d9a0d` |
| **16** | Default progression config directory to `"."` when `-P` contains no path separator | `852ddb5` |
| **18 (IMM)** | Accumulate `IMM` column in `double` and round via `std::llround` (+ IMM-only golden/deterministic refresh) | `9894f55`, `04834df` |

---

## 6. Reproduction & Verification Commands

```bash
# Build (CPU example; use -DUSE_GPU=ON -DGPU_ATOMICS=OFF for deterministic GPU)
cmake -G Ninja -S . -B build_cpu -DUSE_GPU=OFF -DENABLE_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build_cpu

# Run unit tests & emergent 50-check disease verification suite
./build_cpu/test/diseaseUnitTests .
python3 test/disease/verify_disease_model.py ./build_gpu/panSim

# Regenerate EHIS 2019 comorbidities or re-anchor progression matrices for a custom population
python3 scripts/update_agents_comorbidities.py --input <agents.json> --output <agents_out.json>
python3 scripts/generate_grounded_transitions.py --agents <agents_out.json> --out inputConfigFiles/progressions_grounded_<population>
# then run with -P inputConfigFiles/progressions_grounded_<population>/transition_config.json
# (a separate directory keeps the repository's Szeged matrices intact; PanSim compares the loaded
#  population with the populationProvenance record each directory carries)
```

## Patients with another illness who have COVID (`--infectedPatientsApart`)

With `--otherDisease 1` a patient with another illness who becomes infectious in hospital is diagnosed at the next midnight. By default the patient stays in the same ward among the others. With `--infectedPatientsApart 1` the patient moves to a ward for COVID patients (`--covidHospitalType`, needed) when diagnosed, or goes there at once if already diagnosed when admitted, and stays there until the end of the stay. People who are infected but not found yet stay where they are. Default 0: results as before.

## Guests and nights at homes (`--homeGuestWeight`, `--homeNightWeight`)

A `masks` rule on homes lowers the infectiousness of a home for everybody in it. A calibration that uses it to match infection between people who live together also lowers it for visits. `--homeGuestWeight g` gives every pair with at least one guest the weight `g`; pairs of household members keep the home's own weight `w`. In a home with `n` people present, of whom the infectious members shed `M` and the infectious guests `G`, a member is exposed to `(w M + g G) / n` and a guest to `g (M + G) / n`. `--homeNightWeight` replaces `w` between the hours of `--homeNight`. With `g = w` the results are those without the option, and both are off by default. In the traces the infector is drawn by infectiousness times the weight of the pair; `infectiousPresent` stays the unweighted sum.
