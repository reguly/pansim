# Disease Model Grounding — Progress Log & Handoff Guide

**Branch:** `disease-model-grounding` (branched from `main` @ `9199916`)  
**Last updated:** 2026-12-08  
**Status:** Phases 0–5 **COMPLETE** (code fixes, grounded mechanisms, superspreader overdispersion & tracing port, grounded parameter bundle, 58 unit + 38 emergent tests passing on CPU & GPU, 283 cluster GPU runs analyzed, full documentation written).

---

## 1. Commit Map (`disease-model-grounding`)

| Commit | Phase | Summary |
|---|---|---|
| `dfddf95` | Phase 1 | Core C++/CUDA bug fixes (9 bugs resolved), decoupled single-step severity scaling, discrete gamma & fatal ICU durations, unified `include/immunityModel.h` (exponential waning + floor, `7×7` cross-protection, VEI, `VE_death|hosp`, product mix, 65+ VE), and superspreader overdispersion + tracing port (`gammaMeanOne`, `--sheddingShape`, `--traitShape`, `--infectionTrace`, `--episodeTrace`). |
| `a394e60` | Phase 2 | `scripts/generate_grounded_transitions.py`, `inputConfigFiles/progressions_grounded/` (35 age×precondition matrices + `transition_config.json`), `inputConfigFiles/parameters_grounded.json`, `inputConfigFiles/grounded_disease_args.json`. |
| `d7b88bf` | Phase 3 | Tier 1 C++ unit tests (`test/disease/diseaseUnitTests.cpp`), Tier 2 emergent verification suite (`test/disease/verify_disease_model.py`), CTest registration (`test/CMakeLists.txt`), cluster sensitivity/benchmark scripts (`scripts/disease_sensitivity/`), `CODE_AUDIT_FINDINGS.md`, `IMPLEMENTATION_PLAN.md`, `data/verification_scorecard.json`. |
| *(final commit)* | Phase 4–5 | Stdlib XLSX reader + `parse_pansim_stdout` fix, cluster `R0` / OAT / LHS / Hungarian benchmark results (`data/sensitivity_results/`), `SENSITIVITY_AND_UNCERTAINTY.md`, `HUNGARIAN_BENCHMARK.md`, `PROGRESS.md`, updated `IMPLEMENTATION_PLAN.md`. |

---

## 2. Verification Test Results Summary

| Test Suite | Target / Platform | Result | Key Verified Metrics |
|---|---|---|---|
| `diseaseUnitTests` (`disease_unit`) | CPU (GCC 12.4) & GPU (CUDA 12.0 SM_89 & `cl` CUDA 12.3 SM_70/80) | **58 / 58 PASS** | Independent `8×7` `BasicAgentMeta` slots, boundary-age `ProgressionType` (`0..95 × 0..4`), `gammaMeanOne` moments, calibrated truncated geometric (`R=20.84d` vs `21d`) & discrete gamma (`E/I1/I5_h/I6_h/R` exact means + interior mode), fatal vs survivor `I6_h` stays, NaN-free & orthogonal-ICU `selectNext`, exponential+floor waning, `7×7` cross-protection, VEI, `VE_death|hosp`, hybrid immunity fix, product/age-65 VE. |
| `verify_disease_model.py` (`disease_emergent`) | Local RTX 4050 GPU (`GPU_ATOMICS=OFF`) | **38 / 38 PASS** | WT/Delta/BA.1 incubation (`5.01 / 4.50 / 3.60 d`), age-stratified `I5_h` (`9.20 d` 30–59 vs `18.08 d` 80+, `5.58 d` BA.1), WT age-band P(sympt)/IHR/IFR exact match, unsaturated comorbid 60–69 (`P(sympt)=0.718`, Diabetes IHR ratio `1.51–1.59`), Male/Female IHR `1.31` & IFR `2.10`, single-step Delta `2.39×` IHR, BA.1 `0.279×` ICU share, BA.1 wk5 & wk25 `VE_inf / VE_hosp / VEI / VE_death|ICU (0.414)`, emergent `k_ml = 0.345` vs `4.29` baseline, WT/BA.1 gen intervals (`5.37 / 4.14 d`), presymptomatic share `0.536`, child/adult AR ratio `0.647`. |
| `npiReaderTests` (`npi_reader`) | CPU | **154 / 154 PASS** | Existing NPI closure-rule reader unaffected. |
| `test/npi/run_examples.sh` (`npi_examples`) | Local GPU | **20 / 20 PASS** | All 20 typed/legacy NPI intervention examples run cleanly. |

*(Note on legacy golden hash tests `deterministic_cpu_reference` and `npi_golden_*`: because this branch intentionally fixes 9 core disease-model bugs including `MAX(6, state)`, boundary-age `ProgressionType`, `MultiBadMatrix`, and `LengthOfState` support, legacy bit-for-bit trajectory hashes from buggy `main` will naturally differ and should be regenerated once this branch is merged into `main`.)*

---

## 3. Reproduction Commands

### Local CPU / GPU Build & Tests
```bash
# Configure & build (GPU example; use -DUSE_GPU=OFF for CPU)
cmake -G Ninja -S . -B /tmp/build_dm_gpu -DUSE_GPU=ON -DGPU_ATOMICS=OFF -DENABLE_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/build_dm_gpu -j4

# Tier 1 C++ unit tests
/tmp/build_dm_gpu/test/diseaseUnitTests .

# Tier 2 emergent epidemiological verification (~5 min on RTX 4050)
python3 test/disease/verify_disease_model.py /tmp/build_dm_gpu/panSim --out-json disease_parameter_review/data/verification_scorecard.json

# Regenerate grounded progression matrices (e.g. after Stage 2 population updates!)
python3 scripts/generate_grounded_transitions.py --agents inputRealExample/agents1.json --out inputConfigFiles/progressions_grounded
```

### Cluster (`cl`) Build & Slurm GPU Sweeps
```bash
# On cl (uses GCC 12.3.0 + CUDA 12.3 for both V100 sm_70 and A100 sm_80; stage libstdc++.so.6 for nodes without /opt/ohpc GCC 12)
cd ~/pansim_dm_grounding
export PATH=/opt/ohpc/pub/compiler/gcc/12.3.0/bin:$PATH
export LD_LIBRARY_PATH=$HOME/pansim_dm_grounding/build_gpu_g12/libs:$LD_LIBRARY_PATH
module load gpu/cuda/12.3 cmake/3.24.2

# Run WT R0 calibration, OAT sensitivity, LHS global PRCC, or Hungarian benchmark:
python3 scripts/disease_sensitivity/run_r0_calibration.py ./build_gpu_g12/panSim --repo-root . --out-dir results_dm --reps 4
python3 scripts/disease_sensitivity/run_sensitivity_suite.py ./build_gpu_g12/panSim --mode oat --base-k 0.00083 --out-dir results_dm --shard 0/4
python3 scripts/disease_sensitivity/run_sensitivity_suite.py ./build_gpu_g12/panSim --mode lhs --base-k 0.00083 --lhs-samples 96 --out-dir results_dm --shard 0/4
python3 scripts/disease_sensitivity/run_sensitivity_suite.py ./build_gpu_g12/panSim --mode benchmark --base-k 0.00083 --reps 8 --out-dir results_dm --shard 0/2

# Aggregate & analyze locally (dependency-free stdlib XLSX reader)
python3 scripts/disease_sensitivity/analyze_results.py --results-dir /tmp/cl_results_dm --repo-root . --out-dir disease_parameter_review/data/sensitivity_results
```

---

## 4. Documents Produced in `disease_parameter_review/`

- [`DISEASE_MODEL_REPORT.md`](DISEASE_MODEL_REPORT.md) — **Comprehensive Technical Specification & Results Report**: complete parameter architecture, mathematical interrelationships, state machine, emergent $R_0$ / timing / dispersion properties, 3-tier verification scorecard, Hungarian fit diagnostics, and Stage 2 calibration roadmap.
- [`CODE_AUDIT_FINDINGS.md`](CODE_AUDIT_FINDINGS.md) — Answers to all open questions in `COVID_PARAMETER_REVIEW.md`, all 9 C++/CUDA bugs discovered on `main`, `agents1.json` comorbidity audit (71+ = 0% artifact), and superspreader integration plan.
- [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) — Architecture, design decisions, and milestone checklist.
- [`SENSITIVITY_AND_UNCERTAINTY.md`](SENSITIVITY_AND_UNCERTAINTY.md) — WT $R_0$ calibration (`shed=0` vs `0.30`), 96-sample LHS predictive uncertainty envelopes & PRCC rankings, 33-arm OAT sensitivity table, and Stage 2 parameter prioritization guide.
- [`HUNGARIAN_BENCHMARK.md`](HUNGARIAN_BENCHMARK.md) — 2020–2022 Hungarian multi-wave comparison against `korona_hun.xlsx` (plus caveated ODE reconstruction reference) and disease-vs-behaviour residual diagnosis.
- [`PROGRESS.md`](PROGRESS.md) — This handoff & reproduction log.
- [`data/verification_scorecard.json`](data/verification_scorecard.json) — Machine-readable 47-check emergent GPU verification scorecard (including side-effect-free tracing, natural-transmission WT/BA.1 incubation, odds-scale Delta 80+, BA.1 intrinsic IFR, and HUN-VE 2 death VE).
- [`data/sensitivity_results/`](data/sensitivity_results/) — Machine-readable CSV/JSON tables from all 283 refreshed cluster GPU runs.

---

## 5. Phase 6: PR #4 Review Fixes & Re-Validation

All 28 inline comments and top-level review items from PR #4 (`review #6241879318`) were audited, fixed, and re-validated:

- **Engine & Determinism Fixes**:
  - Replaced `RandomGenerator::randomUnit()` in `attributeInfectors()` with a stateless SplitMix64 hash (`--infectionTrace` ON vs OFF verified byte-identical).
  - Fixed `infectionTrace` `variant` column to output the last infected variant index alongside `variantMask` (`stat.variant`).
  - Fixed daytime `E` incubation `-0.5 d` bias via exact Bernoulli day-fraction compensation (`deficit = 1 - elapsedFrac`, zero extra draw for midnight seeding): natural-transmission WT `E + I1 = 5.00 d` (was `4.47 d`), BA.1 `3.62 d`.
  - Fixed same-strain waning crossing bug (`ve_inf = max(sameStrainCurve, tierCurve)`).
  - Restored linear-mode `halfDose` waning (`* 0.5f` post-waning) and `locationList.h` RNG draw order when `susc > 0`.
  - Added startup `std::cerr` warning when truncated geometric `avgLength > (maxlength + 1) / 2` (e.g. legacy `R_h`).
  - Added `--variantSeverityMode linear|odds` (`linear` legacy default, `odds` in grounded config) so Delta `×2.5` avoids 80+ saturation (realized 80+ IHR `0.4745` vs `~0.73`).
  - Removed undocumented `0.5 × floorHosp` death floor in `immunityModel.h`.
  - Compacted `BasicAgentMeta` to 3 semantic slots (`{I1, hosp, death}`) and packed `DynamicPPState`/`AgentStats`, cutting per-agent memory from `432 B` to **`288 B`** (`20 B` smaller than `main`'s `308 B`).
- **Grounded Parameter & Legacy Config Corrections**:
  - Removed unsupported Omicron symptomatic `0.75` (`1.0` central, `0.85` OAT sensitivity).
  - Resolved Omicron double death reduction on `I6_h`: `icuScaling = 0.65/0.60/0.65/0.65`, `deathScaling = 0.85` (realized BA.1 intrinsic IFR `0.64× WT`, centered in `0.33–0.72× WT`).
  - Recalibrated prior-infection (`0.90/0.0035`, `0.85/0.023`) and hybrid (`0.80/0.014`, `0.83/0.0145`) waning curves to hit Carazo 2022, Forecasting Team 2023, and Bobrovitz 2023 at 3 mo, 6 mo, 40 wk, and 12 mo.
  - Recalibrated `protectionHospitalizationFloor = 0.0` and `protectionDeathGivenHosp = 0.0,0.0,0.50,0.15,0.54,0.30,0.50,0.15,0.54,0.30` (Vokó 2025 pre-Omicron vaccinated only; HUN-VE 2 `40%` primary / `82%` booster Omicron death VE).
  - Calibrated `crossProtectionMatrix` explicitly as `[0, 1]` antigenic similarity interpolation weights and documented HUN-VE 1 Table 2 vaccine product shares/limitations, CKD death-HR proxy note, and 70+/80+ care-home-inclusive IFR targets.
  - Folded legacy `variant >= 3` `×0.7`/`×0.5` Omicron durations into `inputConfigFiles/progressions/` and `inputConfigFiles/progressions_Jun17_tune/`.
- **Portability, Tests, Docs & Cluster Re-Validation**:
  - Embedded verified `agents1.json` (`sha256 12fa0844c8e99ed7...`) weights in `generate_grounded_transitions.py` so clean clones regenerate all 36 JSONs byte-for-byte without untracked files.
  - Gated `disease_emergent` behind `ENABLE_DISEASE_EMERGENT_TEST` (`OFF` by default) with CTest `SKIP_RETURN_CODE 77`; scaled `verify_disease_model.py` timeouts with `weeks` + `--timeout` flag; computed child/adult population counts dynamically from `--agents`.
  - Updated `INPUTS.md`, `README.md`, `CODE_AUDIT_FINDINGS.md` (band-start-only correction + explicit model-change labels), and refreshed all 34 CPU golden references (`test/npi/reference/cpu/`).
  - Re-ran full validation: `diseaseUnitTests` **69/69 PASS** (CPU & GPU), `verify_disease_model.py` **47/47 PASS** (GPU), `npi_golden_cpu` & `npi_golden_cpu_typed` **34/34 PASS**, `npi_examples` **20/20 PASS**, `npiReaderTests` **154/154 PASS**, `deterministic_cpu_reference` **PASS**, and all **283 GPU sensitivity/benchmark runs** on `cl` (`grounded_intrinsic_humix` zero-fit 2-yr deaths = `45,495` vs `46,589` observed, `-2.3%`).

---

## 6. Round 2: Disease-Mechanism Grounding & Default Promotion (`disease-model-round2`)

Branched from `disease-model-grounding` (`8e5de62`). Full details in [`round2/POPULATION_UPDATE.md`](round2/POPULATION_UPDATE.md) and [`round2/ROUND2_REPORT.md`](round2/ROUND2_REPORT.md).

- **Population update (`class5` multimorbidity)**: Backed up `inputRealExample/agents1.json` (`agents1.json.bak_orig`, `sha256 12fa0844...`), updated comorbidities (`sha256 eea1fcb1...`) to sex- and age-stratified Hungarian EHIS 2019 targets via correlated Gaussian copula (`scripts/update_agents_comorbidities.py`, Ulambayar 2023 $P(\text{CVD}\mid\text{DM})=29.4\%$, Ladányi 2023 CKD/age cross-checks, `1.25×` multiplier on the 440 nursing-home residents, explicit `5=multimorbid` class for $\ge 2$ conditions, risk-ordered `3,1,4,2` fallback for `dominant`), regenerated all **42** transition matrices (`progressions_grounded/`), and built the `E1–E8` verification suite (`scripts/run_round2_verification.py`).
- **Disease-mechanism updates & review fixes**:
  - **Sex & Comorbidities (`P1–P3`)**: Per-infection M/F IFR `1.650` (> Williamson pop-level `1.59`), CVD CHD+stroke composite HR `1.311`, single-condition & capped multimorbid HRs (`DM 1.576 / CKD 1.672 / COPD 1.537 / Multimorbid 2.132`), non-tautological care-home vs community `80+` IFR (`1.009×` at `1.25×`, `1.130×` at `2.0×`) and within-band risk spread (`2.9–4.5×`) audit.
  - **Variant Severity (`P4–P7`)**: Added `--variantHospAgeScaling` (`numVariants × 7`, zero per-agent memory overhead), reconciled Alpha `1.35` / Delta `2.50` / BA.1 `0.62` (restoring Stage 1 Delta/WT `[2.05, 2.70]` & Delta `80+` `[0.42, 0.56]` scorecard bands), split child BA.1 scaling (`0–4: 3.8×`, `5–14: 2.2×`), and BA.1 ICU/death `0.55 / 0.80`.
  - **Durations, Timing & Asymptomatic (`P10–P15`)**: Calibrated Tobin 2023 ward LOS ratios (`0.60–0.63×`) & age gradient (`2.54×`), Wang 2023 asymptomatic age curve (`44% → 12%`, `29.6%` all-ages), added opt-in `--postOnsetInfectiousDecay` (kept `0.0` OFF by default).
  - **Transmission VEI & Waning (`P8, P9, P16`)**: Added `--variantTransScaling` anchored to Madewell 2022 at `wk12` (`Alpha 74.1%`, `Delta 23.3%`, `BA.1 16.4%`, with `wk5` appropriately above at `80.2 / 25.7 / 21.0%`) and BA.1 3-dose `wk2` (`35.4%`); aligned E8 pure decay half-lives with PanSim's dose-1 waning clock and Menegale's 14-day offset; fixed scalar `--boostersPerWeek` init guard and dense `progressionDirectory` indexing (`dataProvider.cpp`) for backward compatibility with legacy 5-class progression dirs.
- **Built-in defaults & regression pass**: Promoted all validated Round 2 settings and required opt-in mechanisms to built-in C++ defaults (`programOptions.cpp`, `simulation.h`, `immunization.h`, `infectionPolicies.h`, `defaultargs.json`, `INPUTS.md`), regenerated CPU deterministic & CPU/GPU NPI golden references, re-anchored WT $R_0$ vs `-k`, logged final 8-rep Hungarian reference curves on `cl`, and passed all test suites (`diseaseUnitTests` **73/73** CPU & GPU, `verify_disease_model.py` **47/47** GPU, `npi_golden_cpu` & `typed` **34/34**, `npi_golden_gpu` **34/34**, `npi_repro_gpu` **3/3**, `npi_examples` **20/20**, `npi_behaviour` **74/74**, `npiReaderTests` **154/154**, `deterministic_cpu_reference` **PASS**).
- **Branch cleanup**: Removed fine-grained run logs and intermediate JSON/CSV result dumps from git tracking so only clean code, configs, golden references, tests, literature input tables, and concise markdown reports remain.
