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

- [`CODE_AUDIT_FINDINGS.md`](CODE_AUDIT_FINDINGS.md) — Answers to all open questions in `COVID_PARAMETER_REVIEW.md`, all 9 C++/CUDA bugs discovered on `main`, `agents1.json` comorbidity audit (71+ = 0% artifact), and superspreader integration plan.
- [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) — Architecture, design decisions, and milestone checklist.
- [`SENSITIVITY_AND_UNCERTAINTY.md`](SENSITIVITY_AND_UNCERTAINTY.md) — WT $R_0$ calibration (`shed=0` vs `0.30`), 96-sample LHS predictive uncertainty envelopes & PRCC rankings, 33-arm OAT sensitivity table, and Stage 2 parameter prioritization guide.
- [`HUNGARIAN_BENCHMARK.md`](HUNGARIAN_BENCHMARK.md) — 2020–2022 Hungarian multi-wave comparison against `korona_hun.xlsx` (plus caveated ODE reconstruction reference) and disease-vs-behaviour residual diagnosis.
- [`PROGRESS.md`](PROGRESS.md) — This handoff & reproduction log.
- [`data/verification_scorecard.json`](data/verification_scorecard.json) — Machine-readable 38-check emergent GPU verification scorecard.
- [`data/sensitivity_results/`](data/sensitivity_results/) — Machine-readable CSV/JSON tables from all 283 cluster GPU runs.
