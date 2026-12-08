# PanSim Disease Model Grounding — Implementation Plan & Progress Tracker

**Branch:** `disease-model-grounding` (branched from `main` @ `9199916`)
**Scope:** Disease model accuracy, grounding against [`COVID_PARAMETER_REVIEW.md`](COVID_PARAMETER_REVIEW.md), integration of overdispersion & tracing from `superspreader`, automated verification tests, uncertainty/sensitivity analysis, and exploratory Hungarian multi-wave benchmark.
**Out of scope (deferred to Stage 2):** Agent behavioural realism (HVI, dynamic risk aversion, schedule restructuring, compliance/testing behaviour) and synthetic population regeneration (including the `agents1.json` age-71+ zero-comorbidity artifact documented in [`CODE_AUDIT_FINDINGS.md`](CODE_AUDIT_FINDINGS.md)).

---

## Architecture & Design Principles

1. **Unconditional correctness fixes** for genuine memory/logic bugs (`MAX(6,state)`, `ProgressionType` boundary-age lookup, `MultiBadMatrix` NaN/starvation, `BasicLengthAbstract` support/calibration, `immunization.h` negative VE clamping & hybrid `similar` check, `seasonalityMultiplier` OOB read, CUDA upload `sizeof(WBStates)`).
2. **Clean, orthogonal disease-model parameters** that map 1-to-1 onto epidemiological literature quantities:
   - Single-step variant severity:
     - `--diseaseProgressionSymptScaling` (per-strain multiplier on `I1 -> I3/I4`, default `1,...,1`)
     - `--diseaseProgressionScaling` (per-strain multiplier on `I3/I4 -> I5_h/I6_h` hospitalisation ONLY — removing quadratic compounding!)
     - `--diseaseProgressionICUScaling` (per-strain multiplier on `P(I6_h | hosp)` preserving total IHR, default `1,...,1`; Omicron `~0.3`)
     - `--diseaseProgressionDeathScaling` (per-strain multiplier on `I6_h -> D1`, no longer cancelling immunity/sex!)
   - Separate sex severity scaling (`parameters.json` optional `sex.hospitalization` and `sex.death`, applied at `I3/I4` and `I6_h` respectively rather than distorting `I1 -> I3/I4` symptomatic share).
   - Age-dependent susceptibility (`parameters.json` optional `age[].susceptibility`, default `1.0`; grounded `0-14: 0.50`).
   - Discrete gamma / Erlang-like duration shapes (`shape` optional per-state in transition JSON, default `1.0` = exact truncated geometric; `shape > 1.0` = calibrated discrete truncated gamma). Remove broken hardcoded `variant >= 3` `0.7/0.5` hack in favor of explicit 7-strain `avgLength`/`maxlength` vectors!
   - Separate `I6_h` outcome-conditioned duration (optional `deathAvgLength` / `deathMaxLength` in transition JSON for `I6_h -> D1` vs survivor `I6_h -> R_h`).
   - Immunity upgrades in `include/immunization.h`:
     - `--waningMode linear|exponential` with configurable endpoint floors (`--protectionInfectionFloor`, `--protectionSymptomaticFloor`, `--protectionHospitalizationFloor`, grounded severe-disease floor `0.40`).
     - Optional `7x7` graded cross-protection matrix (`--crossProtectionMatrix`) + waning same-strain protection (`--sameStrainProtection`, `--sameStrainWaning`), replacing the binary Omicron class and static 0.95.
     - Breakthrough & reinfection infectiousness reduction `1 - VEI` (`--protectionTransmission`, `--protectionTransmissionWaning`), stored per-variant on `BasicAgentMeta` and applied cleanly in `DynamicPPState`.
     - Vaccine/infection protection on death given hospitalisation (`--protectionDeathGivenHosp`, grounded RRR `0.50` per Vokó 2025), applied at `I6_h -> D1` via `scalingSymptoms[variant*8 + 7]`.
     - Optional vaccine-product mix (`--vaccineProductShares`, `--vaccineProductRelVE`) and 65+ VE scaling (`--veAge65Multiplier`) for Hungarian Sinopharm/Janssen realism.
   - Individual-level overdispersion & tracing (ported cleanly from `cursor/round17-results-a0f6`):
     - `RandomGenerator::gammaMeanOne(double shape)`
     - `--sheddingShape` (per-episode Gamma mean-1 multiplier, grounded `0.30`) and `--traitShape` / `--traitDist` / `--traitSusceptibilityExp`
     - `--infectionTrace` / `--episodeTrace` + `symptomOnsetTimestamp` + probabilistic infector attribution (enabling direct emergent $R_0$, serial interval, generation time, presymptomatic share, and $k_{\text{ML}}$ measurement).
3. **Grounded configuration bundle** (non-destructive alongside existing legacy configs):
   - `scripts/generate_grounded_transitions.py` $\to$ `inputConfigFiles/progressions_grounded/` (all 35 age × precondition JSONs with 7-strain durations, age-varying ward stays, `maxlength >= 60`, gamma shapes, literature asymptomatic shares, odds-scale comorbidity HRs, `I2.infectious = 0.45`).
   - `inputConfigFiles/parameters_grounded.json` (child susceptibility `0.50`, male hosp `×1.30`, male ICU/death `×1.50` normalized to 50/50 sex mean 1.0).
   - `inputConfigFiles/grounded_disease_args.json` (documented canonical grounded CLI parameters + priors for all 7 Hungarian strains).

---

## Workstreams & Milestones

### Phase 0: Audit & Planning
- [x] Deep audit of PanSim C++/CUDA disease model on `main` (`9199916`)
- [x] Audit of `superspreader/` study & `cursor/round17-results-a0f6` branch
- [x] Audit of `inputRealExample/agents1.json` precondition prevalences by age band
- [x] Create branch `disease-model-grounding`
- [x] Write `CODE_AUDIT_FINDINGS.md` and `IMPLEMENTATION_PLAN.md`

### Phase 1: Core Bug Fixes & Structural Disease Model C++ Implementation
- [ ] Fix `BasicAgentMeta` (`8*MAX_STRAINS` slots, `MIN(7, state)`, `ageSusceptibility`, separate `sexHospScaling`/`sexDeathScaling`, `breakthroughInfScaling[MAX_STRAINS]`)
- [ ] Fix `ProgressionType` strict weak ordering at boundary ages
- [ ] Fix `BasicLengthAbstract::LengthOfState` (exact support `[0, round(max)-1]`, guaranteed monotonic bisection calibration, optional discrete gamma `shape`, optional `deathAvgLength` for `I6_h`)
- [ ] Fix `MultiBadMatrix::NextStates::selectNext` (zero-NaN guard, proportional bad-edge normalization, orthogonal `icuScaling` for `I3/I4`)
- [ ] Update `DynamicPPState` (remove hardcoded `variant >= 3` hack, fix `E` first-midnight residence continuity, fix CUDA `sizeof(WBStates)` & `infectedTMP`, add `shedMultiplier` + `breakthroughInfMultiplier`, record `symptomOnsetTimestamp`)
- [ ] Update `Simulation::updateAgents` (decoupled single-step `symptScaling`, `hospScaling`, `icuScaling`, `deathScaling`; stop dividing out `meta.getScalingSymptoms` at `I6_h`)
- [ ] Upgrade `Immunization` (`immunization.h` & `immunizationRuntime.cpp`): clamped VE with floors, exponential waning mode, `7x7` graded cross-protection matrix + waning same-strain protection, breakthrough infectiousness `1 - VEI`, death-given-hosp RRR, optional vaccine product mix & 65+ VE scaling, hybrid `similar` fix
- [ ] Port overdispersion & tracing from `superspreader` (`gammaMeanOne`, `--sheddingShape`, `--traitShape`, `ExposeToMutation` seeding, `--infectionTrace`, `--episodeTrace`, `seasonalityMultiplier` day-600 OOB fix)
- [ ] Verify clean CPU + CUDA GPU compilation (`cmake` + `make`)

### Phase 2: Grounded Parameter & Transition Matrix Generation
- [ ] Implement `scripts/generate_grounded_transitions.py` generating `inputConfigFiles/progressions_grounded/`
- [ ] Create `inputConfigFiles/parameters_grounded.json` and `inputConfigFiles/grounded_disease_args.json`
- [ ] Verify mathematical consistency of generated transition matrices against `severity_recommended_parameters_ages.csv` and `pansim_parameter_recommendations.csv`

### Phase 3: Automated Verification Test Suite (Tier 1 C++ Unit + Tier 2 Emergent Epidemiological)
- [ ] Implement `test/disease/diseaseUnitTests.cpp` (registered in `test/CMakeLists.txt` as `disease_unit`)
- [ ] Implement `test/disease/verify_disease_model.py` (registered in `test/CMakeLists.txt` as `disease_emergent`):
  - Empirical state durations by strain & age band
  - Empirical age- & comorbidity- & sex-stratified IHR, IFR, P(sympt), P(ICU|hosp), P(death|ICU) across WT, Alpha, Delta, BA.1
  - Empirical VE_inf, VE_sympt, VE_hosp, VE_death|hosp, waning curves, cross-protection, and VEI
  - Emergent $R_0$, serial interval, generation interval, presymptomatic share, child/adult AR ratio, and offspring dispersion $k_{\text{ML}}$ / $k_{\text{MoM}}$ via `--infectionTrace`
- [ ] Run full CTest suite (CPU + GPU) and record verification scorecard

### Phase 4: Cluster Runs (`cl`), Uncertainty/Sensitivity Analysis & Hungarian Benchmark
- [ ] Build `disease-model-grounding` on `cl` cluster (GPU node)
- [ ] Calibrate `infectionCoefficient` (`-k`) to emergent WT $R_0 = 2.5$ (with and without `sheddingShape = 0.30`)
- [ ] Run OAT + Latin Hypercube global sensitivity sweep across literature priors on `cl` GPUs
- [ ] Compute PRCC / standardized sensitivity indices & uncertainty envelopes; document in `SENSITIVITY_AND_UNCERTAINTY.md`
- [ ] Run exploratory Hungarian 2020–2022 multi-wave benchmark against `korona_hun.xlsx` and `Full_reconstruction_2026-09-26.xlsx`; diagnose disease-model vs population/behaviour residuals in `HUNGARIAN_BENCHMARK.md`

### Phase 5: Final Documentation & Handoff
- [ ] Update `PROGRESS.md` with complete commit log, reproduction commands, and Stage 2 handoff notes
- [ ] Ensure all tests pass cleanly and git branch is clean and well-structured
