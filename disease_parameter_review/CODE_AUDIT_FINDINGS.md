# PanSim Disease Model Code Audit Findings (`main` @ `9199916`)

Prepared as Phase 0 of the disease-model grounding work on branch `disease-model-grounding` (branched from `main` commit `9199916`).
This document resolves all open source-code questions raised in [`COVID_PARAMETER_REVIEW.md`](COVID_PARAMETER_REVIEW.md), documents **9 concrete implementation bugs** discovered in the current PanSim C++/CUDA source code, and audits the actual precondition prevalences in PanSim's synthetic population (`inputRealExample/agents1.json`).

---

## 1. Direct Answers to Open Questions in `COVID_PARAMETER_REVIEW.md`

### Q1. Duration distribution (`LengthOfState::calculateModifiedP`) & `diseaseProgressionScaling` / `diseaseProgressionDeathScaling`
- **Duration distribution** (`src/tools/progressionMatrices/basicLengthAbstract.cpp:4-53`):
  - Uses a **truncated geometric distribution** $P(X = k) = (1 - p)^k p$ for $k \in \{0, 1, \dots, \lfloor M \rfloor\}$ (so state residence is $k + 1$ days for non-`E` states).
  - `calculateModifiedP` attempts to solve $E(p, M) = \text{avgLength}$ via Secant method, with a guard `if (pNew * 10.0 < 1.0/n || pNew > 1.0) pNew = 1.0/n;`.
  - **Three bugs exist here** (see Bugs #3 and #4 below): an off-by-one support mismatch between `expectedLength` (`1..round(M)`) and `calculateDays` (`1..floor(M)+1`), a broken fallback for `R` and `R_h`, and a hardcoded `variant >= 3` (`0.7`/`0.5`) truncation hack in `DynamicPPState::update`.
- **`diseaseProgressionScaling` and `diseaseProgressionDeathScaling`** (`src/runtime/simulationOrchestration.cpp:293-336`, `src/tools/progressionMatrices/multiBadMatrix.cpp:9-31`):
  - **Linear probability scaling** (not odds scale), unclamped.
  - `diseaseProgressionScaling` multiplies **two** sequential branching transitions:
    1. `I1` (state 2) $\to$ `{I3, I4}` ($P(\text{symptomatic}\mid\text{infected})$), and
    2. `I3`/`I4` (states 4, 5) $\to$ `{I5_h, I6_h}` ($P(\text{hospitalised}\mid\text{symptomatic})$).
    - Consequently, hospitalization and mortality risk scale **quadratically** ($\propto s^2$) rather than linearly!
  - `diseaseProgressionDeathScaling` multiplies **one** transition (`I6_h`, state 7 $\to$ `D1`), and explicitly **divides out** `meta.getScalingSymptoms(v, 7)` (`simulationOrchestration.cpp:325`), cancelling all immunity and age/sex modifiers on in-hospital death.

### Q2. Why `R` has `avgLength = 21` d in JSON (vs `365` in `generate_transition.m`)
- Confirmed intentional design for reinfection: while an agent is in state `R` (idx 9), `susceptible[0..6] = 0.0` (complete temporary immunity) and `Immunization::update` skips the agent (`getStateIdx() != 0`).
- When `R -> S` fires, `DynamicPPState::updateMeta()` resets `susceptible[0..6] = 1.0`, and `Immunization::update` runs immediately afterward in the same midnight tick (`simulationOrchestration.cpp:919-921`), setting post-infection waning susceptibility from `weeksSinceInfection`.
- **However**, because `R` has `avgLength = 21, maxlength = 42`, the truncated-geometric root $p \approx 0.0034$ trips the `pNew * 10.0 < 1/n` guard (`basicLengthAbstract.cpp:26`) and silently reverts to $p = 1/21$, yielding a realised mean of **~15.4 d** instead of 21 d.

### Q3. How 5-slot `avgLength` vectors map to 7 strains
- `LengthOfState` (`basicLengthAbstract.h:7-9`, `basicLengthAbstract.cpp:31-44`) allocates `MAX_STRAINS = 7` slots (`0..6`).
- Slots `0..4` are filled from the 5-element JSON array; slots `5` and `6` are padded by repeating the last element (slot `4`).
- Meanwhile, `DynamicPPState::update` (`src/agentData/dynamicPPState.cpp:249,263-268`) applies a **hardcoded** duration multiplier for `variant >= 3` (`0.7` for states `< 6`, `0.5` for states `6, 7`), overriding the JSON values with a buggy floating-point truncation (Bug #3).

---

## 2. Nine Concrete Implementation Bugs Found in `main`

| # | Severity | Location | Defect & Epidemiological Impact |
|---|---|---|---|
| **1** | **CRITICAL** | `src/agentData/agentMeta.cpp:83-84` | **`MAX(6, state)` instead of `MIN(6, state)`**: `scalingSymptoms[variant*7 + MAX(6, state)]` maps states `2 (I1)`, `4 (I3)`, and `5 (I4)` all to index `variant*7 + 6`. In `immunization.h`, the 3 consecutive `setScalingSymptoms` calls overwrite symptomatic protection `(1-vsSympt)/(1-vsInf)` with conditional hospitalization protection `(1-vsHosp)/(1-vsSympt)`. Thus **symptomatic VE is never applied**, conditional hospitalization VE is applied **twice** (at `I1` and at `I3/I4`), and `state >= 7` overflows into adjacent variants and reads **out of bounds** of the 49-float array for `variant == 6`. This directly explains why previous multi-wave fits (`viz/fitted_parameters2.json`) overshot active infections by ~2× when matching hospitalizations during vaccinated Delta/Omicron waves. |
| **2** | **CRITICAL** | `src/runtime/simulationOrchestration.cpp:323-336` | **Quadratic `diseaseProgressionScaling` + cancelled immunity on `I6_h -> D1`** *(model change for legacy configs)*: Applying `diseaseProgressionScaling` at both `I1` and `I3/I4` scales IHR as $s^2$. Splitting out `--diseaseProgressionSymptScaling` makes hospitalization scaling linear (to reproduce old squared scaling, pass the same vector to both flags). Removing the division by `meta.getScalingSymptoms(v, 7)` at `I6_h` preserves immunity and age/sex modifiers on death given ICU (model change if `parameters.json` has non-unit factors or immunity death protection). |
| **3** | **HIGH** | `src/agentData/dynamicPPState.cpp:247-268` | **Hardcoded `variant >= 3` truncation bug & `E` timing bias** *(model change for legacy configs)*: `d*mul == 0 ? 1 : d*mul` checks float equality with 0, turning `d == 0` into `1` (lengthening 1 d $\to$ 2 d) while truncating `d == 1` (`0.7`/`0.5`) to `short(0)`. Removing this hack requires migrating legacy `progressions/` and `progressions_Jun17_tune/` JSONs (done by folding `×0.7`/`×0.5` into indices 3..6). Separately, in `E` (`daysBeforeNextState == -2`), `d == 0` fell through to Midnight 1 while `d == 1` waited until Midnight 3, and daytime infections lost ~0.55 d because Day 0 was counted as a full day (fixed via probabilistic day-fraction compensation `deficit = 1 - elapsedFrac`). |
| **4** | **HIGH** | `src/tools/progressionMatrices/basicLengthAbstract.cpp:4-53` | **Duration calibration failure & off-by-one support**: `expectedLength` integrates over $\{0,\dots,\text{round}(M)-1\}$ (`1..round(M)` days) while `calculateDays` accepts `days <= maxLength` (`1..floor(M)+1` days). `R` (`avg=21, max=42`) fails the `pNew*10 < 1/n` guard (mean ~14.96 d on `main` $\to$ 20.99 d fixed). `R_h` (`avg=14, max=20`) exceeds the uniform maximum mean `(20+1)/2 = 10.5` (now emits a startup warning and clamps to uniform 10.50 d instead of failing silently to 8.39 d). |
| **5** | **HIGH** | `include/immunization.h:227-356` | **Unclamped negative waning VE + missing Case 2 clamp + hybrid `similar` model change**: `vsInf`, `vsSympt`, `vsHosp` become negative at large `weeks`, distorting `(1-vsSympt)/(1-vsInf)` and `(1-vsHosp)/(1-vsSympt)` (which also lack `MIN(1.0f, ...)` in Case 2 vaccine-only). In Case 3 (hybrid immunity), `main` deliberately checked only `priorType` (ignoring vaccine class `0`); recognizing class `0` as well is a deliberate **model change** so agents with vaccine + Omicron retain class-0 protection against pre-Omicron strains. |
| **6** | **HIGH** | `src/IO/dataProviders/progressionType.cpp:16-30` | **Broken band-start age lookup (`std::map` strict weak ordering violation)**: `lhs.ageBegin < rhs.first` and `lhs.first < rhs.ageEnd` drop preconditions for comorbid agents at **band-start ages only** (`0, 5, 15, 30, 60, 70, 80` — 28 of 505 `(age, preCond)` lookups; band-end ages `4, 14, 29, ...` were unaffected), affecting **6.29% of all comorbid agents** in `agents1.json`, including **100% of age-70 comorbid agents**. |
| **7** | **MEDIUM** | `include/policies/infectionPolicies.h:464-465` | **Out-of-bounds read in `seasonalityMultiplier` after day 600**: `if (d_offset.size() > 0) d += d_offset[1];` reads `d_offset[1]` out of bounds whenever a single `--d_offset` value is given (including default `"-5"` and `hu_jun6`'s `"15"`). |
| **8** | **MEDIUM** | `src/tools/progressionMatrices/multiBadMatrix.cpp:14-30` | **Division-by-zero (`0 * inf = NaN`) & edge starvation**: When `badSum == 1.0` (occurs in saturated comorbid 60+ matrices) and `neutralCount > 0` with `scaling < 1.0`, `1.0 - badSum == 0` yields `badScaling = +inf` and `0 * inf = NaN`. Also, when `sum(bad)*scaling > 1.0`, `bad[0]` is not proportionally normalized against `bad[1]`, starving `I6_h`. |
| **9** | **LOW** | `src/agentData/dynamicPPState.cpp:173-193` | **CUDA upload type mismatch**: `wbTMP` allocates `sizeof(states::SIRD)` instead of `sizeof(states::WBStates)`, and `infTMP` pointer is overwritten to upload `bool* infected`. |

---

## 3. Synthetic Population Precondition Audit (`inputRealExample/agents1.json`)

To calibrate healthy-agent severity baselines per `COVID_PARAMETER_REVIEW.md` ($b = \text{target} / ((1 - p) + p \cdot \text{HR})$), we inspected the actual precondition distribution in `inputRealExample/agents1.json` (with `--disableTourists 1`, $N = 178,746$):

| Age band | $N$ | % Male | `0` Healthy | `1` Diabetes | `2` CVD | `3` CKD | `4` COPD | % Any Comorbid |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0-4` | 6,832 | 49.7% | 100.00% | 0.00% | 0.00% | 0.00% | 0.00% | **0.00%** |
| `5-14` | 14,885 | 49.2% | 100.00% | 0.00% | 0.00% | 0.00% | 0.00% | **0.00%** |
| `15-29` | 39,406 | 49.8% | 96.81% | 1.01% | 1.05% | 0.79% | 0.34% | **3.19%** |
| `30-59` | 75,421 | 50.1% | 73.33% | 9.09% | 9.24% | 5.87% | 2.47% | **26.67%** |
| `60-69` | 20,242 | 50.2% | 35.07% | 23.84% | 23.74% | 13.78% | 3.57% | **64.93%** |
| `70-79` | 13,314 | 49.5% | 92.47% | 2.38% | 2.41% | 2.05% | 0.69% | **7.53%** |
| `80+` | 8,646 | 50.2% | 100.00% | 0.00% | 0.00% | 0.00% | 0.00% | **0.00%** |

### Critical Population Artifact for Stage 2 (Population & Behaviour Optimization)
Single-year inspection reveals a sharp discontinuity between age 70 and age 71:
- **Age 70**: 66.7% comorbid (`1,003 / 1,504`) — and previously 100% of these were dropped to healthy by Bug #6!
- **Age 71–90**: **0.0% comorbid** (`0 / 20,456`).

Modifying synthetic population files is explicitly out of scope for this disease-model round. Therefore:
1. We calibrate the grounded healthy baselines in `inputConfigFiles/progressions_grounded/` using the **exact synthetic-population precondition prevalences** in `agents1.json` (and provide a flag in `scripts/generate_grounded_transitions.py` so Stage 2 can regenerate transition matrices immediately once 71+ comorbidities are populated!).
2. Under the old cube-root comorbidity scheme + `agents1.json`, population IFR was ~3–3.5× too high at `30-69` and **2× too low at `80+`** (`0.0717` vs literature `0.155`). Replacing the cube-root scheme with odds-scale adjusted HRs (`1.30–1.60`) and calibrating healthy baselines fixes both!

---

## 4. Summary of `superspreader` Study Integration Findings

From `cursor/round17-results-a0f6` (`8014989`, branched from `718e808` before NPI PRs #2/#3) and `superspreader/`:
- Baseline PanSim on Szeged has only mild dispersion ($k_{\text{ML}} \approx 2.6\text{--}5.3$).
- **Recommended disease-model mechanism**: A mean-1 Gamma per-episode infectiousness multiplier (`--sheddingShape`, recommended `k = 0.30`, plausible range `0.1–0.6`), plus optional persistent agent trait (`--traitShape`, `--traitDist`, `--traitSusceptibilityExp`). In Phase 3 Hungarian hold-out tests, `sheddingShape = 0.30` achieved early $k_{\text{ML}} \approx 0.27$ and was the only heterogeneity mechanism not rejected by Wave 2.
- **Episode concentration attenuation**: Under frequency-dependent mixing (`densityExponent = 1`), per-episode multipliers deliver ~70–77% of nominal variance ($H \approx 0.70\text{--}0.77$).
- **Recalibration requirement**: Adding a heavy-tailed mean-1 multiplier (`shape < 1`) lowers effective transmission at fixed `-k`, requiring `-k` recalibration (~+15–25% depending on `shape`).
- **Scope boundary**: We port the **disease-model overdispersion** (`gammaMeanOne`, `shedMultiplier`, `--sheddingShape`, `--traitShape`, `ExposeToMutation` seeding) and **transmission tracing** (`--infectionTrace`, `--episodeTrace`, `symptomOnsetTimestamp`, probabilistic infector attribution) — which also enables direct automated measurement of emergent $R_0$, serial/generation interval, presymptomatic share, and $k_{\text{ML}}$ — while intentionally excluding behavioural/movement extensions (`--hvi*`, `--shuffleSchedules`, `--eventGroup*`) as out of scope.
