# PanSim intervention (NPI) extension: plan

Branch `npi-extension`, based on `origin/main` at `ccc3d03` (5 December 2026). Inputs: the AURORAI NPI toolkit (`AURORAI_NPI_Toolkit/`: `docs/PANSIM_NPI_EXTENSION_SPEC.md`, `docs/KNOWN_ISSUES.md`, `docs/PANSIM_EXPORT.md`, `pansim_patch/pansim_npi_extension.patch`) and the PanSim source as it stands on `origin/main`. Every statement about current behaviour below was checked against that source; line numbers refer to `ccc3d03`.

## 1. Goals and rules of the work

1. **No silent behaviour change.** Every closure-rule file that runs today must give bit-identical output after every step of this work, on CPU (OpenMP, `--threads 1`). This is enforced by a golden-output harness built first (section 6), not by inspection. GPU runs of unmodified `origin/main` were not reproducible even with `GPU_ATOMICS=OFF`; that was fixed (`97ebfab`), and the GPU has its own references since. The only exceptions are the two defect fixes chosen in decision D1 and the determinism fix `97ebfab`. Each is its own commit, and the scenarios it changes are listed and measured.
2. **New behaviour is opt-in and explicit.** New interventions are selected by an explicit `type` field, never by the rule's `name`. Legacy rules (no `type`) keep today's name dispatch, frozen to the ten names it knows today.
3. **Implement where the mechanism is clear; reject at load time where it is not.** A rule that PanSim cannot represent throws `CustomErrors` when the file is read, with a message naming the rule and the missing mechanism. Nothing is silently approximated or silently ignored.
4. **Deterministic.** New stochastic decisions (teleworking share, capacity thinning, adherence) use a counter-based hash of (agent, location, day, rule), not the shared RNG stream, so adding an inactive rule does not shift any random draw.
5. **Every new intervention ships with:** a parser and validation test, an inertness test (zero-effect parameters give identical output), a behavioural sanity test with a numeric acceptance criterion, and a documentation entry.

## 2. What PanSim does today

### 2.1 Rule format

`include/IO/inputFormats/closuresFormat.h`: eight fields per rule, all used with different meanings by different rules.

| Field | Meaning today |
|---|---|
| `name` | Dispatch key. Ten names are special (`Masks`, `Curfew`, `HolidayMode`, `QuarantineImmune`, `LockdownNonvacc`, `QuarantinePolicy`, `SchoolAgeRestriction`, `ExposeToMutation`, `ReduceMovement`, `TestingProb`); **any other name is a generic closure** of `locationTypesToClose`. |
| `conditionType` | Trigger: `afterDays`, `hospitalizedFraction`, `newDeadFraction`. |
| `threshold` | `afterDays`: start day. Fraction triggers: switch-on level. |
| `threshold2` | Fraction triggers: switch-off level. `ExposeToMutation`: **variant index**. `afterDays`: unused. |
| `openAfter` | `afterDays`: duration in days. Fraction triggers: days below `threshold2` before switching off. |
| `closeAfter` | `afterDays`: must be -1. Fraction triggers: days above `threshold` before switching on. |
| `parameter` | String parsed differently per rule: multiplier, `"HHMM-HHMM"`, age, level, fraction, comma-separated vector. Files also give it as a JSON number. |
| `locationTypesToClose` | Generic closure only (at most 9 types). Ignored by every named rule, although files and `INPUTS.md` show it on `Masks`. |

### 2.2 Legacy quirks that must be preserved (and documented)

These are behaviours of the current code. All except L6, L10, L16 and L19 are kept as they are for legacy rules (see the note below the table). The new typed interventions define their own semantics (section 4).

| # | Quirk | Where |
|---|---|---|
| L1 | An unknown rule name is a generic closure, so a new named rule (e.g. `Capacity`) would change the meaning of any existing file that used that name as a label. | `closurePolicies.h:425` |
| L2 | Rules toggle global state on their own on/off edges. Two overlapping rules of one kind interfere: the last edge wins, and when one ends it resets the state (e.g. `SchoolAgeRestriction` resets to 99, `Curfew` disables) even if the other is still active. | `closurePolicies.h:263-346` |
| L3 | `QuarantinePolicy` and `TestingProb` apply every day while active and never revert when the rule ends. | `closurePolicies.h:315-328, 412-424` |
| L4 | `ExposeToMutation` seeds every day of its window; `threshold2` is the variant index. | `closurePolicies.h:347-391` |
| L5 | `Curfew` sends agents home only at the single step equal to `curfewBegin`, until midnight. A curfew starting at 00:00 therefore confines everyone for the whole day. | `movementPolicies.h:270-329` |
| L6 | After a `Curfew` rule ends, the planner still holds every agent at its location until the old `curfewEnd` each morning (`toggleCurfew(false, begin, end)` keeps `curfewEnd`; `planLocations` fills `stepsUntilMove` with it unconditionally). | `closurePolicies.h:268`, `movementPolicies.h:1471`, `simulation.h:151` |
| L7 | Afternoon-shift workers are identified by the hard-coded `agentType + 1 == 7`. | `movementPolicies.h:276, 833` |
| L8 | Closing the work location type does not keep workers home: the closed-destination test skips `newLocationType == workType` in both selection branches. | `movementPolicies.h:711-712, 748-749` |
| L9 | `Masks` multiplies the infectiousness of every non-home location by the parameter and divides on release (float round trip). The HU file uses 1.25 from day 530, i.e. it models mask *removal*. `currentMaskValue` is shared with the `MA*` flags of the MATLAB/Python control interface. | `closurePolicies.h:214-246`, `simulationOrchestration.cpp:847-885` |
| L10 | In the fallback branch, the "is the alternative closed too" test reuses `schoolAndTooOld` (first pick) instead of `schoolAndTooOld2`, so after a too-old school pick every alternative is treated as closed. | `movementPolicies.h:747` |
| L11 | `ReduceMovement` rewrites the agent-type event tables; overlapping rules compose multiplicatively and release is not an exact inverse in floating point. | `agentType.cpp:28-107` |
| L12 | `LockdownNonvacc` sends non-immune agents home from every non-home destination, including work, although the comment says "nonessential". | `movementPolicies.h:713, 750` |
| L13 | `--enableClosures 0` disables only generic closures; all ten named rules still run. | `closurePolicies.h:104-109` |
| L14 | Generic closures never close locations flagged `essential`. | `closurePolicies.h:461` |

| L15 | A numeric `parameter` is converted to a string with default stream formatting (6 significant digits): `10e-5` becomes `"0.0001"`, and any digit beyond the sixth is lost. | `JSONDecoder.h:254-276` |
| L16 | The JSON decoder has no optional members. In Release builds (`NDEBUG`) a missing member dereferences `end()`, which is undefined behaviour, and a string given for a number silently becomes 0. About 90 local (untracked) rule files written before commit `0a86dd5` lack `threshold2`. | `JSONDecoder.h:365-394, 233-251` |
| L17 | The midnight hold of an evening curfew also holds agents whose non-COVID hospital stay starts at midnight, until the curfew ends. | `movementPolicies.h` (`planLocations`) |
| L18 | An evening curfew switches on at midnight but sends agents home only at its start time: on its first night, agents out at midnight are held where they are until the curfew ends. Kept for typed curfews too, so converted files stay identical. | `movementPolicies.h` (`doMovement`, `planLocations`) |
| L19 | An agent with 30 to 60 minutes before its next activity window goes to its public space (type 1) without checking whether it is closed, so a closure of type 1 has no effect on waiting agents. Found in December 2026 while checking regional rules on the Szeged population. | `movementPolicies.h` (case 3b of `doMovement`) |

L5, L6, L8, L10 and L19 are defects. L6, L10 and L19 sit in the movement kernel shared by all rules; they are fixed for all rules, as deliberate and measured behaviour changes (decision D1, section 10). L5 and L8 are fixed through v2 options. L16 is not behaviour anyone can rely on. The plan makes a missing `threshold2` default to 0, with a warning. For `afterDays` rules other than `ExposeToMutation` the field is unused. For `ExposeToMutation`, files written before `threshold2` existed had one variant, index 0.

### 2.3 Other producers and consumers

- **Control interface.** `Simulation::processFlags` (`simulationOrchestration.cpp:773-899`) drives the same setters from MATLAB/Python with string flags (`TP*`, `PL*` with types {5,6,22,44} hard-coded, `CF*`, `SO*`, `QU*`, `MA*`). It is part of the behaviour to preserve, and the refactor must keep its setters (`toggleCurfew`, `setSchoolAgeRestriction`, `quarantinePolicy`, `updateTestingProbs`, `currentMaskValue`) working unchanged.
- **Writers of rule files.** Only `batchRunner/pansimRunner.py:140-234` writes closure JSON (legacy format, generic closures, `parameter` as the number 0). MATLAB and Python pick a file by path (`emptyRules.json`, `noRules.json`, `closureJun6_*.json`) and otherwise use the flags above. Legacy stays supported, so none of them has to change.
- **Files in the repository.** Four: `closureRules.json` (10 rules), `closureJun6_real_later3_delta_omicronBA2_earlier8.json` (28), `emptyRules.json` (1), `noRules.json` (0). All use `afterDays`; `QuarantineImmune` and `LockdownNonvacc` appear in none. No rule name in these or in the ~90 untracked local files collides with a proposed new type name. The largest generic closure lists 9 types (the current limit).
- **Parsing path.** `--closures` (`programOptions.cpp:29-31`) → `DataProvider::readClosureRules` (`dataProvider.cpp:12, 198`) → `ClosurePolicy::init` (`simulationOrchestration.cpp:495`), the only consumer. The `DataProvider` is destroyed after construction, so the policy must copy what it needs.
- **Existing tests.** `deterministic_cpu_reference` (`test/run_determinism_reference.sh`) runs 7 days on 8 random agents with the default `closureRules.json` and diffs stdout and agent stats against stored files; in 7 days only two rules are active. `deterministic_gpu_smoke` checks only that two GPU runs agree. The gtest target has no tests. None of this exercises most rule types, which is why T0 (section 6) is needed.
- **`.gitignore`** ignores `inputConfigFiles/closure*.json` and `inputConfigFiles/article*.json`; new example files go to `inputConfigFiles/interventions/`.

## 3. New rule format (v2)

A rule with a `type` field is a v2 rule; a rule without one is a legacy rule and is read exactly as today. Both kinds can be mixed in one file, so existing files need no change and can be migrated rule by rule.

```json
{
  "rules": [
    {
      "type": "closeLocations",
      "name": "restaurants and venues closed",
      "trigger": { "type": "dateRange", "startDay": 49, "durationDays": 400 },
      "locationTypes": [5, 6, 22, 44]
    },
    {
      "type": "curfew",
      "name": "HU curfew Nov 2020",
      "trigger": { "type": "dateRange", "startDay": 49, "durationDays": 148 },
      "from": "20:00", "until": "05:00"
    },
    {
      "type": "closeLocations",
      "name": "hospital-triggered lockdown",
      "trigger": { "type": "hospitalizedFraction", "on": 0.002, "onAfterDays": 3, "off": 0.001, "offAfterDays": 7 },
      "locationTypes": [5, 6, 8],
      "enforceForWorkers": false
    }
  ]
}
```

Common fields of a v2 rule:

| Field | Required | Meaning |
|---|---|---|
| `type` | yes | Intervention type (section 4). Unknown types throw. |
| `name` | no | Free label, used only in diagnostics. Never changes behaviour. |
| `trigger` | yes | When the rule is active (below). |
| `locationTypes` | per type | Settings the rule acts on. No 9-type limit. |
| type-specific parameters | per type | Named and typed (numbers are numbers, times are `"HH:MM"`), validated at load time. |
| `target` | later phase | Agent selector: `ageMin`, `ageMax`, `preconditions`, `agentTypes`. |
| `scope` | later phase | Region selector (needs region ids on locations). Throws until implemented. |
| `adherence` | no | Share of targeted agents who comply, in [0,1] (`stayHome`, `curfew`, `accessCertificate`). |

Triggers:

| `trigger.type` | Fields | Legacy equivalent |
|---|---|---|
| `dateRange` | `startDay`, `durationDays` | `afterDays`: `threshold`, `openAfter`, `closeAfter = -1` |
| `hospitalizedFraction` | `on`, `onAfterDays`, `off`, `offAfterDays` | `threshold`, `closeAfter`, `threshold2`, `openAfter` |
| `newDeadFraction` | as above | as above |
| `always` | none | `afterDays` with `threshold 0` and a large `openAfter` |

Legacy rules are translated into the same internal representation by one function (`legacyToSpec`). A converter, `tools/closure_rules_upgrade.py`, rewrites a legacy file as v2. The test suite checks that the converted file gives output identical to the original (section 6, T2).

## 4. Intervention catalogue

Status: **existing** (legacy rule, same mechanism, v2 name), **fixed** (existing rule whose v2 form corrects a legacy defect), **new**, **throws** (mechanism not defined; rejected at load time).

| v2 `type` | Legacy name | Parameters | Semantics in v2 | Status | Phase |
|---|---|---|---|---|---|
| `closeLocations` | any other name | `locationTypes`, `enforceForWorkers` (default true) | Non-essential locations of the listed types are closed. With `enforceForWorkers`, a closed workplace also keeps its workers home (fixes L8). Essential locations stay open. | existing + fixed | 1 / 2 |
| `curfew` | `Curfew` | `from`, `until` (`"HH:MM"`), `exemptAgentTypes` (default `[7]`, afternoon shift) | Agents at home from `from` to `until`, including windows that start at or after midnight; nothing persists after the rule ends (fixes L5, L6, L7). | fixed | 2 |
| `holidayMode` | `HolidayMode` | none | Every day follows the Sunday schedule. | existing | 1 |
| `quarantinePolicy` | `QuarantinePolicy` | `level` 0-4, `revertOnEnd` (default true) | As today; v2 restores the previous level when the rule ends (L3). | existing | 1 |
| `quarantineImmune` | `QuarantineImmune` | none | As today. | existing | 1 |
| `lockdownNonImmune` | `LockdownNonvacc` | `locationTypes` (optional; default all non-home, as today) | Non-immune agents may not enter the listed types (L12 made explicit). | existing | 1 |
| `schoolAgeLimit` | `SchoolAgeRestriction` | `minAgeExcluded` | Agents at or above this age do not attend school or classroom. | existing | 1 |
| `seedVariant` | `ExposeToMutation` | `fraction`, `variant` | Daily seeding while active (L4), variant named explicitly. | existing | 1 |
| `reduceMovement` | `ReduceMovement` | `fraction` | As today (L11). | existing | 1 |
| `testingProbabilities` | `TestingProb` | `random`, `home`, `work`, `school`, `hospital`, `nursingHome`, `revertOnEnd` | As today, named fields instead of a comma list. | existing | 1 |
| `masksLegacy` | `Masks` | `multiplier` | As today (L9). Kept to reproduce calibrated runs. | existing | 1 |
| `masks` | | `multiplier` in (0,1], `locationTypes` | Infectiousness multiplier on the listed settings only. Baseline is unmasked, so a calibration that absorbed masks must be redone before use. Recomputed from the baseline array, not by multiply/divide (no float drift). | new | 2 |
| `teleworking` | | `share` in [0,1] | That share of workers (fixed per agent by hash) do not go to work while active; workers of essential workplaces are exempt. | new | 2 |
| `stayHome` | | `target` (age range, preconditions 1-4, agent types), `allowLocationTypes` (location types still allowed, e.g. hospital, doctor, work) | Targeted agents make only the allowed trips. Covers age-targeted (TR 65+, under 20) and risk-group stay-home. | new | 2 |
| `accessCertificate` | | `locationTypes`, `requires: "vaccinated"` or `"vaccinatedOrRecovered"` | Only vaccinated (or recovered) agents may enter. Test-based access and certificate expiry throw. (`immunizationTimestamp` is set by vaccination only.) | new | 2 |
| `capacityLimit` | | `locationTypes`, `share` in (0,1] | Per-visit thinning by hash of (agent, location, day): expected occupancy is share x normal. A rejected visit falls back as a closed destination does. `maxPersons` and `m2PerPerson` throw (section 5). | new | 2 |
| `openingHours` | | `locationTypes`, `closedFrom`, `closedUntil` | Listed types are closed in that time window: no arrivals, and agents present at `closedFrom` go home. | new | 3 (done) |
| region `scope` | | `scope: {regions: [codes]}`, with `--regions` (CSV `locationID,code[;code...]`) | Location rules act on locations in the regions, agent rules (stayHome, teleworking, curfew) on agents whose home is there. Realised with a separate regions file instead of a field in the locations file, whose decoder has no optional members. Kinds with a global state (school age limit, quarantine, testing, holiday, reduced movement) reject a scope. | new | 3 (done) |
| `adherence` | | share in [0,1] | Fixed share of targeted agents (hash of agent and rule) comply; `stayHome`, `curfew`, `accessCertificate`. | new | 3 (done) |
| `stayHome` `target.vaccinated` | | true / false | Lockdown of the unvaccinated with scope and adherence. | new | 3 (done) |
| `homeVisits` | | | PanSim has no household-to-household visit event. | throws | |
| `publicTransport` | | | No transport location type or commute leg. | throws | |
| `capacityLimit` with `maxPersons` / `m2PerPerson` | | | Needs a deterministic per-location occupancy count inside the movement kernel; see section 5. | throws | 4 (option) |

New location types (gym 17, accommodation 16) are data definitions in `locationTypes.json`. Type 15 is taken: the tourist agent type schedules it and the Szeged locations use it for the tourist and commuter boxes, although `locationTypes.json` does not list it (the toolkit proposed 15 for gyms until December 2026). No code change is needed because every location rule acts on type ids; adding a type to `locationTypes.json` only adds a column to the infections-by-location-type lines printed at the end of a run. They need the synthetic population to carve gyms out of type 8 and add accommodation, which is an input-data task.

## 5. Internal design

1. **Parsing.** The JSON decoder cannot express optional members (L16), so the rule file is read with rapidjson directly in a new `closureRulesReader`. It reads legacy members exactly as `JSONDecoder` does today, including the 6-digit number-to-string conversion of `parameter` (L15), and reads v2 members with their own types. It produces one `InterventionSpec` per rule: intervention kind, trigger spec, typed parameters, location-type list, target, label. Errors name the rule index, its `name` and the field. `parser::ClosureRules` stays as the type handed to `ClosurePolicy::init`, so `NoClosure` and the bindings are unaffected.
2. **Triggers.** The three `GlobalCondition` lambdas move unchanged into a `Trigger` factory used by both legacy and v2 specs. `dateRange` maps onto the existing `afterDays` code.
3. **Legacy path.** Legacy rules keep their current lambdas byte for byte, moved into named functions. The first refactor commit changes structure only and must pass the golden harness (T0) before anything else is added.
4. **v2 policy state.** Instead of edge toggles, v2 rules contribute to a host-side `NpiState` recomputed at midnight from all active v2 rules (most restrictive wins: smallest capacity share, union of closed types, etc.), so overlapping v2 rules compose predictably (fixes L2 for v2). `NpiState` is a plain struct with fixed arrays indexed by location type (bound 64, checked at load time) and is copied into `MovementArguments`.
5. **Movement hook.** One device function, `npiBlocksVisit(i, newLocation, newLocationType, a)`, is evaluated in both destination-selection branches next to the existing closed test, and only when `a.npi.anyActive` is set. With no v2 rule active the kernel takes exactly today's path, which keeps inert runs bit-identical.
6. **Location-side effects** (masks, opening hours) act on device arrays at rule edges. `masks` keeps a copy of the baseline infectiousness and recomputes from it, instead of multiplying and dividing in place.
7. **Throwing types** are rejected in the parser, before the simulation is built.

Capacity with an absolute cap (`maxPersons`, `m2PerPerson`): a correct cap needs arrivals at a location counted in a fixed order. In the parallel kernel that means either atomics (non-deterministic order) or a second pass that ranks candidate arrivals per location by hash and admits the first `cap`. The second pass is feasible but costs a sort per step, so it is an option for phase 4, not part of phases 1-3.

## 6. Tests

| Id | What | How | Accept |
|---|---|---|---|
| T0 | Golden regression | `test/npi/run_golden.sh <binary> <ref-dir>`: fixed seed, random population of 20,000 agents, 30 weeks (19 s per run on one CPU thread), rule files: no rules; both HU files; each legacy rule alone, including `QuarantineImmune` and `LockdownNonvacc`; overlapping legacy rules; both fraction triggers; `--enableClosures 0`; a rule without `threshold2`. Compares stdout and `--outAgentStat`. References come from the unmodified `origin/main` binary on CPU (`--threads 1`). Registered in CTest next to `deterministic_cpu_reference`. | Byte-identical after every commit (CPU). |
| T1 | Parser and validation | Unit tests of `legacyToSpec` and the v2 parser: every field, every error message, numbers given as strings and strings given as numbers. | All pass. Each throwing type throws at load time. |
| T2 | Migration equivalence | Run each legacy file and its `closure_rules_upgrade.py` conversion. | Identical output. |
| T3 | Inertness | Each new type with a zero-effect parameter (share 0, multiplier 1, empty target, window after the run). | Identical to the run without the rule. |
| T4 | Behavioural sanity | Per-intervention checks on per-location-type occupancy by step (the `--dumpLoctypeStat` output, extended to CPU) and agent stats. | Numeric criteria per intervention (below). |
| T5 | CPU and GPU agreement | Replaced by running T0 (own GPU references) and T4 on the GPU build. | |

Populations for T4: hand-built fixture populations of a few dozen agents (`test/npi/fixtures/`) for exact assertions (one essential and one non-essential workplace, agents aged 64 and 65, one afternoon-shift worker, known preconditions). The random population is used for statistical criteria. The Szeged population (`inputRealExample`, not in git) is used for a local end-to-end check only.

T4 criteria (from the toolkit spec section 12, extended):

- `curfew 00:00-05:00`: no agent away from home between 00:00 and 05:00; occupancy from 05:00 equals the no-curfew run on days where nothing else differs; after the rule ends, the morning hold is gone (L6).
- `curfew 20:00-05:00` (v2) reproduces the legacy run exactly.
- `closeLocations` on the work type with `enforceForWorkers`: type-4 occupancy falls to the share of essential workplaces' workers; with `false`, identical to legacy.
- `teleworking 0.3`: work-type occupancy is 0.7 of baseline within sampling error, and the same agents stay home every day.
- `stayHome 65+`: no agent aged 65 or over at a non-allowed type while active.
- `accessCertificate`: no non-immune agent at the listed types while active.
- `capacityLimit 0.5`: mean occupancy of the listed types is 0.5 x baseline within sampling error.
- `masks`: infectiousness array returns exactly to baseline after release (bitwise).
- Every throwing type raises its message at load time.

## 7. Relation to the toolkit patch

`AURORAI_NPI_Toolkit/pansim_patch/pansim_npi_extension.patch` applies cleanly to `ccc3d03` (`git apply --check`) but has never been compiled. This plan reuses its ideas (the counter-based hash, one `npiBlocked` hook in both selection branches, the parameter checks) and implements them again instead of applying the patch, for these reasons:

1. It adds rules by `name`, which changes the meaning of any legacy file that used those names as labels (L1).
2. `WorkplaceClosureSemantics` is a global switch separate from the closure it modifies. In v2 this becomes an option on the closure itself.
3. `MasksSetting` multiplies and divides in place (float drift); it also cannot overlap another mask rule on the same types.
4. `curfewStaySteps` handles the 00:00 start, but not the morning hold that persists after the rule ends (L6). The afternoon-shift test stays hard-coded.
5. `StayHomeAge` blocks every non-home trip, including doctor and work, with no way to allow them. `Teleworking` has no essential-workplace exemption.
6. It toggles global state on edges, so overlapping rules interfere (L2).

## 8. Documentation

Status: written (`docs/INTERVENTIONS.md`, `docs/CLOSURE_RULES_MIGRATION.md`, `INPUTS.md` section 8, `inputConfigFiles/README.md`, `inputConfigFiles/interventions/`, `test/npi/README.md`). The toolkit files are outside this repository and were not changed.

- `docs/INTERVENTIONS.md` (new): reference for every v2 type: parameters, semantics, interaction with other rules, status, test that covers it.
- `INPUTS.md` section 8: rewritten for v2 and legacy; the misleading `Masks` + `locationTypesToClose` example corrected.
- `docs/CLOSURE_RULES_MIGRATION.md` (new): legacy-to-v2 field mapping, the converter, the quirk table L1-L14 and which v2 options change which quirk.
- `ARCHITECTURE.md`: new parser and NpiState flow.
- `inputConfigFiles/examples/`: one runnable v2 file per intervention type.
- Toolkit: update `PANSIM_EXPORT.md` availability column, `KNOWN_ISSUES.md` PanSim section and `pansim_patch/README.md` (patch superseded), and make the exporter emit v2.

## 9. Phases

| Phase | Content | Exit criterion |
|---|---|---|
| 0 | Build unmodified `origin/main` (CPU, GPU), golden harness T0 with references. | T0 passes against itself; references committed. Done: `190d1f2`. |
| 1 | Parser refactor and `InterventionSpec`; legacy path moved, unchanged; v2 format for all existing types; converter; T1, T2. Then the two D1 fixes (L6, L10) as separate commits with regenerated references. | T0 identical through the refactor; after each fix, only curfew / school-age scenarios differ; T1, T2 pass. Done: `41f3aea`, `acd4327`, `cebbaa1`, `d0fb5fc`. |
| 1+ | Found on the way: GPU builds without atomics aborted at exit (fixed, `3484343`); GPU and multi-threaded CPU output not reproducible (fixed, `97ebfab`); `scripts/runtest.sh` passed 6 variant-similarity values for 7 variants, an uninitialised read (now an error, scripts fixed, `da8e0dd`). | |
| 2 | New and fixed types: `closeLocations` workers, `curfew`, `masks`, `teleworking`, `stayHome`, `accessCertificate`, `capacityLimit`; throwing types; T1, T3 (inertness), T4 (behaviour, on a fixture population with per-step positions from `--dumpLocationAgentList` instead of `--dumpLoctypeStat`); documentation and examples. | T0 identical after each commit. Done: `f8225f4`, `68c8fa4`, `51f5a89` (documentation). One commit for all types instead of one per type. T5 is replaced by running the behaviour tests on the GPU binary. |
| 2+ | Found on the way: stale location offsets on multi-threaded CPU runs (fixed, `7a0cee4`); midnight hold delayed hospital admissions under a typed same-day curfew (fixed, `68c8fa4`; legacy evening curfews keep it, L17); set-up errors exited with status 0 (fixed, `b564511`). (Tourists, agent type 9, are left out by the existing option `--disableTourists`, default 1; not a defect.) | |
| 3 | `openingHours`, region `scope`, `adherence`, stay-home by vaccination; movement state as lists of active rules. | As phase 2. Done on branch `npi-phase3`: golden 34/34 identical on CPU and GPU, 151 reader checks, 18 behaviour tests on CPU and GPU, 20 examples. Active rules are kept in device memory (no per-file rule limits), and typed curfews in different regions apply side by side (found by exporting the Spanish regional records with the AURORAI toolkit). |
| 4 (option) | Absolute capacity caps (deterministic two-pass), toolkit exporter to v2. | As phase 2. |

## 10. Decisions (answered 6 December 2026)

| # | Question | Decision |
|---|---|---|
| D1 | Legacy defects in the shared movement kernel (L6 morning hold after curfew, L10 `schoolAndTooOld` reuse). | **Fix everywhere.** Each fix is its own commit, made after the phase-1 refactor has been verified bit-identical. That commit regenerates the T0 references and records which scenarios changed and by how much (`docs/CLOSURE_RULES_MIGRATION.md`). Scenarios with no curfew and no school age limit must stay byte-identical across the fix, and T0 checks that. The HU files are flagged as needing a re-check of their calibration. |
| D2 | v2 `closeLocations` on the work type: keep workers home by default? | **Yes**, `enforceForWorkers: true`; warn at load time if none of the closed locations is essential. |
| D3 | Overlapping v2 rules of one kind. | **Most restrictive wins**, recomputed at midnight from all active v2 rules. |
| D4 | v2 `masks` (unmasked baseline). | **Add both**: new setting-scoped `masks`, and `masksLegacy` / legacy `Masks` unchanged; HU mask scenarios flagged for recalibration. |
| D5 | Absolute capacity caps (`maxPersons`, `m2PerPerson`). | Default taken: throw in phases 1-3; deterministic two-pass cap only if a pilot needs it. |
| D6 | Where this lands. | Default taken: branch `npi-extension`, one PR per phase to `main`. |

Consequence for phase 1: L6 and L10 are fixed in two commits at the end of phase 1 (`fix: curfew morning hold`, `fix: school fallback check`), after the structure-only commits.
